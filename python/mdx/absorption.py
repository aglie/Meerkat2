"""The absorption correction, ``a(x, y, phi)``.

X-rays leaving the crystal travel different path lengths through it, and through the mount and
whatever else is in the way, depending on where they are heading and how the sample is turned.
That is the ``a`` of mdx2's equation 14, ``I = a * d * [b * I_0 + c]``, and Table 1 gives its
shape: a scale factor over the coordinates (x, y, phi), parameterised by **3D linear
interpolation**, regularized by a 2D Laplacian across the detector and a second derivative
along phi.

Note what it is not. This is not spherical harmonics as in AIMLESS or SADABS: it is trilinear
interpolation of a 3D array of control points, a far more flexible model made tractable only by
the redundancy of the data and by the smoothness regularizers.

Unlike the background, absorption has real leverage. ``x`` and ``y`` are genuinely independent
of ``hkl``, so an absorption surface across the detector is not something the merged intensity
can quietly absorb -- symmetry-equivalent observations of one voxel land all over the detector
and must agree.

The one thing to be careful of is that ``a`` and ``b`` share the phi axis, so

    a -> a * h(phi)      together with     b -> b / h(phi)

leaves every prediction unchanged. The gauge here pins ``a`` to average to one across the
detector at each phi, which leaves ``a`` describing the shape of the absorption and ``b`` the
overall level. The product, which is all the reconstruction sees, is unaffected either way.
"""

import numpy as np
from scipy import sparse


def trilinear_operator(coords, grids):
    """Sparse (N, nx*ny*nphi) operator ``M`` with ``a = M @ x`` by 3D linear interpolation.

    ``coords`` is (N, 3) holding (x, y, phi) per observation and ``grids`` the three 1D arrays
    of control-point positions. Each row has eight non-zeros, the weights of the corners of the
    cell the observation falls in. Points outside the grid are clamped to its surface.

    Control points are vectorised as ``(ix * ny + iy) * nphi + iphi``.
    """
    coords = np.asarray(coords, dtype=np.float64)
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError("coords must be (N, 3)")
    if len(grids) != 3:
        raise ValueError("need three grids")

    left, frac = [], []
    for d, g in enumerate(grids):
        g = np.asarray(g, dtype=np.float64)
        if len(g) < 2 or np.any(np.diff(g) <= 0):
            raise ValueError("each grid needs >= 2 strictly increasing control points")
        c = np.clip(coords[:, d], g[0], g[-1])
        r = np.clip(np.searchsorted(g, c, side="right"), 1, len(g) - 1)
        left.append(r - 1)
        frac.append((c - g[r - 1]) / (g[r] - g[r - 1]))

    shape = tuple(len(g) for g in grids)
    n = len(coords)
    rows = np.repeat(np.arange(n), 8)
    cols = np.empty(8 * n, dtype=np.int64)
    vals = np.empty(8 * n, dtype=np.float64)

    corner = 0
    for dx in (0, 1):
        wx = frac[0] if dx else 1.0 - frac[0]
        for dy in (0, 1):
            wy = frac[1] if dy else 1.0 - frac[1]
            for dz in (0, 1):
                wz = frac[2] if dz else 1.0 - frac[2]
                flat = ((left[0] + dx) * shape[1] + (left[1] + dy)) * shape[2] + (left[2] + dz)
                cols[corner::8] = flat
                vals[corner::8] = wx * wy * wz
                corner += 1

    return sparse.csr_matrix((vals, (rows, cols)), shape=(n, int(np.prod(shape))))


def laplacian_xy_operator(shape):
    """2D discrete Laplacian across the detector, applied independently at each phi.

    The five-point stencil on the interior control points. mdx2 uses a Laplacian here rather
    than separate second derivatives in x and y; the two are different penalties and this
    follows the paper.
    """
    nx, ny, nphi = shape
    if nx < 3 or ny < 3:
        return sparse.csr_matrix((0, nx * ny * nphi))

    rows, cols, vals = [], [], []
    r = 0
    flat = lambda i, j, k: (i * ny + j) * nphi + k
    for i in range(1, nx - 1):
        for j in range(1, ny - 1):
            for k in range(nphi):
                for di, dj, w in ((0, 0, -4.0), (-1, 0, 1.0), (1, 0, 1.0),
                                  (0, -1, 1.0), (0, 1, 1.0)):
                    rows.append(r)
                    cols.append(flat(i + di, j + dj, k))
                    vals.append(w)
                r += 1
    return sparse.csr_matrix((vals, (rows, cols)), shape=(r, nx * ny * nphi))


def second_derivative_phi_operator(shape):
    """Second derivative along phi, applied independently at each detector control point."""
    nx, ny, nphi = shape
    if nphi < 3:
        return sparse.csr_matrix((0, nx * ny * nphi))

    rows, cols, vals = [], [], []
    r = 0
    flat = lambda i, j, k: (i * ny + j) * nphi + k
    for i in range(nx):
        for j in range(ny):
            for k in range(1, nphi - 1):
                for dk, w in ((-1, 1.0), (0, -2.0), (1, 1.0)):
                    rows.append(r)
                    cols.append(flat(i, j, k + dk))
                    vals.append(w)
                r += 1
    return sparse.csr_matrix((vals, (rows, cols)), shape=(r, nx * ny * nphi))


def normalise_per_phi(coeffs, shape):
    """Pin the gauge: make ``a`` average to one across the detector at each phi.

    ``a`` and ``b`` both depend on phi, so any phi-dependent factor can be shuffled between
    them without changing a single prediction. Fixing the detector-plane mean at each phi
    leaves ``a`` carrying the shape of the absorption and ``b`` the overall level. Whatever is
    divided out here is picked straight back up by the next fit of ``b``.
    """
    a = coeffs.reshape(shape)
    mean_per_phi = a.mean(axis=(0, 1), keepdims=True)
    mean_per_phi = np.where(np.abs(mean_per_phi) > 1e-12, mean_per_phi, 1.0)
    return (a / mean_per_phi).ravel()


def fit_absorption(intensity, sigma, predicted, M, regularizers, alphas):
    """Regularised least squares for ``a`` with everything else held fixed.

    ``predicted`` is the model's prediction without ``a``, i.e. ``b * I_0 + c`` for the full
    model. Per mdx2's Table 2 the design matrix is then ``diag(predicted/sigma) M`` and the
    target is ``I/sigma``.
    """
    A = sparse.diags(predicted / sigma) @ M
    rhs = intensity / sigma

    AtA = (A.T @ A).tocsc()
    Atb = A.T @ rhs

    trace_A = AtA.diagonal().sum()
    for B, alpha in zip(regularizers, alphas):
        if B.shape[0] == 0 or alpha <= 0:
            continue
        BtB = (B.T @ B).tocsc()
        trace_B = BtB.diagonal().sum()
        if trace_B > 0:
            AtA = AtA + alpha * (trace_A / trace_B) * BtB

    # Even gauge-fixed, a flat direction can survive if some control point is reached by no
    # observation at all; a whisper of ridge keeps the solve from blowing up on it.
    AtA = AtA + 1e-9 * trace_A / AtA.shape[0] * sparse.identity(AtA.shape[0], format="csc")
    return sparse.linalg.spsolve(AtA, Atb)
