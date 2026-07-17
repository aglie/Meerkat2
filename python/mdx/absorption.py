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

Absorption has real leverage in its *angular* part. ``x`` and ``y`` are genuinely independent of
``hkl``, so the way absorption varies around the detector is not something the merged intensity
can quietly absorb -- symmetry-equivalent observations of one voxel land all over the detector
and must agree.

Its *radial* part is another matter entirely, and this is the most important caveat in this
package. Read the next section before trusting any radial profile that comes out of it.


THE RADIAL PART OF ``a`` IS NOT DETERMINED BY THE DATA
=====================================================
A detector pixel always sees the same scattering angle: rotating the crystal does not move it.
So |s| is a function of (x, y) alone, and

    I_0(h) -> I_0(h) * g(|s|)      together with      a(x, y) -> a(x, y) / g(|s|)

leaves *every* prediction identical, for any radial g. They cancel pixel by pixel. And nothing in
the data resists it, because all the information in the merge comes from symmetry, and
symmetry-equivalent observations share the same |s| by construction -- so symmetry has nothing
to say about the radial profile. Adding a second sweep does not help: each sweep's ``a`` absorbs
its own radial function of its own geometry.

What fills the vacuum is the regularizer. And the Laplacian barely notices, since a near-linear
radial ramp has almost no curvature, so it is close to free.

Two traps come with this:

* **Scanning the regularization weight gives a falsely reassuring answer.** Along an exactly
  flat direction of chi^2 the minimiser of ``chi^2 + lambda*R`` is the minimiser of ``R``, for
  every lambda. Stability in alpha is the signature of the disease, not of health. The valid
  test is to constrain the radial part and see whether chi^2 notices. On the Si data it does
  not: 1.3275 to 1.3298, on 7.7 million observations.

* **Detector radius is not |s|.** With a tilted detector the two are not even monotonically
  related, and a diagnostic binned by ``hypot(x - x0, y - y0)`` will report a small radial
  component when the real one, binned by |s|, spans a factor of 1.8. Bin by |s|.

Measured on the Si data, ``a`` redistributes intensity radially by 1.485x at |s| < 0.5 against
0.810x at |s| ~ 1.2 -- and none of that is evidence. Whichever of the corrected and uncorrected
maps looks better radially, that is the regularizer's taste, not the crystal's.

:func:`normalise_per_shell` is the gauge that closes it, at the price of leaving real radial
absorption uncorrected in ``I_0``. Only physics can do better: a crystal shape model, or a
measured transmission curve. Symmetry cannot.


A NOTE ON mdx2, AND SOMETHING TO THINK ABOUT
--------------------------------------------
mdx2's ``a`` has the same form and the same regularizers as this one -- 3D linear interpolation
over (x, y, phi), a Laplacian across the detector, a second derivative along phi (their Table 1)
-- and, as far as the paper describes, no gauge on the radial direction. The degeneracy above is
a property of that formulation, not of this reimplementation, so **the radial dependence of
mdx2's absorption correction appears to be set by its regularizer rather than by the data.**
Their detector flat field ``d(x, y)`` is in the same position, and being static in (x, y) it is
radial-degenerate too, so ``a``, ``d`` and the radial profile of ``I_0`` are a three-way tangle.

This may not matter for the work mdx2 was written for. Its statistics are computed in shells of
constant |s| (their section 3.4), and its interest is in how the diffuse scattering varies
*within* a shell -- which is exactly the part that symmetry does determine. An arbitrary radial
profile divides out of that analysis and would never show up.

It matters here. A 3D-Delta-PDF is a Fourier transform of the map, and a spurious radial
envelope is not something it forgives. It matters for anyone after absolute intensities too.

**To think about**: is there any way to pin the radial part from the data alone? Ideas that have
not been tried --

* Vary the detector *distance* between sweeps, not just the swing. That changes the (x, y) -> |s|
  mapping while the crystal absorption stays put, which is the one thing that could break the
  degeneracy without importing physics from outside.
* Fit a physical absorption model -- a crystal shape and a linear attenuation coefficient -- so
  the radial and angular parts are tied together by one geometry rather than being free
  functions. This is what the spherical-harmonic treatments approximate.
* Measure the transmission curve directly.

Until then: state the gauge, and do not read the radial profile as a measurement.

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


def shell_index(grids, unit_cell_free_s, n_shells=12):
    """Label each control point of ``a`` with which |s| shell it sits in.

    ``unit_cell_free_s`` gives |s| at each (x, y) control point; |s| does not depend on phi,
    because rotating the crystal does not change the scattering angle of a detector pixel. That
    fact is the whole problem -- see :func:`normalise_per_shell`.
    """
    s = np.asarray(unit_cell_free_s, dtype=np.float64)
    edges = np.linspace(s.min(), s.max() + 1e-9, n_shells + 1)
    lab = np.clip(np.searchsorted(edges, s, side="right") - 1, 0, n_shells - 1)
    return np.repeat(lab, len(grids[2])), n_shells


def normalise_per_shell(coeffs, shape, shell_lab, n_shells):
    """Remove ``a``'s radial component: make it average to one on every |s| shell.

    THE DEGENERACY THIS EXISTS TO CLOSE
    -----------------------------------
    ``a`` is indexed by detector position, and a detector pixel always sees the same scattering
    angle -- rotating the crystal does not move it. So |s| is a function of (x, y) alone, and

        I_0(h) -> I_0(h) * g(|s|)      together with      a(x, y) -> a(x, y) / g(|s|)

    leaves every prediction identical, for any radial g. The two cancel exactly, pixel by pixel.
    Nothing in the data resists this: symmetry-equivalent observations all share the same |s|, so
    symmetry -- which is where all the information in the merge comes from -- says nothing
    whatever about the radial profile. A second sweep does not help either: each sweep's ``a``
    absorbs its own radial function of its own geometry.

    That leaves the radial profile of the map determined by the regularizer, not the data. Worse,
    the Laplacian barely notices: a near-linear radial ramp has almost no curvature, so it is
    close to free. And the usual test -- scan the regularization weight and see if the answer
    moves -- gives a *falsely reassuring* answer here, because along an exactly flat direction of
    chi^2 the minimiser of chi^2 + lambda*R is the minimiser of R for every lambda. Stability in
    alpha is the signature of the disease, not of health.

    So the radial part has to be fixed by hand. This gauge pins it at unity per shell, which
    means: ``a`` carries only the part of absorption that varies *around* a shell, which is the
    part symmetry can actually see, and every radial effect -- real radial absorption included --
    stays in ``I_0`` where it can be seen rather than silently reapportioned.
    """
    a = coeffs.reshape(shape).ravel()
    out = a.copy()
    for k in range(n_shells):
        m = shell_lab == k
        if m.any():
            mean = a[m].mean()
            if abs(mean) > 1e-12:
                out[m] = a[m] / mean
    return out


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
