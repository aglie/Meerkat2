"""The illuminated-volume scale factor, ``b``.

This is the first and simplest piece of the mdx2 scaling model (Meisburger & Ando, Acta Cryst.
D80, 299-313, 2024). When an irregularly shaped crystal is only partly bathed in the beam, the
diffracting volume changes as it turns, and the whole pattern breathes with it. mdx2 models
that as a scale factor depending on the rotation angle alone:

    I_predicted(i) = b(phi_i) * I_0(h_i)

where ``b`` is a piecewise-linear function of the rotation angle -- not spherical harmonics,
not a per-frame scalar -- pinned to control points on a regular grid and kept smooth by
penalising its second derivative. The full model (Table 1 of the paper) adds absorption
a(x,y,phi), an excess-background offset c(s,phi) and a detector flat field d(x,y); those are
not implemented yet.

Both ``b`` and the merged intensity ``I_0`` are unknown, which makes this nonlinear. It is
solved the way the paper does it: alternate between merging equivalent observations to get
``I_0`` with ``b`` held fixed (equation 6) and a regularised linear least-squares fit of ``b``
with ``I_0`` held fixed (equation 10). Repeated cycles converge on the joint minimum of chi^2.

Here the rotation angle is represented by the frame number, which is the coordinate the table
carries and is affine in phi.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


def interpolation_operator(coord, control):
    """Sparse (N, P) matrix ``M`` with ``b = M @ x`` by linear interpolation of control points.

    Each row has at most two non-zeros, the weights of the two control points bracketing that
    observation. Coordinates outside the control range are clamped to the end points.
    """
    control = np.asarray(control, dtype=np.float64)
    if control.ndim != 1 or len(control) < 2:
        raise ValueError("need at least two control points")
    if np.any(np.diff(control) <= 0):
        raise ValueError("control points must be strictly increasing")

    coord = np.clip(np.asarray(coord, dtype=np.float64), control[0], control[-1])
    right = np.clip(np.searchsorted(control, coord, side="right"), 1, len(control) - 1)
    left = right - 1

    width = control[right] - control[left]
    t = (coord - control[left]) / width

    n = len(coord)
    rows = np.repeat(np.arange(n), 2)
    cols = np.empty(2 * n, dtype=np.int64)
    cols[0::2], cols[1::2] = left, right
    vals = np.empty(2 * n, dtype=np.float64)
    vals[0::2], vals[1::2] = 1.0 - t, t
    return sparse.csr_matrix((vals, (rows, cols)), shape=(n, len(control)))


def second_derivative_operator(n_control):
    """Sparse (P-2, P) discrete second derivative, the regularizer that keeps ``b`` smooth."""
    if n_control < 3:
        return sparse.csr_matrix((0, n_control))
    return sparse.diags(
        [1.0, -2.0, 1.0], [0, 1, 2], shape=(n_control - 2, n_control), format="csr"
    )


def merge(intensity, sigma, scale, group, n_groups):
    """Inverse-variance weighted merge of equivalent observations (equations 6 and 7).

    Observations are divided by their scale before merging, so the merged value is on the
    common scale that the model is trying to establish.
    """
    scaled = intensity / scale
    weight = (scale / sigma) ** 2
    den = np.bincount(group, weights=weight, minlength=n_groups)
    num = np.bincount(group, weights=weight * scaled, minlength=n_groups)
    with np.errstate(invalid="ignore", divide="ignore"):
        merged = np.where(den > 0, num / den, np.nan)
    return merged, den


def group_median(values, group, n_groups):
    """Median of ``values`` within each group. NaN for groups with nothing in them."""
    values = np.asarray(values, dtype=np.float64)
    order = np.lexsort((values, group))
    v, g = values[order], group[order]
    idx = np.arange(n_groups)
    start = np.searchsorted(g, idx, side="left")
    stop = np.searchsorted(g, idx, side="right")
    count = stop - start

    out = np.full(n_groups, np.nan)
    ok = count > 0
    mid = start + count // 2
    lower = v[np.clip(mid - 1, 0, max(len(v) - 1, 0))] if len(v) else np.zeros(n_groups)
    upper = v[np.clip(mid, 0, max(len(v) - 1, 0))] if len(v) else np.zeros(n_groups)
    odd = (count % 2 == 1) & ok
    even = (count % 2 == 0) & ok
    out[odd] = upper[odd]
    out[even] = 0.5 * (lower[even] + upper[even])
    return out


#: MAD of a Gaussian, in units of its standard deviation.
_MAD_PER_SIGMA = 0.6744897501960817


def robust_outlier_mask(intensity, sigma, scale, group, n_groups, threshold=3.0,
                        min_multiplicity=4):
    """Blessing-style rejection: drop observations far from their voxel's median.

    Keeps an observation when ``|I - median(I)| <= threshold * s``, with the median taken over
    the symmetry-equivalent observations of that voxel on the common scale, and ``s`` the median
    absolute deviation of the same.

    This is not sigma clipping, and for contamination it is the better test. A hot pixel arrives
    with enormous counts, and for Poisson data its error bar grows as the square root of them --
    so it partly hides behind its own sigma. It also drags the mean it would be compared
    against. The median does neither: it does not move, and the MAD does not inflate.

    ``s`` is the MAD, but floored by what the quoted errors predict a MAD should be. Without
    that floor the test has a hole: where more than half the observations of a voxel happen to
    be identical -- easily done at low counts -- the MAD is exactly zero, and then *no* deviation
    however vast counts as significant, so the one hot observation walks straight through. The
    scatter of a voxel cannot honestly be smaller than its error bars, so take the larger of the
    two.

    Groups with fewer than ``min_multiplicity`` observations are left alone: a MAD from two or
    three numbers says nothing about which of them is wrong.
    """
    scale = np.asarray(scale, dtype=np.float64)
    scaled = np.asarray(intensity, dtype=np.float64) / scale
    scaled_sigma = np.asarray(sigma, dtype=np.float64) / scale

    med = group_median(scaled, group, n_groups)
    dev = np.abs(scaled - med[group])
    mad = group_median(dev, group, n_groups)
    floor = _MAD_PER_SIGMA * group_median(scaled_sigma, group, n_groups)
    spread = np.maximum(np.nan_to_num(mad), np.nan_to_num(floor))

    count = np.bincount(group, minlength=n_groups)
    testable = (count[group] >= min_multiplicity) & (spread[group] > 0) \
        & np.isfinite(med[group])
    return ~(testable & (dev > threshold * spread[group]))


def _fit_scale(intensity, sigma, i0, M, B, alpha):
    """One regularised least-squares step for ``b`` with the merged intensity held fixed.

    With only ``b`` in the model, equation 14 reduces to ``I = b * I_0``, so per Table 2 the
    design matrix is ``A = diag(I_0/sigma) M`` and the target is ``b_vec = I/sigma``.
    """
    A = sparse.diags(i0 / sigma) @ M
    b_vec = intensity / sigma

    AtA = (A.T @ A).tocsc()
    Atb = A.T @ b_vec

    if B.shape[0] > 0 and alpha > 0:
        BtB = (B.T @ B).tocsc()
        # Normalise the regularization the way REGALS does, so that a given alpha means the
        # same thing regardless of grid spacing, data-set size or noise level.
        trace_ratio = AtA.diagonal().sum() / BtB.diagonal().sum()
        AtA = AtA + alpha * trace_ratio * BtB

    return spsolve(AtA.tocsc(), Atb)


@dataclass
class ScaleResult:
    control: np.ndarray          # frame number of each control point
    x: np.ndarray                # fitted scale at each control point
    scale: np.ndarray            # scale of each surviving observation
    merged: np.ndarray           # merged intensity per symmetry-equivalent group
    keep: np.ndarray             # which observations survived outlier rejection
    chi2: float                  # reduced chi^2 of the final cycle
    history: list = field(default_factory=list)

    def __call__(self, frame):
        """The fitted scale at arbitrary frame numbers."""
        return interpolation_operator(np.atleast_1d(frame), self.control) @ self.x


def refine_scale(intensity, sigma, frame, group, n_groups,
                 n_control=37, alpha=1.0, n_cycles=10,
                 outlier_sigma=5.0, frame_range=None, verbose=False):
    """Refine the illuminated-volume scale ``b(frame)``.

    Alternates merging and fitting until it settles, rejecting outliers against the merged
    intensity as it goes. Returns a :class:`ScaleResult`.

    ``alpha`` is the regularization strength: much less than 1 chases chi^2, much more than 1
    chases smoothness. ``outlier_sigma`` clips observations that disagree with the merged value
    of their own voxel; set it to None to keep everything.
    """
    intensity = np.asarray(intensity, dtype=np.float64)
    sigma = np.asarray(sigma, dtype=np.float64)
    frame = np.asarray(frame, dtype=np.float64)

    if np.any(sigma <= 0):
        raise ValueError("all sigmas must be positive; filter out zero-count runs first")

    lo, hi = frame_range if frame_range is not None else (frame.min(), frame.max())
    control = np.linspace(lo, hi, n_control)
    M = interpolation_operator(frame, control)
    B = second_derivative_operator(n_control)

    keep = np.ones(len(intensity), dtype=bool)
    x = np.ones(n_control)
    history = []

    for cycle in range(n_cycles):
        scale = M @ x

        merged, _ = merge(intensity[keep], sigma[keep], scale[keep], group[keep], n_groups)

        # Outlier rejection: an observation that disagrees with the merged value of its own
        # voxel by many sigma is not evidence about the scale, it is evidence of something the
        # model does not describe. Rejection is re-decided from scratch each cycle, against the
        # current best merge, so a good observation excluded by an early bad scale can return.
        resid = intensity / scale - merged[group]
        z = resid / (sigma / scale)
        finite = np.isfinite(merged[group])
        if outlier_sigma is not None:
            keep = finite & (np.abs(z) <= outlier_sigma)
        else:
            keep = finite.copy()

        good = merged[group][keep]
        x = _fit_scale(intensity[keep], sigma[keep], good, M[keep], B, alpha)

        # b and I_0 are degenerate against a common factor: scaling b by c and I_0 by 1/c
        # predicts identical intensities. Pin the gauge so the mean scale is one, otherwise the
        # pair can drift together from cycle to cycle without ever changing chi^2.
        x = x / np.mean(M[keep] @ x)

        scale = M @ x
        chi2 = np.mean(((intensity[keep] - scale[keep] * good) / sigma[keep]) ** 2)
        history.append({"cycle": cycle, "chi2": float(chi2),
                        "n_used": int(keep.sum()), "n_rejected": int((~keep).sum())})
        if verbose:
            print(f"  cycle {cycle}: chi2={chi2:9.4f}  used={keep.sum():>9d}  "
                  f"rejected={(~keep).sum():>8d}  b in [{scale[keep].min():.3f}, "
                  f"{scale[keep].max():.3f}]")

    merged, _ = merge(intensity[keep], sigma[keep], scale[keep], group[keep], n_groups)
    return ScaleResult(control=control, x=x, scale=scale, merged=merged, keep=keep,
                       chi2=float(history[-1]["chi2"]), history=history)


@dataclass
class AbsorptionResult:
    control: np.ndarray          # frame number of each b control point
    x: np.ndarray                # fitted b there
    scale: np.ndarray            # b of each observation
    a_coeffs: np.ndarray         # a on its (nx, ny, nphi) control grid, flattened
    a_shape: tuple
    a_grids: tuple               # the (x, y, phi) control positions
    absorption: np.ndarray       # a of each observation
    merged: np.ndarray
    keep: np.ndarray
    chi2: float
    history: list = field(default_factory=list)

    def a_grid(self):
        """``a`` reshaped to (nx, ny, nphi), for looking at."""
        return self.a_coeffs.reshape(self.a_shape)


def refine_scale_and_absorption(
        intensity, sigma, frame, det_x, det_y, group, n_groups,
        n_control=37, alpha=1.0, n_cycles=15,
        a_shape=(8, 8, 12), alpha_xy=1.0, alpha_phi=1.0,
        detector_shape=None, outlier_sigma=5.0, frame_range=None, verbose=False,
        shell_s=None, n_shells=12):
    """Refine ``I = a(x, y, phi) * b(phi) * I_0`` -- absorption and illuminated volume.

    The background is deliberately absent, so that what absorption does to the reconstruction
    can be seen on its own. See :mod:`mdx.absorption` for the gauge that keeps ``a`` and ``b``
    from trading their shared phi dependence back and forth.
    """
    from .absorption import (fit_absorption, laplacian_xy_operator, normalise_per_phi,
                             normalise_per_shell, second_derivative_phi_operator,
                             shell_index, trilinear_operator)

    intensity = np.asarray(intensity, dtype=np.float64)
    sigma = np.asarray(sigma, dtype=np.float64)
    frame = np.asarray(frame, dtype=np.float64)
    det_x = np.asarray(det_x, dtype=np.float64)
    det_y = np.asarray(det_y, dtype=np.float64)
    if np.any(sigma <= 0):
        raise ValueError("all sigmas must be positive; filter out zero-count runs first")

    lo, hi = frame_range if frame_range is not None else (frame.min(), frame.max())
    control = np.linspace(lo, hi, n_control)
    M = interpolation_operator(frame, control)
    B = second_derivative_operator(n_control)

    if detector_shape is None:
        detector_shape = ((det_x.min(), det_x.max()), (det_y.min(), det_y.max()))
    a_grids = (
        np.linspace(detector_shape[0][0], detector_shape[0][1], a_shape[0]),
        np.linspace(detector_shape[1][0], detector_shape[1][1], a_shape[1]),
        np.linspace(lo, hi, a_shape[2]),
    )
    Ma = trilinear_operator(np.stack([det_x, det_y, frame], axis=1), a_grids)
    reg = [laplacian_xy_operator(a_shape), second_derivative_phi_operator(a_shape)]

    # If given |s| at each (x, y) control point, strip a's radial component: it is exactly
    # degenerate with the radial profile of I_0 and no amount of data can separate them. See
    # mdx.absorption.normalise_per_shell.
    shell_lab = None
    if shell_s is not None:
        shell_lab, n_shells = shell_index(a_grids, shell_s, n_shells)

    x = np.ones(n_control)
    a_coeffs = np.ones(int(np.prod(a_shape)))
    keep = np.ones(len(intensity), dtype=bool)
    history = []

    for cycle in range(n_cycles):
        b = M @ x
        a = Ma @ a_coeffs
        combined = a * b

        merged, _ = merge(intensity[keep], sigma[keep], combined[keep], group[keep], n_groups)
        z = (intensity / combined - merged[group]) / (sigma / combined)
        finite = np.isfinite(merged[group])
        keep = finite & (np.abs(z) <= outlier_sigma) if outlier_sigma else finite.copy()
        i0 = merged[group]

        # b, against what a and the merged intensity leave over.
        x = _fit_scale(intensity[keep], sigma[keep], (a * i0)[keep], M[keep], B, alpha)
        x = x / np.mean((M[keep] @ x) * a[keep])
        b = M @ x

        # a, given b and I_0 (mdx2 Table 2, row a, with d = 1 and c = 0).
        a_coeffs = fit_absorption(intensity[keep], sigma[keep], (b * i0)[keep], Ma[keep],
                                  reg, [alpha_xy, alpha_phi])
        if shell_lab is not None:
            a_coeffs = normalise_per_shell(a_coeffs, a_shape, shell_lab, n_shells)
        a_coeffs = normalise_per_phi(a_coeffs, a_shape)
        a = Ma @ a_coeffs

        combined = a * b
        chi2 = np.mean(((intensity[keep] - combined[keep] * i0[keep]) / sigma[keep]) ** 2)
        history.append({"cycle": cycle, "chi2": float(chi2), "n_used": int(keep.sum())})
        if verbose:
            print(f"  cycle {cycle}: chi2={chi2:9.4f}  used={keep.sum():>9d}  "
                  f"b in [{b[keep].min():.3f}, {b[keep].max():.3f}]  "
                  f"a in [{a[keep].min():.3f}, {a[keep].max():.3f}]")

    b, a = M @ x, Ma @ a_coeffs
    merged, _ = merge(intensity[keep], sigma[keep], (a * b)[keep], group[keep], n_groups)
    return AbsorptionResult(control=control, x=x, scale=b, a_coeffs=a_coeffs, a_shape=a_shape,
                            a_grids=a_grids, absorption=a, merged=merged, keep=keep,
                            chi2=float(history[-1]["chi2"]), history=history)


def fit_relative_levels(intensity, sigma, scale, dataset_index, group, n_groups, n_datasets):
    """Solve for one overall level per dataset, exactly, with ``I_0`` profiled out.

    Alternating between merging and fitting cannot find these. The information about how two
    sweeps compare lives *only* in the voxels both of them measured; every voxel measured by a
    single sweep defines its own ``I_0`` as whatever that sweep says, so its residual is zero
    for any level at all. Those voxels contribute nothing but they dominate the normal
    equations, and what they say is "stay where you are". On the Si data 54% and 82% of the two
    sweeps' observations are of that kind, and twenty cycles moved the relative level from 1.15
    to 0.93 when the answer was 0.50.

    In logs the model is linear::

        log I_i = log s_d + log(a_i b_i) + log I_0_h

    so subtracting the weighted mean of each voxel's group profiles ``log I_0`` out exactly, and
    what is left is a small linear least-squares problem in one unknown per dataset. Voxels seen
    by one sweep drop out of it identically, which is precisely correct: they know nothing about
    the relative level. One solve replaces any number of cycles.

    Returns a multiplier per dataset, normalised to a geometric mean of one.
    """
    ok = (intensity > 0) & (scale > 0) & np.isfinite(intensity) & np.isfinite(scale)
    if not ok.any():
        return np.ones(n_datasets)

    r = np.log(intensity[ok]) - np.log(scale[ok])
    # var(log I) ~ (sigma/I)^2
    w = (intensity[ok] / sigma[ok]) ** 2
    g, d = group[ok], dataset_index[ok]

    den = np.bincount(g, weights=w, minlength=n_groups)
    gm = np.bincount(g, weights=w * r, minlength=n_groups) / np.maximum(den, 1e-30)
    y = r - gm[g]

    # design: the dataset indicator with each voxel's weighted mean projected out
    A = np.zeros((len(y), n_datasets))
    A[np.arange(len(y)), d] = 1.0
    for j in range(n_datasets):
        col_mean = np.bincount(g, weights=w * A[:, j], minlength=n_groups) \
            / np.maximum(den, 1e-30)
        A[:, j] -= col_mean[g]

    AtA = A.T @ (A * w[:, None])
    Atb = A.T @ (w * y)
    # A constant may move freely between log s and log I_0, so the system is always rank
    # deficient by one, and it collapses to nothing at all when no voxel is shared -- which is
    # the honest answer that nothing can be said. lstsq gives the minimum-norm solution in both
    # cases; solve would simply raise.
    log_s, *_ = np.linalg.lstsq(AtA, Atb, rcond=None)
    log_s -= log_s.mean()
    return np.exp(log_s)


@dataclass
class JointResult:
    merged: np.ndarray           # one intensity per symmetry-equivalent voxel, common scale
    sigma: np.ndarray            # its error
    models: list                 # per dataset: dict of control points, coefficients, grids
    scale: np.ndarray            # a*b of every observation, concatenated
    keep: np.ndarray
    chi2: float
    history: list = field(default_factory=list)


def refine_joint(datasets, group, n_groups, n_control=37, alpha=1.0, n_cycles=20,
                 a_shape=(10, 10, 12), alpha_xy=1.0, alpha_phi=1.0, fit_absorption=True,
                 outlier_sigma=5.0, verbose=False):
    """Refine several datasets against one shared merged intensity.

    ``datasets`` is a list of dicts with keys ``intensity``, ``sigma``, ``frame``, ``x``, ``y``
    and ``frame_range``, one per sweep. ``group`` labels every observation, concatenated in the
    same order, with the symmetry-equivalent voxel it measures.

    Each dataset keeps **its own** ``a`` and ``b``. That is not a convenience: absorption is
    indexed by detector position but depends physically on the direction the beam leaves the
    crystal, so two sweeps at different detector swings do not share an ``a``. What they do
    share is ``I_0``, and that is what puts them on a common scale: each dataset's model must
    reproduce the same merged intensity, so their relative scale is fixed by the data rather
    than by a ratio measured afterwards.

    The gauge is global -- ``mean(a*b) = 1`` over *all* observations at once, not per dataset --
    which is exactly what leaves the relative scales free to be determined.
    """
    from .absorption import (fit_absorption as fit_a, laplacian_xy_operator, normalise_per_phi,
                             second_derivative_phi_operator, trilinear_operator)

    n_obs = sum(len(d["intensity"]) for d in datasets)
    if len(group) != n_obs:
        raise ValueError(f"group has {len(group)} entries for {n_obs} observations")

    intensity = np.concatenate([d["intensity"] for d in datasets]).astype(np.float64)
    sigma = np.concatenate([d["sigma"] for d in datasets]).astype(np.float64)
    if np.any(sigma <= 0):
        raise ValueError("all sigmas must be positive; filter out zero-count runs first")

    dataset_index = np.concatenate([np.full(len(d["intensity"]), i, dtype=np.int64)
                                    for i, d in enumerate(datasets)])

    models, offset = [], 0
    for d in datasets:
        n = len(d["intensity"])
        sl = slice(offset, offset + n)
        offset += n
        lo, hi = d["frame_range"]
        control = np.linspace(lo, hi, n_control)
        m = {
            "slice": sl,
            "control": control,
            "M": interpolation_operator(d["frame"], control),
            "B": second_derivative_operator(n_control),
            "x": np.ones(n_control),
            "a_coeffs": np.ones(int(np.prod(a_shape))),
        }
        if fit_absorption:
            grids = (np.linspace(np.min(d["x"]), np.max(d["x"]), a_shape[0]),
                     np.linspace(np.min(d["y"]), np.max(d["y"]), a_shape[1]),
                     np.linspace(lo, hi, a_shape[2]))
            m["a_grids"] = grids
            m["Ma"] = trilinear_operator(np.stack([d["x"], d["y"], d["frame"]], axis=1), grids)
            m["reg"] = [laplacian_xy_operator(a_shape), second_derivative_phi_operator(a_shape)]
        models.append(m)

    def combined_scale():
        out = np.empty(n_obs)
        for m in models:
            b = m["M"] @ m["x"]
            out[m["slice"]] = b * (m["Ma"] @ m["a_coeffs"]) if fit_absorption else b
        return out

    keep = np.ones(n_obs, dtype=bool)
    history = []

    for cycle in range(n_cycles):
        scale = combined_scale()
        merged, _ = merge(intensity[keep], sigma[keep], scale[keep], group[keep], n_groups)
        z = (intensity / scale - merged[group]) / (sigma / scale)
        finite = np.isfinite(merged[group])
        keep = finite & (np.abs(z) <= outlier_sigma) if outlier_sigma else finite.copy()
        i0 = merged[group]

        for m in models:
            sl = m["slice"]
            k = keep[sl]
            if not k.any():
                continue
            a_loc = (m["Ma"] @ m["a_coeffs"]) if fit_absorption else np.ones(sl.stop - sl.start)
            m["x"] = _fit_scale(intensity[sl][k], sigma[sl][k], (a_loc * i0[sl])[k],
                                m["M"][k], m["B"], alpha)
            if fit_absorption:
                b_loc = m["M"] @ m["x"]
                m["a_coeffs"] = fit_a(intensity[sl][k], sigma[sl][k], (b_loc * i0[sl])[k],
                                     m["Ma"][k], m["reg"], [alpha_xy, alpha_phi])
                m["a_coeffs"] = normalise_per_phi(m["a_coeffs"], a_shape)

        # The per-sweep levels, solved exactly rather than chased. Alternating cannot move them:
        # see fit_relative_levels.
        scale = combined_scale()
        if len(models) > 1:
            levels = fit_relative_levels(intensity[keep], sigma[keep], scale[keep],
                                         dataset_index[keep], group[keep], n_groups,
                                         len(models))
            for m, s in zip(models, levels):
                m["x"] = m["x"] * s

        # One gauge for all datasets together. Fixing each separately would pin every dataset
        # to its own mean and throw away exactly the relative scale we are trying to measure.
        scale = combined_scale()
        norm = np.mean(scale[keep])
        for m in models:
            m["x"] = m["x"] / norm
        scale = combined_scale()

        chi2 = np.mean(((intensity[keep] - scale[keep] * i0[keep]) / sigma[keep]) ** 2)
        history.append({"cycle": cycle, "chi2": float(chi2), "n_used": int(keep.sum())})
        if verbose:
            levels = " ".join(f"<ab>_{i}={np.mean(scale[m['slice']][keep[m['slice']]]):.3f}"
                              for i, m in enumerate(models))
            print(f"  cycle {cycle}: chi2={chi2:8.4f}  used={keep.sum():>9d}  {levels}")

    scale = combined_scale()
    merged, weight = merge(intensity[keep], sigma[keep], scale[keep], group[keep], n_groups)
    with np.errstate(divide="ignore"):
        merged_sigma = np.where(weight > 0, 1.0 / np.sqrt(np.where(weight > 0, weight, 1)),
                                np.nan)
    return JointResult(merged=merged, sigma=merged_sigma, models=models, scale=scale,
                       keep=keep, chi2=float(history[-1]["chi2"]), history=history)


@dataclass
class ScaleBackgroundResult:
    control: np.ndarray          # frame number of each b control point
    x: np.ndarray                # fitted b at those control points
    scale: np.ndarray            # b of each observation
    offset: np.ndarray           # c of each observation
    coeffs: np.ndarray           # Chebyshev coefficients of f(s)
    s_range: tuple               # the s interval the polynomials were built on
    g_control: np.ndarray        # frame number of each g control point
    g_x: np.ndarray              # fitted g at those control points
    merged: np.ndarray
    keep: np.ndarray
    chi2: float
    history: list = field(default_factory=list)

    def f_of_s(self, s):
        from .background import chebyshev_design
        return chebyshev_design(np.atleast_1d(s), len(self.coeffs), self.s_range) @ self.coeffs


def refine_scale_and_background(
        intensity, sigma, frame, s, group, n_groups,
        n_control=37, alpha=1.0, n_cycles=15,
        n_cheb=13, lam_offset=1.0, fit_g=True, n_g_control=13, alpha_g=10.0,
        positive=True, gauge_min_zero=False, outlier_sigma=5.0, frame_range=None,
        verbose=False):
    """Refine ``I = b(phi) * I_0 + g(phi) * f(s)`` jointly.

    The offset does not see ``b``: the background does not care how much crystal is in the
    beam. See :mod:`mdx.background` for why ``lam_offset`` is load bearing rather than
    cosmetic, and why the result has to be checked against it.
    """
    from .background import chebyshev_design, enforce_positive, fit_offset_profiled

    intensity = np.asarray(intensity, dtype=np.float64)
    sigma = np.asarray(sigma, dtype=np.float64)
    frame = np.asarray(frame, dtype=np.float64)
    s = np.asarray(s, dtype=np.float64)
    if np.any(sigma <= 0):
        raise ValueError("all sigmas must be positive; filter out zero-count runs first")

    lo, hi = frame_range if frame_range is not None else (frame.min(), frame.max())
    control = np.linspace(lo, hi, n_control)
    M = interpolation_operator(frame, control)
    B = second_derivative_operator(n_control)

    g_control = np.linspace(lo, hi, n_g_control)
    Mg = interpolation_operator(frame, g_control)
    Bg = second_derivative_operator(n_g_control)

    s_range = (float(s.min()), float(s.max()))
    C = chebyshev_design(s, n_cheb, s_range)
    s_grid = np.linspace(s_range[0], s_range[1], 400)
    C_grid = chebyshev_design(s_grid, n_cheb, s_range)

    x = np.ones(n_control)
    g_x = np.ones(n_g_control)
    coeffs = np.zeros(n_cheb)
    keep = np.ones(len(intensity), dtype=bool)
    history = []

    for cycle in range(n_cycles):
        b = M @ x
        g = Mg @ g_x
        c = g * (C @ coeffs)

        # Merge. From I = b*I_0 + c the observation on the common scale is (I - c)/b, which is
        # mdx2's equation 5 with scale b and offset c.
        merged, _ = merge(intensity[keep] - c[keep], sigma[keep], b[keep], group[keep], n_groups)

        z = ((intensity - c) / b - merged[group]) / (sigma / b)
        finite = np.isfinite(merged[group])
        keep = finite & (np.abs(z) <= outlier_sigma) if outlier_sigma else finite.copy()
        i0 = merged[group]

        # b, with the offset moved to the right hand side (mdx2 Table 2, row b).
        x = _fit_scale(intensity[keep] - c[keep], sigma[keep], i0[keep], M[keep], B, alpha)
        x = x / np.mean(M[keep] @ x)
        b = M @ x

        # f(s), with I_0 profiled out rather than alternated against; see the note in
        # mdx.background.fit_offset_profiled for why alternating is hopeless here.
        gk = np.unique(group[keep], return_inverse=True)[1]
        coeffs = fit_offset_profiled(intensity[keep], sigma[keep], b[keep], g[keep],
                                     C[keep], gk, int(gk.max()) + 1, lam_offset)
        resid = intensity - b * i0
        if positive:
            coeffs = enforce_positive(coeffs, C_grid, gauge_min_zero=gauge_min_zero)
        f = C @ coeffs

        if fit_g:
            g_x = _fit_scale(resid[keep], sigma[keep], f[keep], Mg[keep], Bg, alpha_g)
            # g and f are degenerate against a common factor; pin g's mean at one.
            mean_g = np.mean(Mg[keep] @ g_x)
            if mean_g > 0:
                g_x = g_x / mean_g
                coeffs = coeffs * mean_g
            g = Mg @ g_x
            f = C @ coeffs

        c = g * f
        chi2 = np.mean(((intensity[keep] - b[keep] * i0[keep] - c[keep]) / sigma[keep]) ** 2)
        history.append({"cycle": cycle, "chi2": float(chi2), "n_used": int(keep.sum())})
        if verbose:
            print(f"  cycle {cycle}: chi2={chi2:9.4f}  used={keep.sum():>9d}  "
                  f"b in [{b[keep].min():.3f}, {b[keep].max():.3f}]  "
                  f"c in [{c[keep].min():.4g}, {c[keep].max():.4g}]")

    b, g = M @ x, Mg @ g_x
    c = g * (C @ coeffs)
    merged, _ = merge(intensity[keep] - c[keep], sigma[keep], b[keep], group[keep], n_groups)
    return ScaleBackgroundResult(
        control=control, x=x, scale=b, offset=c, coeffs=coeffs, s_range=s_range,
        g_control=g_control, g_x=g_x, merged=merged, keep=keep,
        chi2=float(history[-1]["chi2"]), history=history)
