"""The excess background offset, ``c``.

Air, the capillary and the mount scatter too, and unlike the crystal they do not care how much
of the sample is standing in the beam. mdx2 encodes that in the nesting of its equation 14,

    I_predicted = a * d * [b * I_0 + c]

where the offset ``c`` sits outside ``b``: it is not multiplied by the illuminated volume. With
``a`` and ``d`` not yet implemented this reduces to ``I = b * I_0 + c``.

Background sources are near enough isotropic that they vary only with the scattering angle, so
``c`` is modelled here as a Chebyshev series in the scattering vector magnitude ``s``, times an
optional smooth scale in the rotation angle:

    c(s, phi) = g(phi) * f(s),    f(s) = sum_k  a_k T_k(x(s))

mdx2 instead interpolates ``c`` on a 2D grid in (s, phi); this is a separable, lower rank
version of the same idea, and being a polynomial it is smooth by construction, so it needs no
curvature regularizer -- only the L2 pull towards zero.

WHY THE L2 PULL IS NOT OPTIONAL
-------------------------------
``s`` is a function of ``hkl``, so ``f(s)`` lives in the same space as the merged intensity. The
only thing distinguishing a radial background from the spherically averaged diffuse scattering
is that ``I_0`` is multiplied by ``b(phi)`` and the background is not, so the whole lever is how
much ``b`` varies over the scan.

Once ``g`` is free the problem is worse than ill conditioned, it is exactly degenerate:

    I_0 -> I_0 + alpha * f(s)      together with      c -> c - alpha * b(phi) * f(s)

predicts identical intensities for every observation, for any alpha. Nothing in the data picks
alpha. What picks it is the L2 penalty, which selects the smallest offset compatible with the
fit, plus the requirement that the offset be positive. This is the same reasoning mdx2 gives in
its section 2.1, and the same remedy.

Because of that, the answer must be checked against the strength of the penalty. If it moves,
the data is not determining the background and the prior is.
"""

import numpy as np


def reciprocal_magnitude(hkl, unit_cell):
    """|s| in inverse angstroms for fractional Miller indices, given (a, b, c, al, be, ga)."""
    a, b, c, alpha, beta, gamma = np.asarray(unit_cell, dtype=np.float64)
    ca, cb, cg = np.cos(np.deg2rad([alpha, beta, gamma]))
    # direct metric tensor, then its inverse is the reciprocal one
    G = np.array([
        [a * a, a * b * cg, a * c * cb],
        [a * b * cg, b * b, b * c * ca],
        [a * c * cb, b * c * ca, c * c],
    ])
    G_star = np.linalg.inv(G)
    hkl = np.asarray(hkl, dtype=np.float64)
    sq = np.einsum("ij,jk,ik->i", hkl, G_star, hkl)
    return np.sqrt(np.clip(sq, 0, None))


def chebyshev_design(s, n_terms, s_range=None):
    """Dense (N, n_terms) Chebyshev design matrix ``C`` with ``f = C @ a``.

    ``s`` is mapped onto the [-1, 1] interval the polynomials are orthogonal over. Values
    outside ``s_range`` are clamped, since Chebyshev polynomials diverge fast outside it.
    """
    if n_terms < 1:
        raise ValueError("need at least one Chebyshev term")
    s = np.asarray(s, dtype=np.float64)
    lo, hi = s_range if s_range is not None else (s.min(), s.max())
    if hi <= lo:
        raise ValueError("s_range must be non-empty")
    x = np.clip(2.0 * (s - lo) / (hi - lo) - 1.0, -1.0, 1.0)
    return np.polynomial.chebyshev.chebvander(x, n_terms - 1)


def project_out_merged(r, b, sigma, group, n_groups):
    """Subtract off whatever the crystal signal could explain: ``r - b * I_0(r)``.

    For fixed ``b`` the merged intensity that minimises chi^2 has a closed form, the
    inverse-variance weighted mean of ``(I - c)/b`` over equivalent observations. Substituting
    it back leaves a residual that is a *linear* function of ``r``, which is what lets the
    offset be solved for exactly instead of chased.
    """
    inv_var = 1.0 / sigma**2
    num = np.bincount(group, weights=b * r * inv_var, minlength=n_groups)
    den = np.bincount(group, weights=b * b * inv_var, minlength=n_groups)
    i0 = np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)
    return r - b * i0[group]


def fit_offset_profiled(intensity, sigma, b, scale_phi, C, group, n_groups, lam):
    """Solve for the Chebyshev coefficients of ``f(s)`` with ``I_0`` eliminated analytically.

    The obvious approach -- alternate between merging for ``I_0`` and fitting ``c`` against the
    leftover residual -- is correct but converges at a crawl, because ``I_0`` and ``c`` are
    nearly the same degree of freedom: a radial offset is only distinguishable from the
    spherically averaged signal through the fact that ``I_0`` is multiplied by ``b`` and the
    offset is not. The whole lever is ``var(b)/mean(b)^2``, a *second order* quantity, ~0.4% for
    a scale that swings 21%. Alternating minimisation on parameters that correlated takes
    thousands of cycles to move; mdx2 gets away with it only because its background is measured
    beforehand and ``c`` is a small leftover.

    So instead of iterating, profile ``I_0`` out. Since it is linear in the data, chi^2 with it
    substituted is still quadratic in the offset coefficients, and one linear solve gives the
    exact minimiser:

        minimise || (I - Q)(I - C a) / sigma ||^2 + lam ||a||^2

    where ``(I - Q)`` is :func:`project_out_merged`. Thirteen unknowns, solved directly.
    """
    y = project_out_merged(intensity, b, sigma, group, n_groups)
    X = np.column_stack([
        project_out_merged(scale_phi * C[:, k], b, sigma, group, n_groups)
        for k in range(C.shape[1])
    ])

    A = X / sigma[:, None]
    rhs = y / sigma
    AtA = A.T @ A
    Atb = A.T @ rhs
    if lam > 0:
        # Normalise like REGALS so a given lambda means the same thing regardless of the size
        # of the data set or the noise level.
        AtA = AtA + lam * (np.trace(AtA) / len(AtA)) * np.eye(len(AtA))
    return np.linalg.solve(AtA, Atb)


def enforce_positive(coeffs, C_grid, max_iter=20, gauge_min_zero=False):
    """Make ``f(s)`` non-negative, optionally with its minimum pulled down to touch zero.

    Negative values are clipped away and projected back onto the polynomial basis by least
    squares, since a clipped polynomial is not one.

    ``gauge_min_zero`` reproduces mdx2's extra step of subtracting a constant so that at least
    one point of the offset sits at zero. BEWARE: that step is only appropriate when a measured
    background has already been subtracted and ``c`` is merely the leftover excess, which is the
    situation mdx2 is written for -- it says so outright, assuming "the experimental background
    has been correctly subtracted". Applied to data with no background measurement it silently
    removes the whole flat part of the background, which is most of it, and the fit will report
    an offset of nearly zero however much background is really there. It is off by default here
    for that reason.

    The constant shift is exact in this basis: T_0 = 1, so it is a change to a_0 alone.
    """
    coeffs = coeffs.copy()
    for _ in range(max_iter):
        f = C_grid @ coeffs
        if f.min() >= 0:
            break
        clipped = np.clip(f, 0, None)
        coeffs, *_ = np.linalg.lstsq(C_grid, clipped, rcond=None)
    if gauge_min_zero:
        coeffs[0] -= (C_grid @ coeffs).min()
    return coeffs
