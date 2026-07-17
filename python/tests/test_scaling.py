"""Tests for the scaling machinery.

The one that matters is :func:`test_recovers_known_scale`: build data whose scale we chose
ourselves, then check the refinement finds it without being told.
"""

import numpy as np
import pytest

from mdx import filters, scaling, symmetry


def make_data(n_groups=400, n_obs=20000, seed=0, noise=True, scale_fn=None):
    """Synthetic observations of ``n_groups`` voxels, distorted by a known scale."""
    rng = np.random.default_rng(seed)
    frames = rng.uniform(1, 3600, n_obs)
    group = rng.integers(0, n_groups, n_obs)
    i0_true = rng.uniform(50, 500, n_groups)
    if scale_fn is None:
        def scale_fn(f):
            return 1.0 + 0.4 * np.sin(2 * np.pi * f / 3600) + 0.15 * np.cos(6 * np.pi * f / 3600)
    b_true = scale_fn(frames)

    clean = b_true * i0_true[group]
    if noise:
        counts = rng.poisson(np.clip(clean, 1, None))
        intensity = counts.astype(float)
        sigma = np.sqrt(np.clip(counts, 1, None))
    else:
        intensity = clean
        sigma = np.ones(n_obs)
    return intensity, sigma, frames, group, n_groups, i0_true, b_true, scale_fn


def test_interpolation_operator_reproduces_linear_function():
    control = np.linspace(0, 10, 6)
    x = 3.0 + 2.0 * control                       # a straight line is interpolated exactly
    coord = np.array([0.0, 1.7, 5.5, 10.0])
    got = scaling.interpolation_operator(coord, control) @ x
    np.testing.assert_allclose(got, 3.0 + 2.0 * coord, rtol=1e-12)


def test_interpolation_rows_sum_to_one_and_clamp():
    control = np.linspace(0, 10, 6)
    M = scaling.interpolation_operator(np.array([-5.0, 3.0, 99.0]), control)
    np.testing.assert_allclose(np.asarray(M.sum(axis=1)).ravel(), 1.0)
    ones = np.ones(len(control))
    np.testing.assert_allclose(M @ ones, 1.0)          # partition of unity
    x = np.arange(6, dtype=float)
    np.testing.assert_allclose((M @ x)[[0, 2]], [0.0, 5.0])   # clamped to the end points


def test_second_derivative_annihilates_straight_lines():
    B = scaling.second_derivative_operator(8)
    control = np.arange(8, dtype=float)
    np.testing.assert_allclose(B @ (2.0 + 3.0 * control), 0.0, atol=1e-12)
    assert not np.allclose(B @ control**2, 0.0)


def test_merge_is_inverse_variance_weighted():
    intensity = np.array([10.0, 20.0])
    sigma = np.array([1.0, 2.0])          # first is 4x the weight of the second
    merged, _ = scaling.merge(intensity, sigma, np.ones(2), np.zeros(2, dtype=int), 1)
    expected = (10.0 / 1.0 + 20.0 / 4.0) / (1.0 / 1.0 + 1.0 / 4.0)
    np.testing.assert_allclose(merged[0], expected)


def test_recovers_known_scale():
    """The point of the whole module: find a scale it was never given."""
    intensity, sigma, frames, group, n_groups, _, b_true, _ = make_data()
    res = scaling.refine_scale(intensity, sigma, frames, group, n_groups,
                               n_control=25, alpha=0.1, n_cycles=15)
    fitted = res.scale
    # b and I_0 are only determined up to a common factor, so compare after gauge fixing.
    ratio = (fitted / b_true)
    assert ratio.std() / ratio.mean() < 0.02, "recovered scale is not proportional to the truth"
    assert res.chi2 < 3.0


def test_recovers_representable_scale_almost_exactly_without_noise():
    """With no noise and a scale the model can represent, the fit should be near-exact.

    A straight line is reproduced exactly by linear interpolation on any control grid, and is
    annihilated by the second-derivative regularizer, so nothing here biases the answer and any
    error is the solver's own.
    """
    intensity, sigma, frames, group, n_groups, _, b_true, _ = make_data(
        noise=False, scale_fn=lambda f: 1.0 + 0.3 * f / 3600)
    res = scaling.refine_scale(intensity, sigma, frames, group, n_groups,
                               n_control=25, alpha=1e-6, n_cycles=20, outlier_sigma=None)
    ratio = res.scale / b_true
    assert ratio.std() / ratio.mean() < 1e-6


def test_interpolation_error_shrinks_with_more_control_points():
    """A sinusoid is not representable by a piecewise-linear model, so the fit has a floor.

    That floor is the interpolation error and must fall as the control grid is refined; this
    pins down that the residual in such a fit is discretisation and not a mistake.
    """
    intensity, sigma, frames, group, n_groups, _, b_true, _ = make_data(noise=False)
    errors = []
    for n_control in (13, 25, 49):
        res = scaling.refine_scale(intensity, sigma, frames, group, n_groups,
                                   n_control=n_control, alpha=1e-8, n_cycles=15,
                                   outlier_sigma=None)
        ratio = res.scale / b_true
        errors.append(ratio.std() / ratio.mean())
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] < 1e-3
    # halving the spacing should cut the error of a piecewise-linear fit by roughly four
    assert 2.0 < errors[0] / errors[1] < 8.0


def test_flat_scale_stays_flat():
    intensity, sigma, frames, group, n_groups, _, _, _ = make_data(
        scale_fn=lambda f: np.ones_like(f))
    res = scaling.refine_scale(intensity, sigma, frames, group, n_groups,
                               n_control=25, alpha=1.0, n_cycles=10)
    np.testing.assert_allclose(res.scale, 1.0, rtol=0.05)


def test_gauge_is_fixed():
    intensity, sigma, frames, group, n_groups, _, _, _ = make_data()
    res = scaling.refine_scale(intensity, sigma, frames, group, n_groups, n_cycles=8)
    np.testing.assert_allclose(np.mean(res.scale[res.keep]), 1.0, rtol=1e-6)


def test_outliers_are_rejected_and_do_not_bias_the_scale():
    intensity, sigma, frames, group, n_groups, _, b_true, _ = make_data(seed=3)
    spoiled = intensity.copy()
    bad = np.arange(0, len(intensity), 200)          # 0.5% wildly wrong, as a hot pixel would be
    spoiled[bad] *= 60.0

    clean = scaling.refine_scale(intensity, sigma, frames, group, n_groups,
                                 n_control=25, alpha=0.1, n_cycles=15)
    dirty = scaling.refine_scale(spoiled, sigma, frames, group, n_groups,
                                 n_control=25, alpha=0.1, n_cycles=15)

    assert dirty.keep.sum() < len(spoiled)
    assert not dirty.keep[bad].any(), "the injected outliers were not rejected"
    np.testing.assert_allclose(dirty.scale, clean.scale, rtol=0.02)


def test_regularization_smooths():
    intensity, sigma, frames, group, n_groups, _, _, _ = make_data(n_obs=4000, seed=5)
    rough = scaling.refine_scale(intensity, sigma, frames, group, n_groups,
                                 n_control=60, alpha=1e-6, n_cycles=8)
    smooth = scaling.refine_scale(intensity, sigma, frames, group, n_groups,
                                  n_control=60, alpha=1e3, n_cycles=8)
    curvature = lambda r: np.abs(np.diff(r.x, 2)).sum()
    assert curvature(smooth) < curvature(rough)


def test_zero_sigma_is_refused():
    intensity, sigma, frames, group, n_groups, _, _, _ = make_data(n_obs=100)
    sigma[0] = 0.0
    with pytest.raises(ValueError, match="positive"):
        scaling.refine_scale(intensity, sigma, frames, group, n_groups)


# --- symmetry -------------------------------------------------------------------------

def test_m3m_has_48_operators_and_is_a_group():
    ops = symmetry.operators("m-3m")
    assert len(ops) == 48
    assert len({tuple(o.ravel()) for o in ops}) == 48
    for o in ops:
        assert round(abs(np.linalg.det(o))) == 1
    # closed under composition
    keys = {tuple(o.ravel()) for o in ops}
    rng = np.random.default_rng(0)
    for _ in range(50):
        a, b = ops[rng.integers(48)], ops[rng.integers(48)]
        assert tuple((a @ b).ravel()) in keys


@pytest.mark.parametrize("group,n", [("-1", 2), ("2/m", 4), ("mmm", 8), ("4/mmm", 16),
                                     ("m-3", 24), ("m-3m", 48)])
def test_laue_group_orders(group, n):
    assert len(symmetry.operators(group)) == n


def test_unknown_laue_group_is_refused():
    with pytest.raises(ValueError, match="unknown Laue group"):
        symmetry.operators("cubic-ish")


def test_asu_groups_equivalent_voxels_together():
    ops = symmetry.operators("m-3m")
    # (1,2,3) and its images must all land in one group; (1,1,4) is a different orbit.
    orbit = np.unique(np.array([op @ np.array([1, 2, 3]) for op in ops]), axis=0)
    other = np.array([[1, 1, 4], [4, 1, 1]])
    index = np.concatenate([orbit, other])
    labels, n = symmetry.asu_group_index(index, ops)
    assert len(np.unique(labels[:len(orbit)])) == 1
    assert len(np.unique(labels[len(orbit):])) == 1
    assert labels[0] != labels[-1]
    assert n == 2


def test_asu_is_chunk_invariant():
    ops = symmetry.operators("m-3m")
    rng = np.random.default_rng(1)
    index = rng.integers(-6, 7, size=(5000, 3))
    a, _ = symmetry.asu_group_index(index, ops)
    b, _ = symmetry.asu_group_index(index, ops, chunk=97)
    # labels are arbitrary; the partition they induce is not
    assert np.array_equal(a[:, None] == a[None, :5], b[:, None] == b[None, :5])


# --- filters --------------------------------------------------------------------------

def test_bragg_mask_excludes_a_ball_around_integers():
    hkl = np.array([[0.0, 0, 0], [1.0, 2.0, 3.0], [0.5, 0, 0], [1.05, 2.0, 3.0]])
    keep = filters.bragg_mask(hkl, radius=0.2)
    np.testing.assert_array_equal(keep, [False, False, True, False])


def test_redundancy_mask_drops_singletons():
    group = np.array([0, 0, 1, 2, 2, 2])
    keep = filters.redundancy_mask(group, 3, min_multiplicity=2)
    np.testing.assert_array_equal(keep, [True, True, False, True, True, True])


def test_sampling_and_counting_masks():
    np.testing.assert_array_equal(
        filters.sampling_mask(np.array([1, 500, 200000]), max_pixels=5000), [True, True, False])
    np.testing.assert_array_equal(
        filters.counting_mask(np.array([0.0, 5.0, 50.0]), min_counts=10), [False, False, True])


# --- background / offset ---------------------------------------------------------------

from mdx import background


def make_data_with_background(n_groups=600, n_obs=60000, seed=11, bkg_frac=0.30,
                              b_amp=0.2, noise=True):
    """Observations of I = b(phi)*I0 + c(s), with a background we chose ourselves."""
    rng = np.random.default_rng(seed)
    frames = rng.uniform(1, 3600, n_obs)
    group = rng.integers(0, n_groups, n_obs)
    s_of_group = rng.uniform(0.2, 1.8, n_groups)
    s = s_of_group[group]
    i0_true = rng.uniform(100, 400, n_groups)

    b_true = 1.0 + b_amp * np.sin(2 * np.pi * frames / 3600)
    c_true = bkg_frac * i0_true.mean() * (0.4 + np.exp(-2.0 * s))   # smooth, positive, decaying
    clean = b_true * i0_true[group] + c_true
    if noise:
        counts = rng.poisson(np.clip(clean, 1, None))
        intensity, sigma = counts.astype(float), np.sqrt(np.clip(counts, 1, None))
    else:
        intensity, sigma = clean, np.ones(n_obs)
    return intensity, sigma, frames, s, group, n_groups, i0_true, b_true, c_true


def test_reciprocal_magnitude_cubic():
    # for a cubic cell |s| = sqrt(h^2+k^2+l^2)/a
    hkl = np.array([[1.0, 0, 0], [1.0, 1, 0], [2.0, 0, 0]])
    got = background.reciprocal_magnitude(hkl, [5.0, 5.0, 5.0, 90, 90, 90])
    np.testing.assert_allclose(got, np.array([1.0, np.sqrt(2), 2.0]) / 5.0, rtol=1e-12)


def test_chebyshev_design_reproduces_polynomials():
    s = np.linspace(0, 2, 50)
    C = background.chebyshev_design(s, 5, (0, 2))
    x = 2 * s / 2 - 1
    np.testing.assert_allclose(C[:, 0], 1.0)
    np.testing.assert_allclose(C[:, 1], x, atol=1e-12)
    np.testing.assert_allclose(C[:, 2], 2 * x**2 - 1, atol=1e-12)


def test_enforce_positive_touches_zero():
    s_grid = np.linspace(0, 2, 200)
    C = background.chebyshev_design(s_grid, 6, (0, 2))
    coeffs, *_ = np.linalg.lstsq(C, 5.0 - 3.0 * s_grid, rcond=None)   # goes negative
    fixed = background.enforce_positive(coeffs, C, gauge_min_zero=True)
    f = C @ fixed
    assert f.min() >= -1e-8
    np.testing.assert_allclose(f.min(), 0.0, atol=1e-6)


def test_recovers_planted_background_and_scale():
    """The whole point: find a background we planted, without eating the signal."""
    I, sig, fr, s, g, ng, i0_true, b_true, c_true = make_data_with_background()
    res = scaling.refine_scale_and_background(
        I, sig, fr, s, g, ng, n_control=25, alpha=0.1, n_cheb=13,
        lam_offset=1e-4, fit_g=False, n_cycles=25)

    ratio = res.scale / b_true
    assert ratio.std() / ratio.mean() < 0.03, "scale not recovered"
    # the offset is only pinned up to the min-zero gauge, so compare its shape
    dc = (res.offset - c_true)
    assert np.abs(dc - dc.mean()).std() / c_true.mean() < 0.15, "background shape not recovered"


def test_background_does_not_eat_the_signal():
    """With no background present, the offset should stay small rather than invent one."""
    I, sig, fr, s, g, ng, i0_true, b_true, _ = make_data_with_background(bkg_frac=0.0)
    res = scaling.refine_scale_and_background(
        I, sig, fr, s, g, ng, n_control=25, alpha=0.1, n_cheb=13,
        lam_offset=1.0, fit_g=False, n_cycles=20)
    assert res.offset.max() < 0.15 * I.mean(), "offset ate signal that was not background"


def test_offset_is_not_multiplied_by_the_illuminated_volume():
    """The structural claim: c sits outside b, so a wobbling crystal must not move it.

    Build data where the background is genuinely constant in phi while b swings hard. If the
    model wrongly scaled c by b it could not fit this, and chi^2 would suffer.
    """
    I, sig, fr, s, g, ng, *_ = make_data_with_background(b_amp=0.35, bkg_frac=0.5)
    res = scaling.refine_scale_and_background(
        I, sig, fr, s, g, ng, n_control=25, alpha=0.1, n_cheb=13,
        lam_offset=1e-4, fit_g=False, n_cycles=25)
    assert res.chi2 < 2.0


def test_positivity_keeps_the_offset_non_negative():
    I, sig, fr, s, g, ng, *_ = make_data_with_background(bkg_frac=0.05)
    res = scaling.refine_scale_and_background(
        I, sig, fr, s, g, ng, n_control=25, alpha=0.1, n_cheb=13,
        lam_offset=1e-3, fit_g=False, positive=True, n_cycles=15)
    assert res.offset.min() >= -1e-6


def test_absolute_background_level_is_recovered_without_the_mdx2_gauge():
    """The level, not just the shape, provided we do not throw it away.

    A radial offset is separable from the spherically averaged signal only because I_0 is
    multiplied by b and the offset is not, so the whole lever is b's swing. Given that lever the
    absolute level is measurable -- unless mdx2's min-zero gauge subtracts it first.
    """
    I, sig, fr, s, g, ng, _, _, c_true = make_data_with_background(bkg_frac=0.30, b_amp=0.2)
    res = scaling.refine_scale_and_background(
        I, sig, fr, s, g, ng, n_control=25, alpha=0.1, n_cheb=13, lam_offset=1e-4,
        fit_g=False, gauge_min_zero=False, n_cycles=40)
    assert np.abs(res.offset.mean() / c_true.mean() - 1) < 0.15, (
        f"absolute level off: got {res.offset.mean():.3f}, planted {c_true.mean():.3f}")


def test_mdx2_gauge_destroys_the_absolute_level():
    """Pins down the trap: with the gauge on, a large background is reported as almost none."""
    I, sig, fr, s, g, ng, _, _, c_true = make_data_with_background(bkg_frac=0.30, b_amp=0.2)
    res = scaling.refine_scale_and_background(
        I, sig, fr, s, g, ng, n_control=25, alpha=0.1, n_cheb=13, lam_offset=1e-4,
        fit_g=False, gauge_min_zero=True, n_cycles=40)
    assert res.offset.mean() < 0.5 * c_true.mean()


# --- Blessing-style median/MAD rejection ------------------------------------------------

def test_group_median_matches_numpy():
    rng = np.random.default_rng(0)
    group = rng.integers(0, 20, 500)
    values = rng.normal(size=500)
    got = scaling.group_median(values, group, 20)
    for g in range(20):
        np.testing.assert_allclose(got[g], np.median(values[group == g]))


def test_group_median_handles_empty_groups():
    got = scaling.group_median(np.array([1.0, 2.0]), np.array([0, 0]), 3)
    np.testing.assert_allclose(got[0], 1.5)
    assert np.isnan(got[1]) and np.isnan(got[2])


def test_mad_rejection_catches_a_hot_pixel_that_sigma_clipping_would_miss():
    """Why median/MAD and not sigma: a Poisson outlier hides behind its own error bar."""
    n = 20
    I = np.full(n, 10.0)
    I[0] = 618056.0                      # a real hot pixel, from the Si data
    sigma = np.sqrt(I)                   # Poisson: the outlier's sigma is enormous
    group = np.zeros(n, dtype=int)

    good = scaling.robust_outlier_mask(I, sigma, np.ones(n), group, 1, threshold=3.0)
    assert not good[0], "the hot pixel survived MAD rejection"
    assert good[1:].all(), "MAD rejection ate the good observations"

    # and the merge is dragged badly if it is left in
    dirty, _ = scaling.merge(I, sigma, np.ones(n), group, 1)
    clean, _ = scaling.merge(I[good], sigma[good], np.ones(good.sum()), group[good], 1)
    assert abs(clean[0] - 10.0) < 0.1
    assert dirty[0] > 10.4, "expected the hot pixel to bias the merge"


def test_mad_rejection_leaves_clean_data_alone():
    rng = np.random.default_rng(1)
    group = np.repeat(np.arange(200), 20)
    I = rng.poisson(100, len(group)).astype(float)
    good = scaling.robust_outlier_mask(I, np.sqrt(I), np.ones(len(I)), group, 200,
                                       threshold=3.0)
    # 3 MAD is about 2 sigma, so a few percent of clean Gaussian-ish data goes; not more
    assert good.mean() > 0.90, f"rejected {100*(1-good.mean()):.1f}% of clean data"


def test_mad_rejection_declines_to_judge_low_multiplicity():
    """Two observations cannot tell you which of them is wrong."""
    I = np.array([10.0, 1e6, 10.0, 1e6])
    group = np.array([0, 0, 1, 1])
    good = scaling.robust_outlier_mask(I, np.sqrt(I), np.ones(4), group, 2, threshold=3.0,
                                       min_multiplicity=4)
    assert good.all(), "rejected on a multiplicity of two, where MAD is meaningless"


def test_mad_rejection_survives_zero_mad():
    """Identical values give MAD 0; that must not condemn everything."""
    I = np.array([5.0] * 10)
    good = scaling.robust_outlier_mask(I, np.sqrt(I), np.ones(10), np.zeros(10, dtype=int), 1)
    assert good.all()


def test_zero_mad_does_not_let_an_outlier_through():
    """The hole the sigma floor exists to close.

    Where more than half a voxel's observations are identical the MAD is exactly zero, and a
    bare MAD test then finds no deviation significant, however large.
    """
    I = np.array([5.0] * 15 + [1e6])
    good = scaling.robust_outlier_mask(I, np.sqrt(I), np.ones(16), np.zeros(16, dtype=int), 1)
    assert not good[-1], "an outlier walked through a zero MAD"
    assert good[:-1].all()


def test_mad_rejection_uses_the_scaled_intensity():
    """Observations must be compared on the common scale, not as recorded."""
    I = np.array([10.0, 20.0, 10.0, 20.0, 10.0, 20.0])
    scale = np.array([1.0, 2.0, 1.0, 2.0, 1.0, 2.0])   # all the same once scaled
    good = scaling.robust_outlier_mask(I, np.sqrt(I), scale, np.zeros(6, dtype=int), 1)
    assert good.all(), "identical scaled intensities were rejected"
