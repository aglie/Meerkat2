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
