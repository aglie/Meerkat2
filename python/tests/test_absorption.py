"""Tests for the absorption correction.

The one that matters is test_recovers_planted_absorption: build data distorted by an
absorption surface we chose, then check the refinement finds it.
"""

import numpy as np
import pytest

from mdx import absorption, scaling


def make_absorbed_data(n_groups=500, n_obs=60000, seed=7, a_amp=0.10, noise=True):
    """I = a(x,y,phi) * b(phi) * I0, with a and b both of our choosing."""
    rng = np.random.default_rng(seed)
    frames = rng.uniform(1, 3600, n_obs)
    # symmetry scatters equivalent observations all over the detector; that is what makes an
    # absorption surface measurable at all
    x = rng.uniform(0, 1000, n_obs)
    y = rng.uniform(0, 1000, n_obs)
    group = rng.integers(0, n_groups, n_obs)
    i0_true = rng.uniform(100, 400, n_groups)

    b_true = 1.0 + 0.15 * np.sin(2 * np.pi * frames / 3600)
    a_raw = (1.0 + a_amp * np.sin(np.pi * x / 1000) * np.cos(np.pi * y / 1000)
             + 0.5 * a_amp * np.cos(2 * np.pi * frames / 3600))
    clean = a_raw * b_true * i0_true[group]
    if noise:
        counts = rng.poisson(np.clip(clean, 1, None))
        intensity, sigma = counts.astype(float), np.sqrt(np.clip(counts, 1, None))
    else:
        intensity, sigma = clean, np.ones(n_obs)
    return intensity, sigma, frames, x, y, group, n_groups, a_raw, b_true


def test_trilinear_reproduces_a_trilinear_function():
    grids = [np.linspace(0, 1, 3), np.linspace(0, 2, 4), np.linspace(0, 3, 5)]
    X, Y, Z = np.meshgrid(*grids, indexing="ij")
    vals = (1 + 2 * X + 3 * Y - Z + X * Y).ravel()   # trilinear, so interpolated exactly
    pts = np.array([[0.3, 1.1, 2.2], [0.0, 0.0, 0.0], [1.0, 2.0, 3.0]])
    got = absorption.trilinear_operator(pts, grids) @ vals
    want = 1 + 2 * pts[:, 0] + 3 * pts[:, 1] - pts[:, 2] + pts[:, 0] * pts[:, 1]
    np.testing.assert_allclose(got, want, rtol=1e-12)


def test_trilinear_is_a_partition_of_unity_and_clamps():
    grids = [np.linspace(0, 1, 3)] * 3
    M = absorption.trilinear_operator(np.array([[0.5, 0.5, 0.5], [-9, 9, 0.5]]), grids)
    np.testing.assert_allclose(np.asarray(M.sum(axis=1)).ravel(), 1.0)
    assert M.nnz <= 2 * 8


def test_laplacian_annihilates_planes():
    shape = (5, 5, 3)
    L = absorption.laplacian_xy_operator(shape)
    i, j, k = np.meshgrid(*[np.arange(n) for n in shape], indexing="ij")
    np.testing.assert_allclose(L @ (2.0 + 3.0 * i + 4.0 * j).ravel().astype(float), 0, atol=1e-10)
    assert not np.allclose(L @ (i.astype(float) ** 2).ravel(), 0)


def test_phi_second_derivative_annihilates_lines():
    shape = (3, 3, 5)
    D = absorption.second_derivative_phi_operator(shape)
    i, j, k = np.meshgrid(*[np.arange(n) for n in shape], indexing="ij")
    np.testing.assert_allclose(D @ (1.0 + 2.0 * k).ravel().astype(float), 0, atol=1e-10)
    assert not np.allclose(D @ (k.astype(float) ** 2).ravel(), 0)


def test_gauge_makes_each_phi_slice_average_to_one():
    shape = (4, 4, 3)
    rng = np.random.default_rng(0)
    coeffs = rng.uniform(0.5, 2.0, int(np.prod(shape)))
    fixed = absorption.normalise_per_phi(coeffs, shape).reshape(shape)
    np.testing.assert_allclose(fixed.mean(axis=(0, 1)), 1.0, rtol=1e-12)


def test_recovers_planted_absorption():
    """The point of the module: find an absorption surface it was never given."""
    I, sig, fr, x, y, g, ng, a_true, b_true = make_absorbed_data()
    res = scaling.refine_scale_and_absorption(
        I, sig, fr, x, y, g, ng, n_control=25, alpha=0.1,
        a_shape=(6, 6, 8), alpha_xy=0.01, alpha_phi=0.01, n_cycles=20,
        detector_shape=((0, 1000), (0, 1000)))

    # only the product a*b is determined; the split between them is a gauge choice
    ratio = (res.absorption * res.scale) / (a_true * b_true)
    assert ratio.std() / ratio.mean() < 0.02, "a*b not recovered"


def test_flat_absorption_stays_flat():
    I, sig, fr, x, y, g, ng, _, _ = make_absorbed_data(a_amp=0.0)
    res = scaling.refine_scale_and_absorption(
        I, sig, fr, x, y, g, ng, n_control=25, alpha=0.1,
        a_shape=(6, 6, 8), alpha_xy=1.0, alpha_phi=1.0, n_cycles=12,
        detector_shape=((0, 1000), (0, 1000)))
    np.testing.assert_allclose(res.absorption, 1.0, atol=0.03)


def test_gauge_holds_after_refinement():
    I, sig, fr, x, y, g, ng, _, _ = make_absorbed_data(n_obs=20000)
    res = scaling.refine_scale_and_absorption(
        I, sig, fr, x, y, g, ng, n_control=13, a_shape=(5, 5, 6), n_cycles=8,
        detector_shape=((0, 1000), (0, 1000)))
    np.testing.assert_allclose(res.a_grid().mean(axis=(0, 1)), 1.0, rtol=1e-8)


def test_absorption_beats_scale_alone_when_absorption_is_present():
    I, sig, fr, x, y, g, ng, _, _ = make_absorbed_data(a_amp=0.15)
    b_only = scaling.refine_scale(I, sig, fr, g, ng, n_control=25, alpha=0.1, n_cycles=15)
    both = scaling.refine_scale_and_absorption(
        I, sig, fr, x, y, g, ng, n_control=25, alpha=0.1,
        a_shape=(6, 6, 8), alpha_xy=0.01, alpha_phi=0.01, n_cycles=20,
        detector_shape=((0, 1000), (0, 1000)))
    assert both.chi2 < b_only.chi2, "modelling absorption did not help on absorbed data"


def test_zero_sigma_is_refused():
    I, sig, fr, x, y, g, ng, _, _ = make_absorbed_data(n_obs=200)
    sig[0] = 0.0
    with pytest.raises(ValueError, match="positive"):
        scaling.refine_scale_and_absorption(I, sig, fr, x, y, g, ng)
