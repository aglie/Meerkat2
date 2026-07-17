"""Tests for the joint refinement and symmetry expansion."""

import numpy as np
import pytest

from mdx import scaling, symmetry


def test_canonical_keys_agree_across_calls_with_the_same_span():
    ops = symmetry.operators("m-3m")
    a = symmetry.asu_canonical_key(np.array([[1, 2, 3]]), ops, span=10)
    b = symmetry.asu_canonical_key(np.array([[3, 2, 1], [-1, 2, -3]]), ops, span=10)
    assert a[0] == b[0] == b[1], "equivalent voxels must get the same key"


def test_canonical_key_depends_on_span_so_it_must_be_shared():
    """The trap the span argument exists to prevent."""
    ops = symmetry.operators("m-3m")
    k10 = symmetry.asu_canonical_key(np.array([[1, 2, 3]]), ops, span=10)
    k20 = symmetry.asu_canonical_key(np.array([[1, 2, 3]]), ops, span=20)
    assert k10[0] != k20[0], "keys from different spans are not comparable, as documented"


def test_canonical_key_rejects_index_beyond_span():
    ops = symmetry.operators("-1")
    with pytest.raises(ValueError, match="beyond the given span"):
        symmetry.asu_canonical_key(np.array([[99, 0, 0]]), ops, span=10)


def make_two_sweeps(seed=0, n_groups=400, n_obs=15000, relative_scale=2.0):
    """Two sweeps of the same crystal, one recorded at half the exposure of the other."""
    rng = np.random.default_rng(seed)
    i0_true = rng.uniform(100, 400, n_groups)
    sets, groups = [], []
    for k, expo in enumerate((1.0, 1.0 / relative_scale)):
        frames = rng.uniform(1, 3600, n_obs)
        g = rng.integers(0, n_groups, n_obs)
        b = 1.0 + 0.15 * np.sin(2 * np.pi * frames / 3600 + k)
        clean = expo * b * i0_true[g]
        counts = rng.poisson(np.clip(clean, 1, None))
        sets.append({"intensity": counts.astype(float),
                     "sigma": np.sqrt(np.clip(counts, 1, None)),
                     "frame": frames, "x": rng.uniform(0, 1000, n_obs),
                     "y": rng.uniform(0, 1000, n_obs), "frame_range": (1, 3600)})
        groups.append(g)
    return sets, np.concatenate(groups), n_groups, i0_true


def test_joint_refine_puts_two_sweeps_on_one_scale():
    """The point: the relative scale falls out of the shared I_0, unmeasured afterwards."""
    sets, group, ng, i0_true = make_two_sweeps(relative_scale=2.0)
    res = scaling.refine_joint(sets, group, ng, n_control=13, n_cycles=20,
                               fit_absorption=False)
    lvl = [float(np.mean(res.scale[m["slice"]][res.keep[m["slice"]]])) for m in res.models]
    ratio = lvl[0] / lvl[1]
    assert abs(ratio - 2.0) / 2.0 < 0.05, f"recovered relative scale {ratio:.3f}, planted 2.0"


def test_joint_merged_intensity_tracks_the_truth():
    sets, group, ng, i0_true = make_two_sweeps()
    res = scaling.refine_joint(sets, group, ng, n_control=13, n_cycles=20,
                               fit_absorption=False)
    ok = np.isfinite(res.merged)
    r = res.merged[ok] / i0_true[ok]
    assert r.std() / r.mean() < 0.05


def test_joint_gauge_is_global_not_per_dataset():
    """Fixing each sweep's mean to one separately would erase the relative scale."""
    sets, group, ng, _ = make_two_sweeps(relative_scale=2.0)
    res = scaling.refine_joint(sets, group, ng, n_control=13, n_cycles=15,
                               fit_absorption=False)
    np.testing.assert_allclose(np.mean(res.scale[res.keep]), 1.0, rtol=1e-6)
    lvl = [float(np.mean(res.scale[m["slice"]][res.keep[m["slice"]]])) for m in res.models]
    assert abs(lvl[0] - lvl[1]) > 0.1, "the two sweeps ended on the same level; scale was lost"


def test_joint_merged_errors_are_finite_and_shrink_with_multiplicity():
    sets, group, ng, _ = make_two_sweeps(n_obs=30000)
    res = scaling.refine_joint(sets, group, ng, n_control=13, n_cycles=10,
                               fit_absorption=False)
    ok = np.isfinite(res.sigma)
    assert ok.sum() > 0 and np.all(res.sigma[ok] > 0)
    mult = np.bincount(group, minlength=ng)
    # more observations of a voxel must mean a smaller error on its merged value
    lo, hi = mult < np.median(mult), mult > np.median(mult)
    assert np.nanmedian(res.sigma[hi]) < np.nanmedian(res.sigma[lo])


def test_joint_refuses_mismatched_group_length():
    sets, group, ng, _ = make_two_sweeps(n_obs=100)
    with pytest.raises(ValueError, match="group has"):
        scaling.refine_joint(sets, group[:-5], ng)


def test_joint_refuses_zero_sigma():
    sets, group, ng, _ = make_two_sweeps(n_obs=100)
    sets[0]["sigma"][0] = 0.0
    with pytest.raises(ValueError, match="positive"):
        scaling.refine_joint(sets, group, ng)


def test_relative_levels_are_found_in_one_solve_not_chased():
    """The failure this function exists to fix.

    Most voxels are seen by a single sweep. Those define their own I_0 and so have zero
    residual at any level: they say nothing about the relative scale but they outnumber the
    shared voxels and hold the fit still. Alternating therefore crawls; profiling I_0 out does
    not.
    """
    rng = np.random.default_rng(3)
    n_shared, n_private, n_obs_each = 300, 3000, 6
    true_ratio = 2.0

    keys, I, sig, ds, grp = [], [], [], [], []
    i0 = rng.uniform(100, 400, n_shared + 2 * n_private)
    def add(gid, dataset, expo, n):
        v = rng.poisson(np.clip(expo * i0[gid], 1, None), n).astype(float)
        I.append(v); sig.append(np.sqrt(np.clip(v, 1, None)))
        ds.append(np.full(n, dataset)); grp.append(np.full(n, gid))
    for g in range(n_shared):                      # measured by both
        add(g, 0, 1.0, n_obs_each); add(g, 1, 1.0/true_ratio, n_obs_each)
    for g in range(n_shared, n_shared + n_private):        # only sweep 0
        add(g, 0, 1.0, n_obs_each)
    for g in range(n_shared + n_private, n_shared + 2*n_private):   # only sweep 1
        add(g, 1, 1.0/true_ratio, n_obs_each)

    I = np.concatenate(I); sig = np.concatenate(sig)
    ds = np.concatenate(ds); grp = np.concatenate(grp)
    ng = grp.max() + 1
    scale = np.ones(len(I))

    lv = scaling.fit_relative_levels(I, sig, scale, ds, grp, ng, 2)
    assert abs((lv[0]/lv[1]) - true_ratio) / true_ratio < 0.05, \
        f"recovered {lv[0]/lv[1]:.3f}, planted {true_ratio}"


def test_relative_levels_ignore_voxels_seen_by_one_sweep():
    """Those voxels carry no information about the relative level and must not vote."""
    rng = np.random.default_rng(4)
    n = 4000
    grp = np.arange(n)               # every voxel seen exactly once, by alternating sweeps
    ds = np.arange(n) % 2
    I = rng.uniform(50, 500, n)
    lv = scaling.fit_relative_levels(I, np.sqrt(I), np.ones(n), ds, grp, n, 2)
    np.testing.assert_allclose(lv, 1.0, atol=1e-3)


def test_joint_recovers_a_large_relative_scale_despite_private_voxels():
    """End to end: the situation that broke the first version of refine_joint."""
    rng = np.random.default_rng(5)
    n_groups = 800
    i0 = rng.uniform(100, 400, n_groups)
    sets, groups = [], []
    for k, expo in enumerate((1.0, 0.5)):
        # each sweep sees its own half plus a shared quarter -> mostly private voxels
        g = np.concatenate([rng.integers(0, 200, 4000),
                            rng.integers(200 + 300*k, 500 + 300*k, 12000)])
        frames = rng.uniform(1, 3600, len(g))
        b = 1.0 + 0.1*np.sin(2*np.pi*frames/3600 + k)
        counts = rng.poisson(np.clip(expo*b*i0[g], 1, None))
        sets.append({"intensity": counts.astype(float),
                     "sigma": np.sqrt(np.clip(counts, 1, None)), "frame": frames,
                     "x": rng.uniform(0, 1000, len(g)), "y": rng.uniform(0, 1000, len(g)),
                     "frame_range": (1, 3600)})
        groups.append(g)
    res = scaling.refine_joint(sets, np.concatenate(groups), n_groups, n_control=13,
                               n_cycles=15, fit_absorption=False)
    lvl = [float(np.mean(res.scale[m["slice"]][res.keep[m["slice"]]])) for m in res.models]
    assert abs(lvl[0]/lvl[1] - 2.0)/2.0 < 0.08, f"recovered {lvl[0]/lvl[1]:.3f}, planted 2.0"


# --- keeping Bragg while rejecting hot pixels -------------------------------------------

import types
import merge as merge_mod


class FakeTable:
    """Minimal stand-in for a VoxelTable, enough for load_and_filter."""
    def __init__(self, hkl, intensity, n_pixels=None, sigma=None, counts=None):
        self._hkl = np.asarray(hkl, dtype=float)
        self.intensity = np.asarray(intensity, dtype=float)
        self.n_pixels = np.full(len(self.intensity), 300) if n_pixels is None else n_pixels
        self.sigma = np.sqrt(self.intensity) if sigma is None else sigma
        self.sum_counts = self.intensity * 100 if counts is None else counts
    def hkl(self):
        return self._hkl
    def __len__(self):
        return len(self.intensity)


def _filter(monkey_table, keep_bragg):
    args = types.SimpleNamespace(max_pixels=5000, bragg_radius=0.25, keep_bragg=keep_bragg)
    orig = merge_mod.table.load
    merge_mod.table.load = lambda p: monkey_table
    try:
        return merge_mod.load_and_filter("ignored", args)
    finally:
        merge_mod.table.load = orig


def test_keep_bragg_keeps_bragg_but_rejects_a_hot_pixel():
    """The distinction that matters: both are strong, only one is at an integer hkl."""
    hkl = [[2.0, 0.0, 0.0],      # a Bragg peak, strong -> keep when --keep-bragg
           [2.5, 0.5, 0.5],      # a hot pixel, equally strong, nowhere near a node -> reject
           [2.5, 0.5, 0.6]]      # ordinary diffuse -> keep
    I = np.array([1e6, 1e6, 10.0])
    # 99.9th percentile of 3 points sits between; make the two bright ones "strong"
    I = np.array([1e6, 1e6] + [10.0] * 3000)
    hkl = np.array(hkl[:2] + [[2.5, 0.5, 0.6]] * 3000)
    t = FakeTable(hkl, I)
    _, keep, fit_ok, _ = _filter(t, keep_bragg=True)
    assert keep[0], "the Bragg peak was thrown away"
    assert not keep[1], "the hot pixel was kept"
    assert keep[2], "ordinary diffuse was thrown away"
    # the fit must never see the Bragg peak, whatever the map does
    assert not fit_ok[0] and not fit_ok[1]


def test_without_keep_bragg_the_bragg_region_is_dropped():
    hkl = np.array([[2.0, 0.0, 0.0]] + [[2.5, 0.5, 0.6]] * 3000)
    I = np.array([1e6] + [10.0] * 3000)
    t = FakeTable(hkl, I)
    _, keep, _, _ = _filter(t, keep_bragg=False)
    assert not keep[0]
    assert keep[1]


def test_keep_bragg_still_drops_rotation_axis_runs_and_zero_sigma():
    hkl = np.array([[2.5, 0.5, 0.6]] * 4)
    I = np.array([10.0, 10.0, 10.0, 10.0])
    t = FakeTable(hkl, I, n_pixels=np.array([300, 999999, 300, 300]),
                  sigma=np.array([3.0, 3.0, 0.0, 3.0]))
    _, keep, _, _ = _filter(t, keep_bragg=True)
    np.testing.assert_array_equal(keep, [True, False, False, True])
