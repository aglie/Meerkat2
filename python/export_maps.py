#!/usr/bin/env python3
"""Turn a fitted voxel table back into dense 3D maps in the old Yell format.

    python export_maps.py table_run_0.h5 --signal signal.h5 --background background.h5

Writes the diffuse signal with the illuminated-volume scale divided out and the fitted
background subtracted, and separately the fitted background on the same grid, both readable by
anything that reads a normal meerkat2 reconstruction.

The model is  I = b(phi) * I_0 + c(s), so the signal is  I_0 = (I - c) / b  and the background
is c. The fit itself only ever sees the well behaved subset of the data (see fit_scale.py), but
the resulting b and c are applied to every run, so the maps cover the same voxels the classic
reconstruction would.
"""

import argparse
import os
import shutil
import subprocess
import tempfile

import h5py
import numpy as np

from mdx import absorption, background, filters, scaling, symmetry, table

WRITER = "meerkat2-write-yell"


def find_writer():
    """Locate the C++ Yell writer: $MEERKAT2_WRITE_YELL, the PATH, or a sibling build dir."""
    env = os.environ.get("MEERKAT2_WRITE_YELL")
    if env and os.path.exists(env):
        return env
    found = shutil.which(WRITER)
    if found:
        return found
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for d in ("cmake-build-release", "cmake-build-static", "cmake-build-branch", "build"):
        candidate = os.path.join(root, d, WRITER)
        if os.path.exists(candidate):
            return candidate
    return None


def write_yell(filename, data, t, writer=None):
    """Write a dense 3D map in the Yell format, using meerkat2's own writer.

    The format is defined once, in OutputData::save_data_as_is. Describing it a second time
    here would drift from that: an earlier version of this function did exactly that and
    differed in nothing but whether the format string was tagged ASCII or UTF-8, which is the
    sort of thing a strict viewer refuses to open. So the array goes out as raw bytes and the
    C++ tool writes the file.

    Falls back to h5py only if the tool cannot be found, in which case it reproduces the C++
    types exactly -- including the ASCII format string. The two are checked against each other
    in tests/test_yell_format.py.
    """
    data = np.ascontiguousarray(data, dtype=np.float32)
    writer = writer or find_writer()

    if writer is None:
        print(f"  warning: {WRITER} not found, falling back to writing the format from python")
        _write_yell_h5py(filename, data, t)
        return

    with tempfile.NamedTemporaryFile(suffix=".raw", delete=False) as raw:
        raw_name = raw.name
        np.array(data.shape, dtype=np.int64).tofile(raw)
        t.lower_limits.astype(np.float64).tofile(raw)
        t.step_sizes.astype(np.float64).tofile(raw)
        t.unit_cell.astype(np.float64).tofile(raw)
        data.tofile(raw)
    try:
        subprocess.run([writer, raw_name, filename], check=True,
                       stdout=subprocess.DEVNULL)
    finally:
        os.unlink(raw_name)


def _write_yell_h5py(filename, data, t):
    """Fallback. Must stay byte-for-byte equivalent to OutputData::save_data_as_is."""
    with h5py.File(filename, "w") as f:
        f.create_dataset("data", data=data.astype(np.float32))
        f.create_dataset("lower_limits", data=t.lower_limits.astype(np.float32))
        f.create_dataset("is_direct", data=np.int32(0))
        f.create_dataset("step_sizes", data=t.step_sizes.astype(np.float32))
        f.create_dataset("unit_cell", data=t.unit_cell.astype(np.float32))
        # C++ writes StrType(C_S1, H5T_VARIABLE), which is ASCII. h5py's default string type
        # is UTF-8, and the difference is visible to anything that checks the character set.
        f.create_dataset("format", data=b"Yell 1.0",
                         dtype=h5py.string_dtype(encoding="ascii"))


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("table", help="voxel table written by meerkat2 OUTPUT_MODE TABLE")
    p.add_argument("--signal", default="signal.h5", help="output map of I_0")
    p.add_argument("--background", default="background.h5", help="output map of c(s)")
    p.add_argument("--laue", default="m-3m", help="Laue group used to fit (default: m-3m)")
    p.add_argument("--n-control", type=int, default=37)
    p.add_argument("--alpha", type=float, default=1.0)
    p.add_argument("--n-cheb", type=int, default=13)
    p.add_argument("--lam-offset", type=float, default=1e-2,
                   help="L2 pull of the background towards zero (default: 1e-2, in the "
                        "plateau where the answer does not depend on it)")
    p.add_argument("--cycles", type=int, default=40)
    p.add_argument("--bragg-radius", type=float, default=0.25)
    p.add_argument("--max-pixels", type=int, default=5000)
    p.add_argument("--exclude-from-maps", action="store_true",
                   help="also drop the rotation-axis runs from the output maps, not just from "
                        "the fit; off by default so the maps match the classic reconstruction")
    p.add_argument("--absorption", action="store_true",
                   help="fit a(x,y,phi) instead of the background, i.e. I = a*b*I_0. The two "
                        "are not yet fitted together; see the README")
    p.add_argument("--scale-only", action="store_true",
                   help="fit nothing but the illuminated volume, i.e. I = b(phi)*I_0. No "
                        "absorption, no background")
    p.add_argument("--a-shape", type=int, nargs=3, default=(10, 10, 12),
                   metavar=("NX", "NY", "NPHI"), help="control grid of a (default: 10 10 12)")
    return p


def main(argv=None):
    args = build_arg_parser().parse_args(argv)

    print(f"reading {args.table}")
    full = table.load(args.table)
    hkl_full = full.hkl()
    s_full = background.reciprocal_magnitude(hkl_full, full.unit_cell)
    print(f"  {len(full):,} runs on a {'x'.join(map(str, full.number_of_pixels))} grid")

    # --- fit on the well behaved subset only -------------------------------------------
    keep = (filters.bragg_mask(hkl_full, args.bragg_radius)
            & filters.sampling_mask(full.n_pixels, max_pixels=args.max_pixels)
            & filters.counting_mask(full.sum_counts, 10)
            & filters.intensity_percentile_mask(full.intensity, 99.9))
    fit = full.select(keep)
    ops = symmetry.operators(args.laue)
    group, n_groups = symmetry.asu_group_index(fit.centered_index(), ops)
    red = filters.redundancy_mask(group, n_groups, 2)
    fit, group = fit.select(red), group[red]
    _, group = np.unique(group, return_inverse=True)
    n_groups = int(group.max()) + 1
    print(f"  fitting on {len(fit):,} runs, {n_groups:,} voxels under {args.laue}")

    if args.scale_only:
        res = scaling.refine_scale(
            fit.intensity, fit.sigma, fit.mean_frame, group, n_groups,
            n_control=args.n_control, alpha=args.alpha, n_cycles=min(args.cycles, 15),
            frame_range=(full.first_frame, full.last_frame), verbose=True)
        print(f"  b {res.x.min():.4f}..{res.x.max():.4f}, chi2 {res.chi2:.4f}")
        b = scaling.interpolation_operator(full.mean_frame, res.control) @ res.x
        c = np.zeros(len(full))
    elif args.absorption:
        res = scaling.refine_scale_and_absorption(
            fit.intensity, fit.sigma, fit.mean_frame, fit.mean_x, fit.mean_y,
            group, n_groups, n_control=args.n_control, alpha=args.alpha,
            a_shape=tuple(args.a_shape), n_cycles=args.cycles,
            detector_shape=((full.mean_x.min(), full.mean_x.max()),
                            (full.mean_y.min(), full.mean_y.max())),
            frame_range=(full.first_frame, full.last_frame), verbose=True)
        print(f"  b {res.x.min():.4f}..{res.x.max():.4f}, "
              f"a {res.absorption.min():.4f}..{res.absorption.max():.4f}, "
              f"chi2 {res.chi2:.4f}")
        b = (scaling.interpolation_operator(full.mean_frame, res.control) @ res.x)
        b = b * (absorption.trilinear_operator(
            np.stack([full.mean_x, full.mean_y, full.mean_frame], axis=1), res.a_grids)
            @ res.a_coeffs)
        c = np.zeros(len(full))
    else:
        res = scaling.refine_scale_and_background(
            fit.intensity, fit.sigma, fit.mean_frame,
            background.reciprocal_magnitude(fit.hkl(), fit.unit_cell),
            group, n_groups, n_control=args.n_control, alpha=args.alpha, n_cheb=args.n_cheb,
            lam_offset=args.lam_offset, fit_g=False, gauge_min_zero=False,
            n_cycles=args.cycles, frame_range=(full.first_frame, full.last_frame), verbose=True)
        print(f"  b {res.x.min():.4f}..{res.x.max():.4f}, "
              f"mean c {res.offset.mean():.4g}, chi2 {res.chi2:.4f}")

        # --- apply the fitted model to every run ---------------------------------------
        b = scaling.interpolation_operator(full.mean_frame, res.control) @ res.x
        c = background.chebyshev_design(s_full, args.n_cheb, res.s_range) @ res.coeffs

    # A run that recorded no counts has sigma = 0 and so would claim infinite weight, taking
    # over its voxel entirely. It carries no information either way, so drop it.
    out_mask = full.sigma > 0
    if (~out_mask).sum():
        print(f"  dropping {(~out_mask).sum():,} runs with no counts and hence no weight")
    if args.exclude_from_maps:
        out_mask &= filters.sampling_mask(full.n_pixels, max_pixels=args.max_pixels)
        print(f"  excluding the rotation-axis runs from the maps too")

    signal = np.where(out_mask, (full.intensity - c) / b, 0.0)
    weight = np.where(out_mask, (b / np.where(out_mask, full.sigma, 1.0)) ** 2, 0.0)

    # Merge the runs of each voxel. This groups by the voxel itself, not by symmetry: the map
    # keeps the same asymmetric content the classic reconstruction has, and merging equivalents
    # would be a separate decision.
    n = full.number_of_pixels
    flat = ((full.voxel_h.astype(np.int64) * n[1] + full.voxel_k) * n[2] + full.voxel_l)
    size = int(n[0]) * int(n[1]) * int(n[2])
    num = np.bincount(flat[out_mask], weights=(weight * signal)[out_mask], minlength=size)
    den = np.bincount(flat[out_mask], weights=weight[out_mask], minlength=size)

    measured = den > 0
    print(f"  {measured.sum():,} of {size:,} voxels measured "
          f"({100*measured.sum()/size:.1f}% of the grid)")

    signal_map = np.full(size, np.nan)
    signal_map[measured] = num[measured] / den[measured]

    shape = tuple(int(v) for v in n)
    write_yell(args.signal, signal_map.reshape(shape), full)
    print(f"wrote {args.signal}")
    finite = np.isfinite(signal_map)
    print(f"\n  signal     : min {np.nanmin(signal_map):.4g}  median "
          f"{np.median(signal_map[finite]):.4g}  max {np.nanmax(signal_map):.4g}")

    if args.absorption or args.scale_only:
        # Neither mode fits a background, and a lives on the detector rather than in
        # reciprocal space, so there is nothing to draw on an hkl grid.
        print("  (no background was fitted, so no background map is written)")
        return

    # The background is an analytic function of |s|, so it is defined everywhere; mask it to
    # the measured voxels anyway, so the two maps cover the same region and can be compared or
    # added without claiming a background where nothing was measured.
    idx = np.arange(size)
    hi, rem = np.divmod(idx, int(n[1]) * int(n[2]))
    ki, li = np.divmod(rem, int(n[2]))
    hkl_grid = np.stack([hi, ki, li], axis=1) * full.step_sizes[None, :] \
        + full.lower_limits[None, :]
    bkg_map = np.full(size, np.nan)
    bkg_map[measured] = background.chebyshev_design(
        background.reciprocal_magnitude(hkl_grid[measured], full.unit_cell),
        args.n_cheb, res.s_range) @ res.coeffs

    write_yell(args.background, bkg_map.reshape(shape), full)
    print(f"wrote {args.background}")
    print(f"  background : min {np.nanmin(bkg_map):.4g}  median "
          f"{np.median(bkg_map[np.isfinite(bkg_map)]):.4g}  max {np.nanmax(bkg_map):.4g}")


if __name__ == "__main__":
    main()
