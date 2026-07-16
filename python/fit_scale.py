#!/usr/bin/env python3
"""Fit the illuminated-volume scale b(frame) to a meerkat2 voxel table.

    python fit_scale.py table_run_0.h5 --laue m-3m --out scale_run_0.h5

The scale is refined against the redundancy in the data: every voxel that was measured more
than once, whether by a second pass of the Ewald sphere or through symmetry, constrains how the
diffracting volume changed during the scan.
"""

import argparse
import sys

import h5py
import numpy as np

from mdx import filters, scaling, symmetry, table


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("table", help="voxel table written by meerkat2 OUTPUT_MODE TABLE")
    p.add_argument("--laue", default="m-3m", help="Laue group for the merge (default: m-3m)")
    p.add_argument("--out", default=None, help="write the fitted scale to this HDF5 file")

    g = p.add_argument_group("staying away from things that are not diffuse scattering")
    g.add_argument("--bragg-radius", type=float, default=0.25,
                   help="exclude voxels within this many reciprocal lattice units of an "
                        "integer hkl (default: 0.25)")
    g.add_argument("--max-pixels", type=int, default=5000,
                   help="exclude runs built from more pixels than this, which are the "
                        "rotation-axis voxels (default: 5000; 0 disables)")
    g.add_argument("--min-counts", type=float, default=10.0,
                   help="exclude runs with fewer accumulated counts (default: 10)")
    g.add_argument("--top-percentile", type=float, default=99.9,
                   help="exclude the brightest tail of the data (default: 99.9; 0 disables)")
    g.add_argument("--outlier-sigma", type=float, default=5.0,
                   help="reject observations disagreeing with their merged value by more "
                        "than this many sigma (default: 5)")

    g = p.add_argument_group("the model")
    g.add_argument("--n-control", type=int, default=37,
                   help="number of control points of b(frame) (default: 37)")
    g.add_argument("--alpha", type=float, default=1.0,
                   help="smoothness of b: <<1 chases chi^2, >>1 chases smoothness (default: 1)")
    g.add_argument("--cycles", type=int, default=12, help="merge/fit cycles (default: 12)")
    return p


def main(argv=None):
    args = build_arg_parser().parse_args(argv)

    print(f"reading {args.table}")
    t = table.load(args.table)
    print(f"  {len(t):,} runs on a {'x'.join(map(str, t.number_of_pixels))} grid, "
          f"frames {t.first_frame}..{t.last_frame}")

    hkl = t.hkl()
    keep = filters.bragg_mask(hkl, args.bragg_radius)
    print(f"  {keep.sum():>12,} left after excluding r < {args.bragg_radius} rlu around Bragg")

    if args.max_pixels > 0:
        keep &= filters.sampling_mask(t.n_pixels, max_pixels=args.max_pixels)
        print(f"  {keep.sum():>12,} left after excluding runs of > {args.max_pixels:,} pixels")

    keep &= filters.counting_mask(t.sum_counts, args.min_counts)
    print(f"  {keep.sum():>12,} left after requiring >= {args.min_counts:g} counts")

    if args.top_percentile > 0:
        keep &= filters.intensity_percentile_mask(t.intensity, args.top_percentile)
        print(f"  {keep.sum():>12,} left after cutting above the {args.top_percentile} "
              f"percentile of intensity")

    t = t.select(keep)
    if len(t) == 0:
        sys.exit("every observation was filtered out; loosen the cuts")

    print(f"grouping by Laue symmetry {args.laue}")
    ops = symmetry.operators(args.laue)
    group, n_groups = symmetry.asu_group_index(t.centered_index(), ops)
    print(f"  {len(ops)} operators, {n_groups:,} distinct voxels, "
          f"mean multiplicity {len(t)/n_groups:.1f}")

    red = filters.redundancy_mask(group, n_groups, min_multiplicity=2)
    t, group = t.select(red), group[red]
    _, group = np.unique(group, return_inverse=True)
    n_groups = int(group.max()) + 1
    print(f"  {len(t):,} observations of {n_groups:,} voxels measured more than once "
          f"(mean multiplicity {len(t)/n_groups:.1f})")

    print(f"refining b(frame) with {args.n_control} control points, alpha={args.alpha}")
    res = scaling.refine_scale(
        t.intensity, t.sigma, t.mean_frame, group, n_groups,
        n_control=args.n_control, alpha=args.alpha, n_cycles=args.cycles,
        outlier_sigma=args.outlier_sigma if args.outlier_sigma > 0 else None,
        frame_range=(t.first_frame, t.last_frame), verbose=True,
    )

    b = res.x
    print(f"\nfitted scale: min {b.min():.4f}  max {b.max():.4f}  "
          f"peak-to-peak {100*(b.max()-b.min())/b.mean():.1f}% of the mean")
    print(f"final reduced chi^2 {res.chi2:.4f}, "
          f"{(~res.keep).sum():,} of {len(res.keep):,} observations rejected as outliers")

    if args.out:
        with h5py.File(args.out, "w") as f:
            f["control_frame"] = res.control
            f["scale"] = res.x
            f["chi2"] = res.chi2
            f["laue_group"] = args.laue
            f.attrs["description"] = "illuminated volume scale b(frame), mdx2 model"
        print(f"wrote {args.out}")
    return res


if __name__ == "__main__":
    main()
