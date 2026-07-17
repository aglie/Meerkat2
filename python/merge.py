#!/usr/bin/env python3
"""Merge voxel tables into one symmetry-expanded map, on a single scale.

    python merge.py long/table_run_0.h5 high/table_run_0.h5 --laue m-3m --out merged.h5

Every sweep is refined against **one shared merged intensity**, so they land on a common scale
by construction rather than by a ratio measured afterwards. Each sweep keeps its own absorption
and illuminated volume; only ``I_0`` is shared. See :func:`mdx.scaling.refine_joint`.

The merged intensity is then **symmetry expanded** back onto the full grid: every voxel takes
the value merged over its whole orbit under the Laue group. This is what fills the map in. A
single sweep measures a few percent of the grid, but each measured voxel speaks for all of its
symmetry mates, so the expanded map covers far more than the sum of what was measured.

Writes the map, and optionally its errors, in the Yell format through meerkat2's own writer.
"""

import argparse

import numpy as np

from mdx import background, filters, scaling, symmetry, table
from export_maps import write_yell


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tables", nargs="+", help="voxel tables, one per sweep")
    p.add_argument("--laue", default="m-3m")
    p.add_argument("--out", default="merged.h5", help="the symmetry-expanded map")
    p.add_argument("--sigma-out", default=None, help="optional map of the merged errors")
    p.add_argument("--multiplicity-out", default=None,
                   help="optional map of how many observations each voxel was merged from")
    p.add_argument("--no-absorption", action="store_true",
                   help="fit only b(phi), leaving absorption out")
    p.add_argument("--a-shape", type=int, nargs=3, default=(10, 10, 12),
                   metavar=("NX", "NY", "NPHI"))
    p.add_argument("--n-control", type=int, default=37)
    p.add_argument("--alpha", type=float, default=1.0)
    p.add_argument("--cycles", type=int, default=20)
    p.add_argument("--bragg-radius", type=float, default=0.25)
    p.add_argument("--max-pixels", type=int, default=5000)
    p.add_argument("--reject-threshold", type=float, default=3.0,
                   help="Blessing-style rejection: drop observations further than this many "
                        "MAD from their voxel's median before merging (default: 3; 0 disables)")
    p.add_argument("--reject-min-multiplicity", type=int, default=4,
                   help="do not attempt rejection on voxels with fewer observations than this "
                        "(default: 4); a MAD from two numbers means nothing")
    p.add_argument("--keep-bragg", action="store_true",
                   help="keep the Bragg region in the output map; it is always excluded from "
                        "the fit, this only affects what is merged and written")
    return p


def load_and_filter(path, args):
    """Split the table into what may be fitted and what may be merged.

    These are not the same question. The fit wants only well-behaved diffuse scattering, so it
    excludes the Bragg region entirely. The output map, on the other hand, is nicer with the
    Bragg peaks in it.

    What must never reach either is a hot pixel. The percentile cut removes those, but it
    removes the Bragg peaks with them -- they are the brightest thing on the detector. So when
    Bragg is being kept, follow mdx2 and separate the two by *where* they are: a strong voxel at
    an integer hkl is a Bragg peak, a strong voxel anywhere else is a hot pixel, a salt crystal
    or a zinger. mdx2 puts it as flagging "any strong pixels that are not covered by the
    ellipsoidal masks".

    This is a backstop, not the cure. A hot pixel is summed into a run's counts at
    reconstruction and cannot be taken out again here; see make_mask.py.
    """
    t = table.load(path)
    n_runs = len(t)
    base = filters.sampling_mask(t.n_pixels, max_pixels=args.max_pixels) & (t.sigma > 0)

    away_from_bragg = filters.bragg_mask(t.hkl(), args.bragg_radius)
    not_strong = filters.intensity_percentile_mask(t.intensity, 99.9)

    fit_ok = base & away_from_bragg & not_strong & filters.counting_mask(t.sum_counts, 10)
    if args.keep_bragg:
        keep = base & ~(~not_strong & away_from_bragg)
    else:
        keep = fit_ok
    return t, keep, fit_ok, n_runs


def main(argv=None):
    args = build_arg_parser().parse_args(argv)

    tables, keeps, fit_oks = [], [], []
    for path in args.tables:
        print(f"reading {path}")
        t, keep, fit_ok, n_runs = load_and_filter(path, args)
        print(f"  {n_runs:,} runs, {keep.sum():,} kept, {fit_ok.sum():,} usable for the fit")
        tables.append(t)
        keeps.append(keep)
        fit_oks.append(fit_ok)

    ref = tables[0]
    for t in tables[1:]:
        if not (np.allclose(t.lower_limits, ref.lower_limits)
                and np.allclose(t.step_sizes, ref.step_sizes)
                and np.array_equal(t.number_of_pixels, ref.number_of_pixels)):
            raise SystemExit("the tables are on different grids; reconstruct them alike")

    # One span for every set of voxels whose keys must line up: the observations and the grid
    # they will be expanded onto.
    n = ref.number_of_pixels
    span = int(np.max(np.round(-ref.lower_limits / ref.step_sizes))) + 1
    ops = symmetry.operators(args.laue)
    print(f"\n{args.laue}: {len(ops)} operators")

    # --- fit: one shared I_0, per-sweep a and b ----------------------------------------
    fit_keys = [symmetry.asu_canonical_key(t.select(k).centered_index(), ops, span)
                for t, k in zip(tables, fit_oks)]
    all_keys = np.concatenate(fit_keys)
    uniq, group = np.unique(all_keys, return_inverse=True)
    n_groups = len(uniq)
    print(f"  {len(all_keys):,} observations over {n_groups:,} distinct voxels, "
          f"mean multiplicity {len(all_keys)/n_groups:.1f}")

    datasets = []
    for t, k in zip(tables, fit_oks):
        f = t.select(k)
        datasets.append({"intensity": f.intensity, "sigma": f.sigma, "frame": f.mean_frame,
                         "x": f.mean_x, "y": f.mean_y,
                         "frame_range": (t.first_frame, t.last_frame)})

    print(f"\nrefining {len(datasets)} sweeps against one shared merged intensity")
    res = scaling.refine_joint(
        datasets, group, n_groups, n_control=args.n_control, alpha=args.alpha,
        n_cycles=args.cycles, a_shape=tuple(args.a_shape),
        fit_absorption=not args.no_absorption, verbose=True)
    print(f"  chi2 {res.chi2:.4f}")

    # Whether the sweeps ended on a common scale is a question about I_0, not about the mean of
    # a*b. Those means are over each sweep's own observations, which sit in different parts of
    # the detector, and a varies across the detector -- so they differ even when the model is
    # exactly right, and reading a relative scale off them is meaningless.
    if len(datasets) > 1:
        print("\n  agreement between sweeps (the check that matters):")
        i0_obs = np.concatenate([t.select(k).intensity for t, k in zip(tables, fit_oks)]) \
            / res.scale
        per_sweep = []
        for i, m in enumerate(res.models):
            sl = m["slice"]
            gi = group[sl][res.keep[sl]]
            v = i0_obs[sl][res.keep[sl]]
            num = np.bincount(gi, weights=v, minlength=n_groups)
            cnt = np.bincount(gi, minlength=n_groups)
            per_sweep.append(np.where(cnt > 0, num / np.maximum(cnt, 1), np.nan))
        base = per_sweep[0]
        for i, v in enumerate(per_sweep[1:], start=1):
            ok = np.isfinite(base) & np.isfinite(v) & (base > 0) & (v > 0)
            if not ok.any():
                print(f"    sweep {i} shares no voxel with sweep 0; nothing ties their scales")
                continue
            r = v[ok] / base[ok]
            spread = (np.percentile(r, 84) - np.percentile(r, 16)) / 2
            print(f"    I_0 from sweep {i} / sweep 0, on the {ok.sum():,} voxels both measure: "
                  f"median {np.median(r):.4f} (want 1.0), spread {100*spread:.1f}%")

    # --- merge everything kept, on the scale just established ---------------------------
    merge_keys = [symmetry.asu_canonical_key(t.select(k).centered_index(), ops, span)
                  for t, k in zip(tables, keeps)]
    merge_all = np.concatenate(merge_keys)
    uniq_m, group_m = np.unique(merge_all, return_inverse=True)

    I = np.concatenate([t.select(k).intensity for t, k in zip(tables, keeps)])
    sig = np.concatenate([t.select(k).sigma for t, k in zip(tables, keeps)])
    scale = np.empty(len(I))
    off = 0
    for t, k, fk, m in zip(tables, keeps, fit_oks, res.models):
        sub = t.select(k)
        b = scaling.interpolation_operator(sub.mean_frame, m["control"]) @ m["x"]
        if not args.no_absorption:
            from mdx.absorption import trilinear_operator
            b = b * (trilinear_operator(
                np.stack([sub.mean_x, sub.mean_y, sub.mean_frame], axis=1), m["a_grids"])
                @ m["a_coeffs"])
        scale[off:off + len(sub)] = b
        off += len(sub)

    # Blessing-style rejection against each voxel's own median, before averaging. This is the
    # last line of defence against anything the masks and the strong-but-not-Bragg rule missed.
    # It is deliberately a median/MAD test rather than sigma clipping: a hot pixel's Poisson
    # sigma grows with its own contamination, so it hides behind its error bar, and it drags
    # the mean it would be compared to. The median does neither.
    if args.reject_threshold > 0:
        good = scaling.robust_outlier_mask(I, sig, scale, group_m, len(uniq_m),
                                           threshold=args.reject_threshold,
                                           min_multiplicity=args.reject_min_multiplicity)
        n_rej = int((~good).sum())
        print(f"\n  median/MAD rejection at {args.reject_threshold} MAD: dropped {n_rej:,} of "
              f"{len(I):,} observations ({100*n_rej/len(I):.2f}%)")
        I, sig, scale, group_m = I[good], sig[good], scale[good], group_m[good]

    merged, weight = scaling.merge(I, sig, scale, group_m, len(uniq_m))
    with np.errstate(divide="ignore"):
        merged_sig = np.where(weight > 0, 1.0 / np.sqrt(np.where(weight > 0, weight, 1)), np.nan)
    mult = np.bincount(group_m, minlength=len(uniq_m))
    print(f"\nmerged {len(I):,} observations into {len(uniq_m):,} unique voxels, "
          f"mean multiplicity {len(I)/len(uniq_m):.1f}")

    # --- symmetry expansion -------------------------------------------------------------
    size = int(n[0]) * int(n[1]) * int(n[2])
    origin = np.round(-ref.lower_limits / ref.step_sizes).astype(np.int64)
    print(f"expanding onto the full {'x'.join(map(str, n))} grid "
          f"({size:,} voxels), this takes a minute")

    out = np.full(size, np.nan)
    out_sig = np.full(size, np.nan)
    out_mult = np.zeros(size, dtype=np.float32)
    order = np.argsort(uniq_m)
    keys_sorted = uniq_m[order]

    chunk = 4_000_000
    for start in range(0, size, chunk):
        idx = np.arange(start, min(start + chunk, size))
        hi, rem = np.divmod(idx, int(n[1]) * int(n[2]))
        ki, li = np.divmod(rem, int(n[2]))
        centered = np.stack([hi, ki, li], axis=1) - origin[None, :]
        if np.abs(centered).max() > span:
            raise RuntimeError("grid reaches beyond the span used for the keys")
        key = symmetry.asu_canonical_key(centered, ops, span)
        pos = np.searchsorted(keys_sorted, key)
        pos = np.clip(pos, 0, len(keys_sorted) - 1)
        hit = keys_sorted[pos] == key
        src = order[pos[hit]]
        out[idx[hit]] = merged[src]
        out_sig[idx[hit]] = merged_sig[src]
        out_mult[idx[hit]] = mult[src]

    filled = np.isfinite(out)
    measured_frac = sum(k.sum() for k in keeps)
    print(f"  {filled.sum():,} of {size:,} voxels filled ({100*filled.mean():.1f}% of the grid)")

    shape = tuple(int(v) for v in n)
    write_yell(args.out, out.reshape(shape), ref)
    print(f"wrote {args.out}")
    if args.sigma_out:
        write_yell(args.sigma_out, out_sig.reshape(shape), ref)
        print(f"wrote {args.sigma_out}")
    if args.multiplicity_out:
        write_yell(args.multiplicity_out, out_mult.reshape(shape), ref)
        print(f"wrote {args.multiplicity_out}")

    print(f"\n  merged : min {np.nanmin(out):.4g}  median {np.nanmedian(out):.4g}  "
          f"max {np.nanmax(out):.4g}")
    print(f"  I/sigma: median {np.nanmedian(out[filled]/out_sig[filled]):.1f}")


if __name__ == "__main__":
    main()
