#!/usr/bin/env python3
"""Fit b(phi) and a(x,y,phi) to a meerkat2 voxel table, and report whether they are real.

    python fit_absorption.py table_run_0.h5 --laue m-3m

The background is deliberately left out, so that what absorption does can be seen on its own.

Three things are reported beyond the fit itself, because a scaling model that lowers chi^2 has
not thereby been shown to be right:

* **Cross-validation.** Voxels are split in half and the model fitted on one half only. The
  chi^2 quoted is for the half it never saw. Since a and b are shared across all voxels, this
  tests whether they generalise rather than memorise.

* **The static / phi-varying split.** Absorption *must* change as the crystal turns. Whatever
  part of a does not is something else -- mdx2's detector flat field d(x,y), which a fine a
  grid soaks up because d is just a without phi dependence.

* **Closure at 360 degrees.** phi=0 and phi=360 are the same crystal orientation, but the model
  is not told that: they are separate control points, fitted independently. If the phi
  dependence of a is real absorption it must return to itself after a full turn. Noise will
  not.
"""

import argparse

import numpy as np

from mdx import absorption, filters, scaling, symmetry, table


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("table")
    p.add_argument("--laue", default="m-3m")
    p.add_argument("--a-shapes", default="6,6,8 10,10,12 16,16,18",
                   help="space separated NX,NY,NPHI grids to try")
    p.add_argument("--n-control", type=int, default=37)
    p.add_argument("--alpha", type=float, default=1.0)
    p.add_argument("--alpha-xy", type=float, default=1.0)
    p.add_argument("--alpha-phi", type=float, default=1.0)
    p.add_argument("--cycles", type=int, default=20)
    p.add_argument("--bragg-radius", type=float, default=0.25)
    p.add_argument("--max-pixels", type=int, default=5000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--save", default=None, help="npz to write the fitted a and b to")
    return p


def prepare(args):
    t = table.load(args.table)
    n_runs = len(t)
    keep = (filters.bragg_mask(t.hkl(), args.bragg_radius)
            & filters.sampling_mask(t.n_pixels, max_pixels=args.max_pixels)
            & filters.counting_mask(t.sum_counts, 10)
            & filters.intensity_percentile_mask(t.intensity, 99.9))
    t = t.select(keep)
    ops = symmetry.operators(args.laue)
    group, n_groups = symmetry.asu_group_index(t.centered_index(), ops)
    red = filters.redundancy_mask(group, n_groups, 2)
    t, group = t.select(red), group[red]
    _, group = np.unique(group, return_inverse=True)
    return t, group, int(group.max()) + 1, n_runs


def report_reality_checks(res, verbose=True):
    """The static/phi-varying split and the closure at 360 degrees."""
    a = res.a_grid()
    static = a.mean(axis=2)
    varying = a - static[:, :, None]
    out = {
        "static_rms": float(static.std()),
        "varying_rms": float(varying.std()),
        "closure": float(np.corrcoef(varying[:, :, 0].ravel(),
                                     varying[:, :, -1].ravel())[0, 1]),
        "dead_corners": None,
    }
    if verbose:
        print(f"    static (phi-averaged, = detector flat field) rms {100*out['static_rms']:5.2f}%")
        print(f"    phi-varying (= real absorption)              rms {100*out['varying_rms']:5.2f}%")
        print(f"    closure corr(phi=0, phi=360) of the varying part: {out['closure']:+.3f}"
              "   <- must be near +1 if the phi dependence is real")
    return out


def main(argv=None):
    args = build_arg_parser().parse_args(argv)

    print(f"reading {args.table}")
    t, group, n_groups, n_runs = prepare(args)
    print(f"  {n_runs:,} runs -> {len(t):,} after cuts, {n_groups:,} voxels under {args.laue}, "
          f"mean multiplicity {len(t)/n_groups:.1f}")

    I, sig, fr, X, Y = t.intensity, t.sigma, t.mean_frame, t.mean_x, t.mean_y
    det = ((X.min(), X.max()), (Y.min(), Y.max()))
    frame_range = (t.first_frame, t.last_frame)

    rng = np.random.default_rng(args.seed)
    train_group = rng.random(n_groups) < 0.5
    tr, te = train_group[group], ~train_group[group]
    gi = np.unique(group[tr], return_inverse=True)[1]
    ngt = int(gi.max()) + 1
    print(f"  training on {train_group.sum():,} voxels, holding out {(~train_group).sum():,}")

    def heldout_chi2(scale):
        _, gg = np.unique(group[te], return_inverse=True)
        m, _ = scaling.merge(I[te], sig[te], scale[te], gg, int(gg.max()) + 1)
        z = (I[te] - scale[te] * m[gg]) / sig[te]
        ok = np.isfinite(z) & (np.abs(z) <= 5)
        return float(np.mean(z[ok] ** 2))

    print("\n  b(phi) alone")
    r0 = scaling.refine_scale(I[tr], sig[tr], fr[tr], gi, ngt, n_control=args.n_control,
                              alpha=args.alpha, n_cycles=12, frame_range=frame_range)
    b0 = scaling.interpolation_operator(fr, r0.control) @ r0.x
    print(f"    held-out chi2 {heldout_chi2(b0):8.4f}   b p-p "
          f"{100*(r0.x.max()-r0.x.min())/r0.x.mean():.1f}%")

    best = None
    for spec in args.a_shapes.split():
        shape = tuple(int(v) for v in spec.split(","))
        grids = (np.linspace(det[0][0], det[0][1], shape[0]),
                 np.linspace(det[1][0], det[1][1], shape[1]),
                 np.linspace(frame_range[0], frame_range[1], shape[2]))
        support = np.asarray(absorption.trilinear_operator(
            np.stack([X, Y, fr], axis=1), grids).sum(axis=0)).ravel()
        dead = int((support < 1).sum())

        print(f"\n  b(phi) + a(x,y,phi) on {shape}: {int(np.prod(shape)):,} parameters, "
              f"{len(t)/np.prod(shape):.0f} obs/param, {dead} unconstrained")
        r = scaling.refine_scale_and_absorption(
            I[tr], sig[tr], fr[tr], X[tr], Y[tr], gi, ngt, n_control=args.n_control,
            alpha=args.alpha, a_shape=shape, alpha_xy=args.alpha_xy,
            alpha_phi=args.alpha_phi, n_cycles=args.cycles, detector_shape=det,
            frame_range=frame_range)
        a_all = absorption.trilinear_operator(np.stack([X, Y, fr], axis=1), r.a_grids) \
            @ r.a_coeffs
        b_all = scaling.interpolation_operator(fr, r.control) @ r.x
        chi2 = heldout_chi2(a_all * b_all)
        print(f"    held-out chi2 {chi2:8.4f}")
        checks = report_reality_checks(r)
        checks["dead_corners"] = dead
        best = (r, chi2, checks, shape)

    if args.save and best is not None:
        r, chi2, checks, shape = best
        np.savez(args.save, a_grid=r.a_grid(), gx=r.a_grids[0], gy=r.a_grids[1],
                 gp=r.a_grids[2], b_ctrl=r.control, b_val=r.x, chi2=chi2)
        print(f"\nwrote {args.save}")


if __name__ == "__main__":
    main()
