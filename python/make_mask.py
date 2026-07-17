#!/usr/bin/env python3
"""Build a meerkat2 detector mask from a list of hot pixels.

    python make_mask.py hot.json --nx 1043 --ny 981 --out masks/hot_mask.h5

then point the .mrk at it with `MASK masks/hot_mask.h5`.

WHY THIS HAS TO HAPPEN AT RECONSTRUCTION
----------------------------------------
A hot pixel cannot be filtered out downstream. A voxel run is a *sum* over the pixels that hit
it -- a median of ~275 of them -- and its raw counts are already added into `sum_counts` by the
time the table is written. Nothing in the table distinguishes a run that swallowed a hot pixel
from one that did not: all it carries is the run's centroid, which is nowhere near the offending
pixel. The mask is the only place to do this, and it costs nothing: ten pixels out of a million,
against a symmetry multiplicity of ~17, loses no information at all.

Left in, a hot pixel is not harmless. Poisson weighting saves you from the worst of it -- the
weight goes as 1/sum_counts, so an absurdly bright run is downweighted almost to nothing -- but
not entirely: its contribution to the merge numerator is independent of how bright it is, so it
still drags its voxel by roughly 1/multiplicity. And under symmetry expansion that one voxel is
painted across its whole orbit, which is how a single dead pixel becomes 48 spots.

COORDINATES
-----------
The `hot.json` written by `peakhunt` uses (x = column, y = row) of the cbf array, which is the
*transpose* of meerkat's convention: meerkat's x runs along the cbf's rows. This tool takes the
json convention and writes the meerkat one, so the pixel meant is the pixel masked. Verify with
`--check-frame` if in any doubt; getting this backwards masks an innocent pixel and leaves the
hot one in, with nothing to warn you.
"""

import argparse
import json
import os

import h5py
import numpy as np


def build_arg_parser():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("hot_json", nargs="+", help="hot pixel list(s) from peakhunt; unioned")
    p.add_argument("--nx", type=int, required=True,
                   help="meerkat's nx = NX from XPARM = number of cbf rows")
    p.add_argument("--ny", type=int, required=True,
                   help="meerkat's ny = NY from XPARM = number of cbf columns")
    p.add_argument("--out", required=True, help="output HDF5 mask")
    p.add_argument("--grow", type=int, default=0,
                   help="also mask this many pixels around each hot one (default: 0)")
    p.add_argument("--min-fraction", type=float, default=0.0,
                   help="only mask pixels hot in at least this fraction of frames (default: 0, "
                        "i.e. mask every pixel listed)")
    p.add_argument("--check-frame", default=None,
                   help="a cbf frame to verify the coordinate convention against")
    return p


def load_hot(paths, min_fraction):
    """Union of the hot pixel lists, as (x, y) in the json's own convention."""
    hot = {}
    for path in paths:
        with open(path) as f:
            for d in json.load(f)["hot_pixels"]:
                if d.get("fraction", 1.0) >= min_fraction:
                    hot[(d["x"], d["y"])] = max(hot.get((d["x"], d["y"]), 0.0),
                                                d.get("fraction", 1.0))
    return hot


def main(argv=None):
    args = build_arg_parser().parse_args(argv)

    hot = load_hot(args.hot_json, args.min_fraction)
    print(f"{len(hot)} hot pixels from {len(args.hot_json)} list(s)")

    if args.check_frame:
        import cbf
        data = cbf.read(args.check_frame).data
        print(f"  check frame {os.path.basename(args.check_frame)} has shape {data.shape} "
              f"(rows, cols); expecting ({args.nx}, {args.ny})")
        if data.shape != (args.nx, args.ny):
            raise SystemExit(f"  frame shape {data.shape} does not match --nx --ny; "
                             "the convention is wrong somewhere")
        for (x, y), frac in sorted(hot.items(), key=lambda kv: -kv[1])[:4]:
            print(f"    json (x={x}, y={y}) -> cbf[{y},{x}] = {data[y, x]:>10}    "
                  f"transposed cbf[{x},{y}] = {data[x, y]:>10}   <- the first should be the hot one")

    # meerkat indexes mask[x * ny + y] with x along the cbf rows, so the mask is (nx, ny) and
    # the json's (x=col, y=row) maps to mask[y_json, x_json].
    mask = np.ones((args.nx, args.ny), dtype=np.int32)
    for (x, y) in hot:
        lo_x, hi_x = max(0, y - args.grow), min(args.nx, y + args.grow + 1)
        lo_y, hi_y = max(0, x - args.grow), min(args.ny, x + args.grow + 1)
        mask[lo_x:hi_x, lo_y:hi_y] = 0

    n_masked = int((mask == 0).sum())
    print(f"masking {n_masked} of {mask.size} pixels ({100*n_masked/mask.size:.4f}%)")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with h5py.File(args.out, "w") as f:
        f.create_dataset("data", data=mask)
    print(f"wrote {args.out}  (shape {mask.shape}, int32, 1 = reconstruct, 0 = ignore)")


if __name__ == "__main__":
    main()
