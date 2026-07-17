# How to scale and merge a diffuse scattering dataset

A practical guide to taking frames from the beamline to a corrected, merged, symmetry-expanded
map, using the voxel-table reconstruction and the `mdx` package in this directory.

If you want to know *why* any of this is the way it is, `README.md` next door has the reasoning
and the evidence. This file is the recipe.

---

## The short version

```bash
# 1. reconstruct each sweep into a table of voxel runs instead of a rebinned array
meerkat2 table_run_0.mrk                       # OUTPUT_MODE TABLE in the .mrk

# 2. look at what you got
python fit_absorption.py table_run_0.h5 --laue m-3m

# 3. merge every sweep onto one scale and expand by symmetry
python merge.py sweep1/table.h5 sweep2/table.h5 --laue m-3m \
       --out merged.h5 --sigma-out merged_sigma.h5
```

Everything else below is detail, diagnosis, and the traps. (`fit_scale.py` also exists — it fits
`b(φ)` alone, without absorption; `fit_absorption.py` supersedes it for normal use, so it is not
part of the recipe here.)

---

## 0. Mask the hot pixels first

**This one cannot be fixed later.** A voxel run is a *sum* over the pixels that hit it -- a
median of ~275 -- so a hot pixel's counts are added into `sum_counts` at reconstruction and are
indistinguishable afterwards. All the table keeps is the run's centroid, which is nowhere near
the offending pixel. Get it before it goes in:

```bash
python make_mask.py hot.json --nx 1043 --ny 981 --out masks/hot_mask.h5 \
       --check-frame ../frames/frame_00001.cbf
```

then `MASK masks/hot_mask.h5` in the .mrk. `hot.json` comes from `peakhunt --hot-pixels`.

It costs nothing -- ten pixels out of a million, against a symmetry multiplicity of ~17 -- and
on the Si data it removed **557 grossly contaminated runs from one sweep**, reading up to 43 740
where the median is 11. Always pass `--check-frame`: `hot.json` uses (x = column, y = row),
the transpose of meerkat's convention, and getting it backwards masks an innocent pixel and
leaves the hot one in, silently.

## 1. Reconstruct into a table

Take your usual `.mrk` and add:

```
OUTPUT_MODE TABLE
RUN_GAP_FRAMES 20
```

Everything else stays as it was. This writes one row per *run* — a stretch of consecutive frames
during which the Ewald sphere swept through one voxel — carrying the raw counts, the summed
corrections, the pixel count, and the mean detector position and frame number. That last part is
what makes everything downstream possible: corrections you have not fitted yet can be evaluated
later at the position the data actually came from.

Cost: roughly 30 ms/frame, so a 3600-frame sweep takes about two minutes and produces a few
hundred MB. The dense accumulator needs `number_of_pixels³ × 32` bytes of RAM — 7 GB for a 601³
grid, so check you have it.

**Do not** set `BACKGROUND` or `MICROSTEP_FRAMES` in table mode; both destroy the Poisson
statistics the error bars depend on, and the program will refuse.

`RUN_GAP_FRAMES` is how long a voxel may go unhit before its crossing counts as finished.
Nearest-voxel binning makes hits intermittent near tangency, so a small gap must be tolerated;
20 frames is a reasonable default and the result is not sensitive to it.

**Leave `MAX_PIXELS_PER_RUN` unset.** The rotation-axis voxels it removes are worth keeping in
the file — you can always cut them in python, but you cannot put them back.

## 2. Look before you fit

```bash
python fit_absorption.py table_run_0.h5 --laue m-3m
```

This fits `b(φ)` alone and then `b(φ)·a(x,y,φ)` on a few grids, and reports for each:

* **held-out χ²** — fitted on half the voxels, scored on the half it never saw. This is the
  number to watch. A falling training χ² means nothing on its own.
* **the static / φ-varying split of `a`** — absorption *must* change as the crystal turns.
  Whatever part of `a` does not is something else.
* **closure at 360°** — φ=0 and φ=360 are the same crystal orientation, but the model is not
  told that. If the φ dependence is real it must return to itself. Noise will not.
* **unconstrained control points** — how many corners of the `a` grid no data reaches.

Choose the `a` grid from that output: the largest one whose held-out χ² is still improving and
which has no unconstrained points. If some corners are unconstrained it is not fatal — they only
affect voxels nothing was measured at — but it makes plots and summary statistics lie, so know
about it.

## 3. Merge

```bash
python merge.py sweep1/table.h5 sweep2/table.h5 --laue m-3m \
       --a-shape 16 16 18 --out merged.h5 --sigma-out merged_sigma.h5 \
       --multiplicity-out merged_mult.h5
```

Read the agreement line it prints: `I_0 from sweep i / sweep 0` on the voxels both measure. That
is the check that the sweeps landed on one scale, and it should be 1.0. On the Si data it is
1.0002 with a 1.4% spread.

**`--keep-bragg`** puts the Bragg peaks into the output map. They are *always* excluded from the
fit whatever you pass; this only changes what gets merged and written. It is what you want for a
final map and not for anything you intend to fit.

Keeping Bragg means the blunt "reject the brightest 0.1%" rule can no longer be used, since
Bragg *is* the brightest 0.1%. So with `--keep-bragg` the strong voxels are separated by where
they sit, as mdx2 does: strong at an integer hkl is a Bragg peak and stays, strong anywhere else
is a hot pixel, a salt crystal or a zinger and goes.

**`--reject-threshold`** (default 3) is Blessing-style rejection against each voxel's own median
before averaging: drop an observation more than 3 MAD from the median of its symmetry mates.
Note this is a median/MAD test and not sigma clipping, deliberately -- a Poisson hot pixel's
error bar grows as the square root of its own contamination, so it hides behind its sigma, and
it drags the mean it would be compared against. The median does neither. Expect it to drop a few
percent of perfectly good data too: 3 MAD is about 2 sigma, so the tails go. That is the price
of the robustness and it is symmetric, so it does not bias the mean.

All sweeps are refined against **one shared merged intensity**, so they land on a common scale
by construction. Do not fit them separately and scale afterwards if you can avoid it: the ratio
you measure from an overlap is one number derived from a fraction of the data, whereas the
shared `I₀` constrains it with everything at once.

Each sweep keeps its **own** `a` and `b`. This is not a convenience, see the trap below.

The output is symmetry-expanded: every voxel takes the value merged over its whole orbit under
the Laue group. This is what fills the map in. A single sweep measures a few percent of a 601³
grid, but each measured voxel speaks for all its symmetry mates.

`--sigma-out` gives the merged errors, which are real: they come from Poisson counting
statistics propagated through, not from a fudge. Use them; they are what makes weighted
downstream fitting possible. `--multiplicity-out` shows how many observations went into each
voxel, which is the quickest way to spot regions you should not trust.

## 4. Export intermediate maps if you want to look

```bash
python export_maps.py table.h5 --scale-only  --signal scaled.h5     # I = b·I₀
python export_maps.py table.h5 --absorption  --signal abs.h5        # I = a·b·I₀
python export_maps.py table.h5 --signal sig.h5 --background bkg.h5  # I = b·I₀ + c
```

These are per-sweep, not merged, and each is on its own gauge — useful for seeing what a
correction does, not for combining.

---

## Traps

**Absorption cannot be shared between sweeps at different detector swings.** `a(x,y,φ)` is
indexed by detector position, but absorption physically depends on the direction the beam leaves
the *crystal*. Swing the detector and every pixel points somewhere new, so the same (x,y) is a
different exit direction and `a` is not the same function. `merge.py` therefore gives each sweep
its own. If you ever want *one* absorption model across geometries, it has to be parameterized
in the crystal frame — by exit direction, which is what the spherical harmonics of SADABS and
AIMLESS are for.

**The radial profile of the map is not a measurement.** A detector pixel always sees the same
|s| -- rotating the crystal does not move it -- so `a`'s radial part is exactly degenerate with
`I₀`'s radial profile, and symmetry cannot break it because symmetry mates share |s| by
construction. Whatever radial profile comes out is the regularizer's preference. On the Si data
`a` redistributed intensity by 1.485× at low |s| against 0.810× at |s|≈1.2, and constraining it
away cost 0.17% of χ² — i.e. nothing. Read `mdx.absorption`'s module docstring before trusting a
radial profile, especially for a 3D-ΔPDF, which does not forgive a spurious radial envelope.

Two traps go with it. **Scanning the regularization weight is not a valid test** — along a flat
direction of χ² the answer is λ-independent by construction, so stability is the symptom, not
the cure. And **detector radius is not |s|** on a tilted detector; bin diagnostics by |s|.

**The background needs a background measurement.** If you have no crystal-out-of-beam scan, a
radial background is separable from the spherically-averaged diffuse scattering only through the
fact that `I₀` is multiplied by `b` and the background is not. That lever is `var(b)/mean(b)²` —
a *second-order* quantity, ~0.4% for a scale that swings 21%. It works, but it is the weakest
thing here. Take one background scan per crystal and this whole problem goes away.

**mdx2's min-zero gauge assumes that background has been subtracted.** It subtracts a constant so
the smallest value of `c` touches zero — sound when `c` is a leftover excess, catastrophic when
`c` is the whole background, because it deletes the flat part, which is most of it. Off by
default here (`gauge_min_zero=False`). If you compare against mdx2, know which convention you
are in.

**Do not fit the background a scale of its own.** `g(φ)` makes `I₀ → I₀ + α·f(s)` with
`c → c − α·b(φ)·f(s)` an exact degeneracy that no amount of data resolves. It is physically
wrong too: the background does not move when the crystal wobbles.

**Symmetry does nearly all the work.** In principle a 360° rotation crosses every voxel twice,
once on each side of the Ewald sphere, so a P1 crystal should still scale. In practice the
detector covers only a cap of the sphere and the second crossing usually misses it — on the Si
data only 5% of voxels got two runs. Scaling a low-symmetry crystal from a single sweep will
need several sweeps or several crystals.

**Judge a correction by the other dataset, not by χ².** If you have two sweeps, their overlap is
an honest test: they share no data, so agreement between them measures whether a correction is
real. χ² only says the model fits the data it was handed.

**Do not read a relative scale off the mean of `a·b` per sweep.** It is tempting and it is
meaningless: those means are over each sweep's own observations, which sit in different parts of
the detector, and `a` varies across the detector, so they differ even when the model is exactly
right. On the Si data the sweep means gave a ratio of 0.76 while the true exposure ratio was
0.50, and the model was correct all along — `I_0` from the two sweeps agreed to 1.0002. Always
ask about `I_0` on the shared voxels instead; `merge.py` prints it.

**Alternating cannot find a relative scale.** Every voxel a single sweep measures alone defines
its own `I_0`, so its residual is zero at any scale: it knows nothing, but it outnumbers the
shared voxels and votes to stay put. On the Si data 54% and 82% of the two sweeps' observations
were of that kind. `fit_relative_levels` solves the levels exactly instead, in logs where the
model is linear and `I_0` profiles out — voxels seen once drop out identically, which is exactly
right.

---

## Choosing the numbers

| knob | default | how to choose |
|---|---|---|
| `--laue` | `m-3m` | the Laue class of the crystal. Everything depends on this; get it wrong and the merge is nonsense. |
| `--a-shape` | 10 10 12 | from `fit_absorption.py`: largest grid still improving held-out χ² with no unconstrained points. |
| `--n-control` (b) | 37 | ~10° per control point. `b` is smooth; more rarely helps. |
| `--bragg-radius` | 0.25 rlu | large enough to clear the peak and its halo. Excluding a ball around *every* integer node is deliberate — reflection conditions are one more thing to get wrong. |
| `--max-pixels` | 5000 | roughly 20× the median `n_pixels`. Look at the distribution first. |
| `--alpha` | 1.0 | ≪1 chases χ², ≫1 chases smoothness. Normalised so it means the same thing across grids and dataset sizes. |
| `--lam-offset` | 1e-2 | scan it. If the background moves with it, the data is not determining it and you are reporting your prior. |

## Sanity checks worth running every time

1. **Held-out χ².** Not training χ².
2. **Closure of `a` at 360°.** Should be near +1.
3. **`b` between sweeps.** The illuminated volume belongs to the crystal, so independent sweeps
   must recover the same curve — up to amplitude, since the `a`/`b` gauge splits differently in
   different geometries.
4. **The recovered relative scale.** If you know it independently — exposure times, say — the fit
   should reproduce it without being told.
5. **CC between sweeps on their overlap.** mdx2 calls this CC_Rep.
6. **Negative voxels after background subtraction.** Some is noise crossing zero. If they cluster
   at particular `s`, the background is being pushed too hard.

## What is not implemented

* The detector flat field `d(x,y)`. A fine `a` grid currently soaks it up, which conflates two
  different things — one belongs to the pixels, one to the crystal.
* Absorption and background fitted together. They compete: `|s|` depends only on where a photon
  lands, never on φ, so the background lives in the static part of the detector plane, exactly
  where `a`'s static part is.
* Absorption in the crystal frame, which is what combining different detector swings needs.
* Compton scattering and absolute scaling, which mdx2 does not have either.
