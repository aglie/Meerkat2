# mdx2-style scaling for meerkat2 voxel tables

A piece-by-piece reimplementation of the scaling machinery of
[mdx2](https://doi.org/10.1107/S2059798324002705) (Meisburger & Ando, *Acta Cryst.* D80,
299–313, 2024), working on the tables that `meerkat2` writes with `OUTPUT_MODE TABLE`.

mdx2 predicts each observation as

    I_predicted = a · d · [b · I₀ + c]

where `a` is absorption over (x, y, φ), `b` the illuminated volume over (φ), `c` an excess
background offset over (s, φ) and `d` a detector flat field over (x, y). Each is a
piecewise-linear function on a grid of control points, kept smooth by Tikhonov regularization.
Because both the model and the merged intensity `I₀` are unknown, the fit alternates: merge the
equivalent observations with the model held fixed, then fit the model with `I₀` held fixed.

**Implemented so far: `b` the illuminated volume, `c` the background offset, `a` the absorption,
and joint multi-sweep merging with symmetry expansion.** Still to come: the detector flat field
`d`, and fitting `a` and `c` together.

This README is the *why* — the reasoning and the evidence behind each choice. For the *how* —
the recipe to run on a new crystal — see [`HOWTO.md`](HOWTO.md).

## The tools

Five command-line scripts, each with `--help`, and the `mdx` library they share. Read a script's
`--help` for its full option set; the reasoning behind what it does is in the sections below.

| script | does | reasoning below |
|---|---|---|
| `make_mask.py` | build a detector mask of hot pixels from `peakhunt`'s `hot.json`, to apply at reconstruction | [Hot pixels](#hot-pixels-bragg-peaks-and-robust-rejection) |
| `fit_scale.py` | fit `b(φ)` alone (`I = b·I₀`); the minimal fit, superseded by `fit_absorption.py` for real use | below |
| `fit_absorption.py` | fit `b(φ)` and `a(x,y,φ)`, cross-validate, and report whether the absorption is real | [Absorption](#absorption) |
| `merge.py` | fit several sweeps against one shared `I₀`, merge on a common scale, symmetry-expand to a full map | [Merging](#merging-the-two-runs) |
| `export_maps.py` | apply a fit back to one sweep and write dense Yell maps (`--scale-only`, `--absorption`, or background) | [Yell output](#yell-output) |

| `mdx` module | contents |
|---|---|
| `table` | reading the `OUTPUT_MODE TABLE` voxel-run files |
| `symmetry` | Laue operators and grouping equivalent voxels (canonical keys) |
| `filters` | keeping Bragg peaks and other outliers out of the fit |
| `scaling` | the `b(φ)` fit, the joint multi-sweep fit, merging, and median/MAD rejection |
| `background` | the `c(s)` Chebyshev offset and profiling `I₀` out |
| `absorption` | the `a(x,y,φ)` trilinear model — **read its docstring on the radial degeneracy** |

`fit_scale.py` and `fit_absorption.py` differ only in that the latter adds `a`; use
`fit_absorption.py` unless you specifically want the scale in isolation.

## Usage

Typical run — mask, reconstruct (in `meerkat2`, see `HOWTO.md`), then fit and merge:

```bash
python make_mask.py hot.json --nx 1043 --ny 981 --out masks/hot.h5   # then MASK in the .mrk
python fit_absorption.py table_run_0.h5 --laue m-3m                   # inspect
python merge.py sweep1/table.h5 sweep2/table.h5 --laue m-3m \
       --out merged.h5 --sigma-out merged_sigma.h5                    # merged, symmetry-expanded
```

To write dense per-sweep maps in the old Yell format, readable by anything that reads a normal
meerkat2 reconstruction:

```bash
python export_maps.py table_run_0.h5 --signal signal.h5 --background background.h5
```

<a name="yell-output"></a>
The model is `I = b(φ)·I₀ + c(s)`, so the signal map holds `I₀ = (I − c)/b` and the background
map holds `c`. The files are written by meerkat2's **own** writer (`meerkat2-write-yell`, built
alongside `Meerkat2`), not by a second implementation of the format in python — the two are
distinguishable by nothing more than whether the format string is tagged ASCII or UTF-8, and
some viewers refuse the file over exactly that. `export_maps.py` finds the tool on `$PATH`, via
`$MEERKAT2_WRITE_YELL`, or in a sibling build directory; if it is missing, a python fallback
reproduces the C++ types exactly and `tests/test_yell_format.py` holds the two to that. The fit
only ever sees the well behaved subset, but `b` and `c` are then applied to every run, so the
maps cover the same voxels the classic reconstruction does. Both maps are masked to the measured
voxels — 3.6% of a 601³ grid on the Si data — so they can be compared or added without claiming a
background where nothing was measured.

## Where the redundancy comes from

Scaling is only possible because the same point in reciprocal space is measured more than once
under different conditions. In principle a 360° rotation crosses every voxel twice, once on
each side of the Ewald sphere — but the detector only covers a cap of that sphere, so in
practice the second crossing usually misses it. On the Si test data only 5% of voxels got two
runs. **Almost all the redundancy therefore comes from Laue symmetry**, which for `m-3m` lifts
the mean multiplicity to about 22. Scaling a low-symmetry crystal from a single sweep will need
either multiple sweeps or several crystals.

## Staying away from what isn't diffuse scattering

The scale is a property of the crystal and the beam, so the fit should only see data that is
plentiful and well behaved. `fit_scale.py` excludes, in order:

| Cut | Why |
|---|---|
| `--bragg-radius` (0.25 rlu) | Bragg peaks are orders of magnitude stronger than the diffuse signal, and their shape depends on mosaicity and divergence, not on anything the scaling model knows. The ball is placed around *every* integer node, ignoring reflection conditions — conservative on purpose. |
| `--max-pixels` (5000) | Voxels on the rotation axis barely move through reciprocal space, so one patch of detector stares at them for the whole sweep and they accumulate pixel counts orders of magnitude above the median. On the Si data 0.18% of runs held 4.4% of all pixels. |
| `--min-counts` (10) | Weights go as `S2²/S1`, so a run that recorded almost no photons claims an enormous weight on the strength of noise. |
| `--top-percentile` (99.9) | A blunt catch for whatever the Bragg mask missed: powder rings from the mount, zingers, ice. |
| `--outlier-sigma` (5) | Observations disagreeing with the merged value of their own voxel. Re-decided from scratch each cycle against the current merge, so an observation wrongly excluded by an early bad scale can come back. |
| multiplicity ≥ 2 | A voxel seen once tells us nothing: `I₀` absorbs any proposed scale and the residual is identically zero. |

## Notes on the implementation

`b` and `I₀` are degenerate against a common factor — scaling one up and the other down
predicts identical intensities — so the gauge is pinned by forcing the mean scale to one.
Without that the pair drifts freely without ever changing χ².

The regularization strength is normalised as `λ = α · trace(AᵀA)/trace(BᵀB)`, following REGALS
and mdx2, so that a given `α` means the same thing regardless of grid spacing, data-set size or
noise level.

Everything here is a *linear* least-squares problem with sparse operators, which scipy solves
directly; JAX would buy nothing. That changes if the nonlinear restraints arrive — the `c > 0`
positivity restraint of the offset model is iterative, and that is where autodiff starts to
earn its keep.

## Results on the Si test data

`03_Si_21AS102_long` run 0: 8.3 M runs, 7.76 M surviving the cuts, 351 k distinct voxels under
`m-3m` at mean multiplicity 22. The fitted scale varies **21% peak-to-peak**, smooth and
non-monotonic — the same character and magnitude as Fig. 3(a) of the mdx2 paper.

Validated by cross-validation on voxels held out of the fit: χ² falls from **7.59 to 4.79**,
with held-out and training χ² agreeing to three digits, so it is not overfitting. χ² remains
well above 1 because `b` is the only term in the model so far; absorption and the background
offset are what should account for the rest.

## Tests

```bash
cd python && python -m pytest tests/ -q
```

The test that matters is `test_recovers_known_scale`: build data whose scale we chose, then
check the refinement finds it without being told. Note that a piecewise-linear model cannot
represent a sinusoid exactly, so such a fit has an interpolation-error floor;
`test_interpolation_error_shrinks_with_more_control_points` pins down that this floor falls as
the grid is refined, which is what distinguishes discretisation from a bug.


## The background offset `c`

`c` is modelled as a Chebyshev series in |s| (13 terms by default), optionally times a smooth
scale `g(φ)`. Note the nesting of mdx2's equation 14, `I = a·d·[b·I₀ + c]`: the offset sits
*outside* `b`, because the background does not care how much crystal is standing in the beam.

Two traps, both of which cost real results before they were found:

**mdx2's min-zero gauge assumes a measured background.** mdx2 subtracts a constant so the
smallest value of `c` touches zero, justified by assuming "the experimental background has been
correctly subtracted" and that some of the data needs no offset at all. Their `c` is only the
leftover excess. Applied to data with *no* background measurement, that step removes the entire
flat part of the background — which is most of it — and the fit will report almost no offset
however much is really there. `gauge_min_zero` therefore defaults to **off** here.

**Alternating minimisation cannot find the offset.** A radial background is distinguishable
from the spherically averaged signal only because `I₀` is multiplied by `b` and the offset is
not, so the entire lever is `var(b)/mean(b)²` — a *second order* quantity, ~0.4% for a scale
that swings 21%. `I₀` and `c` are consequently correlated to the point that alternating between
them crawls: on synthetic data with a planted background it reached 12% of the truth in 30
cycles, 37% in 200 and 90% in 1000. mdx2 gets away with alternating only because its background
is measured beforehand. The fix is to profile `I₀` out analytically — it has a closed form and
is linear in the data, so χ² stays quadratic in the offset coefficients and one linear solve
gives the exact answer. That reaches 101% of the truth in 30 cycles. See
`background.fit_offset_profiled`.

**Do not fit `g(φ)`.** It introduces an *exact* degeneracy: `I₀ → I₀ + α·f(s)` together with
`c → c − α·b(φ)·f(s)` predicts identical intensities for every observation, for any α. Nothing
in the data picks α, and the L2 penalty on `f` cannot help because that direction moves `g`.
On the Si data, enabling it made held-out χ² *worse* (4.493 → 4.665), collapsed the background
to 0.6% and sent `g` swinging over 170%. It is off in the recommended settings. This is also
the physically right choice: the background does not move when the crystal wobbles.

### Results on the Si test data

At `lam_offset` between 1e-6 and 1e-2 the answer is stable at **c ≈ 14% of mean intensity**,
only collapsing once the penalty dominates (λ ≥ 1). That λ-independence over four decades is
the diagnostic that the data, not the prior, is determining the background. The shape decays
from ~81% of mean intensity at low `s` to nearly zero by `s ≈ 0.9` Å⁻¹, as air and capillary
scattering should. Held-out χ² improves 4.789 → 4.493, and `b` grows from 21.2% to 25.3%
peak-to-peak once the offset is in the model.


<a name="absorption"></a>
## Absorption, `a(x, y, φ)`

Trilinear interpolation on a 3D grid of control points, regularized by a 2D Laplacian across
the detector and a second derivative along φ — mdx2's Table 1, and explicitly *not* spherical
harmonics. `refine_scale_and_absorption` fits `I = a(x,y,φ)·b(φ)·I₀`, with no background, so
that what absorption does can be seen on its own.

`a` and `b` share the φ axis, so `a → a·h(φ)` with `b → b/h(φ)` changes nothing. The gauge pins
`a` to average to one across the detector at each φ, leaving `a` the shape and `b` the level.
Only the product matters to the reconstruction.

### Results on the Si test data

**Absorption is the dominant missing term.** Held-out χ², background off:

| model | held-out χ² |
|---|---|
| `b(φ)` only | 4.79 |
| `b(φ)` + `a` on 6×6×8 | 1.99 |
| `b(φ)` + `a` on 10×10×12 | 1.66 |
| `b(φ)` + `a` on 16×16×18 | 1.37 |

Compare the background, which only reached 4.49. Absorption gets χ² most of the way to 1.

`a` is two physically different things superimposed. Splitting it into its φ-averaged and
φ-varying parts gives a static component of ~6% rms and a φ-varying one of ~3% rms. The static
part is not absorption at all — absorption must change as the crystal turns — it is mdx2's
detector flat field `d(x,y)`, which a fine `a` grid absorbs because `d` is just `a` without φ
dependence. Note it is *not* radial either (a radial polynomial explains only 9% of its
variance), so it is not the background in disguise.

The φ-varying part is real absorption, and there is a clean way to see it. Correlating that
part at φ=0 against every other angle, it anti-correlates through the middle and returns to
**+0.945 at φ=359.8°**, with a second maximum near 180°: a 180°-periodic pattern that closes
the loop. The φ control points are fitted independently and the model is never told the scan is
a full turn, so noise cannot produce this.

**Caveat.** `a` and `c` are not yet fitted together, and they are not independent: `|s|` depends
only on where a photon lands, never on φ, so a background is a *static* function of the detector
— exactly the subspace the static part of `a` lives in. Fitting both at once will need the
`a`-static/`c` competition resolved, most likely by adding `d(x,y)` as its own term with `a`
restrained to be the part that actually moves with φ.


## Two datasets, and what cross-checks they permit

`03_Si_21AS102_long` and `04_Si_21AS102_high` are the same crystal, the same beam and the same
360 degree scan, differing only in that the detector is swung from ~19 deg to ~48 deg. That
makes them an unusually good test: quantities that belong to the crystal must agree between the
two fits, which share no information whatsoever.

| | long (19 deg) | high (48 deg) |
|---|---|---|
| runs | 8.34 M | 17.68 M |
| observations after cuts | 7.76 M | 16.43 M |
| distinct voxels under m-3m | 351 k | 1.31 M |
| mean multiplicity | 22.1 | 12.5 |
| held-out chi2, `b` alone | 4.79 | 3.78 |
| held-out chi2, `b`+`a` 6x6x8 | 1.99 | 1.22 |
| held-out chi2, `b`+`a` 10x10x12 | 1.66 | 1.14 |
| held-out chi2, `b`+`a` 16x16x18 | 1.37 | **1.10** |
| unconstrained control points at 16x16x18 | 7 | **0** |

The high-angle data is the better behaved of the two: more of it, over four times the reciprocal
space, and the detector is fully illuminated so no control point goes unconstrained.

**`b(phi)` agrees across the two, r = +0.971.** This is the strongest evidence in the project
that the model is measuring something real: the illuminated volume belongs to the crystal and
the beam, neither of which moved, and two entirely independent fits recover the same curve. Its
*amplitude* differs by 1.63x, which is a gauge artifact rather than physics -- `a` is normalised
to average one over its control grid, but observations do not cover the detector uniformly and
the two geometries weight it differently, so the `a`/`b` split lands in a different place. Only
the product is meaningful.

**`a` does not agree across the two, and should not.** The static parts correlate at only +0.54
and the phi-varying parts at +0.35. That is expected once the parameterization is taken
seriously: `a(x, y, phi)` is indexed by *detector* position, but absorption physically depends
on the direction the diffracted beam leaves the *crystal*. Swinging the detector re-points every
pixel, so the same (x, y) probes a different exit direction in the two datasets and `a` is
simply not the same function. The same goes for the static part: a fixed pixel sees a different
2-theta, hence a different background, at the two swings.

So the earlier claim in this file that the static part of `a` "is mdx2's detector flat field" is
too strong. Were it purely the flat field it would be a property of the physical pixels and
would agree; at +0.54 it is roughly half flat field and half something that follows the
geometry. mdx2 can index absorption by detector position because it works at one fixed
geometry. **Combining sweeps taken at different detector swings needs absorption parameterized
in the crystal frame** -- by exit direction, which is what the spherical harmonics of SADABS and
AIMLESS are for -- rather than in detector coordinates.


## Merging the two runs

`merge.py` takes any number of sweeps and fits them **against one shared merged intensity**, so
they land on a common scale by construction rather than by a ratio measured from an overlap
afterwards. Each sweep keeps its own `a` and `b` — the objection above means absorption cannot
be shared across swings — but `I₀` is common, and that is what ties the scales together. It then
merges with inverse-variance weights and symmetry-expands the result to a full map. See
`mdx.scaling.refine_joint`.

That the sweeps ended on a common scale is a question about `I₀`, not about the mean of `a·b`
(those means are over each sweep's own detector region, where `a` differs, so they are not a
relative scale — reading one off them gave 0.76 when the true exposure ratio was 0.50). `merge.py`
reports the right thing: `I₀` from each sweep on the voxels they share. On the two Si sweeps it is
**1.0002, spread 1.4%** — they agree to 0.02%.

The relative scale falls out of that shared `I₀` as **1.989**, which is the factor of 2 the old
`double.mrk` applied by hand (`SCALES 2`): the model recovers it from the data alone, knowing
nothing of exposure times. A good check on the whole chain.

> **Getting the relative scale right needs care.** Voxels a single sweep measures alone define
> their own `I₀` and have zero residual at any scale — they carry no information about the
> relative level yet outnumber the shared voxels and hold a naive alternating fit still (on the
> Si data 54% and 82% of observations are of that kind, and twenty cycles moved the level only
> from 1.15 towards 0.50 as far as 0.93). `mdx.scaling.fit_relative_levels` solves the levels
> exactly instead, in logs where the model is linear and `I₀` profiles out and singly-measured
> voxels drop out identically.

Merging at the table level like this is tighter than merging the exported maps afterwards: the
per-map overlap gives a reproducibility measure (mdx2's CC_Rep, two independent measurements of
the same crystal) of **CC +0.9884, 4.0% robust per-voxel spread**, whereas the shared-`I₀`
agreement above is 1.4%. Maps carry no errors, so merging them cannot weight by inverse variance;
the tables can, which is why `merge.py` works from them.


## Does absorption actually help? Ask the other dataset

The two runs never see each other's data, so their overlap is an honest test of whether a
correction improves anything -- mdx2's CC_Rep, but between two measurements of the *same*
crystal rather than two crystals. Compared on the 3.0 M voxels both measured:

| correction | recovered scale | CC | CC (log) | per-voxel spread |
|---|---|---|---|---|
| scale only, `I = b(φ)·I₀` | 1.998 | +0.9798 | +0.9744 | 5.9% |
| scale + absorption, `I = a·b·I₀` | 1.989 | +0.9884 | +0.9834 | **4.0%** |

Absorption cuts the disagreement between two independent measurements by a third. That is a far
better argument than a falling chi2, which only says the model fits the data it was given.

Both fits recover the exposure ratio of 2 that the existing workflow applies by hand -- the
scale-only fit to within 0.1%, the absorption fit to 0.5% -- from the data alone.

`export_maps.py --scale-only` writes the `I = b(φ)·I₀` version, with neither absorption nor
background.


## Hot pixels, Bragg peaks, and robust rejection

Three things that only bite on the *final* map, as opposed to the fit.

**Hot pixels must be masked at reconstruction; there is no downstream fix.** A run is a sum over
~275 pixels and its `sum_counts` already contains the hot one by the time the table exists. The
only thing the table keeps about where those pixels were is the run's centroid, which is nowhere
near the culprit. `make_mask.py` builds a meerkat mask from `peakhunt`'s `hot.json`; the .mrk
then needs `MASK`, which nothing in this dataset had ever switched on. On the Si data two pixels
sat at a **median of 412 158 and 823 485 counts** against a typical pixel's 8, and they had
poisoned **557 runs in the long sweep alone**, reading up to 43 740 where the median is 11.
After masking, the brightest non-Bragg run is 85.

Note `hot.json` uses (x = column, y = row), the transpose of meerkat's convention. `make_mask.py
--check-frame` verifies against a real frame, because getting it backwards masks an innocent
pixel, leaves the hot one in, and says nothing.

**Keeping Bragg costs you the percentile cut.** `--keep-bragg` puts the peaks in the map (they
are always out of the fit regardless). But then "reject the brightest 0.1%" cannot be used, since
Bragg *is* the brightest 0.1%. Separate them by position instead, as mdx2 does: strong at an
integer node is a Bragg peak, strong anywhere else is contamination.

**Rejection before merging is median/MAD, not sigma clipping.** `--reject-threshold` (default 3)
implements the Blessing rule: drop an observation more than 3 MAD from the median of its
symmetry mates. Sigma clipping is the wrong instrument here — a Poisson hot pixel's error bar
grows as the square root of its own contamination, so it partly hides behind its sigma, and it
drags the mean it would be compared against. The median does neither.

One subtlety: the MAD is floored by what the quoted errors predict a MAD should be
(0.6745 × median σ). Without the floor the test has a hole — where more than half a voxel's
observations happen to be identical, easily done at low counts, the MAD is exactly zero and then
*no* deviation however vast is significant, so the outlier walks through. A voxel's scatter
cannot honestly be smaller than its error bars.
