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

**Implemented so far: `b`, the illuminated volume.** Still to come: `a`, `c`, `d`, and merging
to a final map.

## Usage

```bash
python fit_scale.py table_run_0.h5 --laue m-3m --out scale_run_0.h5
```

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
