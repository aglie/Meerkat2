# Bugs Identified — Meerkat2

Found while tracing why XDS-integrated Bragg intensities and single-voxel Bragg
intensities from the same frames disagreed on the SNBL PBA datasets
(2026-09-02). Full investigation, with the measurements behind every number:
`~/ag/data/PBA repeat datasets/bragg_integration_study/REPORT.md`.

---

### 1. The sensor quantum-efficiency correction was silently skipped — ✅ FIXED 2026-09-02
- **Location**: `Corrections.cpp` / `calculate_correction_coefficient`;
  `ReconstructionParameters.h` / `ExperimentalParameters::detector`.
- **Issue**: the Pilatus silicon QE correction is guarded by
  `if (experiment.detector=="Pilatus_Si")`. `detector` is a `std::string` with
  **no default**, set only by the `.mrk` keywords `DETECTOR` and
  `DETECTOR_THICKNESS`. A `.mrk` that omits them gets *no* QE correction and
  **no warning of any kind**.
- **Result**: every reconstruction made without those two lines is multiplied by
  a smooth radial ramp of `QE(2θ) = 1 − exp(−μt/cos 2θ)`. On a PILATUS3 X 2M
  (t = 0.450 mm, μ = 2.4135 mm⁻¹ at 0.827 Å) that is **1.385× across 2θ = 0 → 64°**.
  Because a beam-normal detector makes 2θ a function of |q| alone, the ramp is
  exactly radial and therefore degenerate with a Debye–Waller factor — worth a
  spurious ΔU ≈ −0.010 Å². Two years of PBA reconstructions were affected;
  none of the `.mrk` files in that project had the keywords.
- **Fix applied** (`Corrections.{h,cpp}`, `ReconstructionParameters.{h,cpp}`,
  `main.cpp`):
  - Meerkat2 now **prints, at startup, exactly which sensor correction it is
    applying and with which constants** — thickness, μ, and QE at 2θ = 0 and 60°.
  - With no `DETECTOR` line it prints a **loud multi-line warning** naming the
    size of the ramp it is leaving in, and telling you to write either
    `DETECTOR Pilatus_Si` + `DETECTOR_THICKNESS`, or `DETECTOR None` to say you
    meant it.
  - An **unrecognised `DETECTOR` value is now a parser error**, not silence. A
    typo like `Pilatus_si` used to mean "no correction, no message".
  - `DETECTOR_THICKNESS` now defaults to 0 explicitly (it was uninitialised) and
    the startup report warns when it is 0.
- **Still worth doing**: read the material and thickness out of the CBF header
  (`# Silicon sensor thickness 0.000450`), which is where the truth is, and use
  the `.mrk` value only as an override — `CBFImageLoader` already parses that
  header. The Python driver `reconstruct_all_filters.py` in the PBA project does
  this already and refuses to guess.
- **Not a formula error**: the QE expression itself is bit-identical to DIALS'
  `qe_correction()` (`dials/algorithms/integration/corrections.h`), checked
  numerically to 4e-16 over the whole detector.

### 1b. μ(Si) could not be pinned to match the integration program — ✅ FIXED 2026-09-02
- **Issue**: the silicon absorption coefficient was always taken from the
  built-in NIST table, with no way to override it. That is a problem when the
  reconstruction has to be compared against an integration program that uses a
  *different* value for the same physical constant:

  | source | μ(Si) at 0.827 Å |
  |---|---|
  | NIST/XCOM (10.36 cm²/g × 2.329 g/cm³) | 2.413 mm⁻¹ |
  | dxtbx / DIALS | 2.41348 |
  | Meerkat2's own table | 2.41904 |
  | **XDS, derived by itself** | **2.23342** — about 7 % low |

  Alone, that 7 % is a **2.6 % smooth ramp in 2θ** between XDS-integrated and
  reconstructed intensities across a 64° detector — small, but it is exactly the
  kind of term that ends up in a refined ADP.
- **Fix**: new `.mrk` keyword **`DETECTOR_ABSORPTION_COEFFICIENT`** (mm⁻¹), with
  **`SILICON`** accepted as an alias so a `.mrk` and an `XDS.INP` can be checked
  against each other by eye. 0 (the default) keeps the table value. The value in
  use is named in the startup report as `(given)` or `(from the built-in table)`.
  `transmission()` was split into `attenuation_coefficient()` + `transmission()`
  so the report and the per-pixel correction cannot disagree.
- **Verified**: pinning it to the table's own value reproduces the untouched code
  path to 1e-6 (float rounding); the reported and applied μ come from one function.

### 2. `transmission()` interpolates μ/ρ linearly in energy — ⚠️ OPEN
- **Location**: `Corrections.cpp` / `transmission()`, annotated in place.
- **Issue**: the NIST mass-attenuation tables are read with a linear
  interpolation in energy. Between absorption edges μ/ρ falls roughly as E⁻³, so
  on this table's coarse spacing the linear chord sits well above the true curve
  in the middle of an interval.
- **Result**, against log–log interpolation of the *same* table:

  | wavelength | photon energy | error in μ |
  |---|---|---|
  | 0.827 Å | 14.99 keV | **+0.2 %** (sits on the 15 keV node) |
  | 0.700 Å | 17.71 keV | +12.4 % |
  | 0.500 Å | 24.80 keV | +23.1 % |
  | 1.000 Å | 12.40 keV | **+25.1 %** |

  Affects both the air transmission and the silicon QE. It has not bitten yet
  only because every dataset processed so far is at 0.827 Å, where the tabulated
  node and the interpolated value coincide. **Any dataset at another wavelength
  is affected**, and the error is a smooth function of 2θ, so it will look like
  an ADP.
- **Fix**: interpolate linearly in `log(E)` vs `log(μ/ρ)`:
  `ln m = ln m_l + (ln E − ln E_l)·(ln m_r − ln m_l)/(ln E_r − ln E_l)`.
  One-line change; add a regression test pinning μ(Si) at 0.827 Å (2.4134 mm⁻¹,
  which dxtbx and NIST/XCOM both give) and at 1.0 Å.
- **Caution when fixing**: this shifts the corrections for every already-processed
  non-0.827 Å dataset. Bump the version string so reconstructions can be told apart.

### 3. `.mrk` paths cannot contain spaces — ⚠️ OPEN (documented, not fixed)
- **Location**: `ReconstructionParameters.cpp`, the `>>`-based keyword parser.
- **Issue**: values are read with whitespace-tokenised `operator>>`, so
  `DATA_FILE_TEMPLATE /some/path with spaces/f_?????.cbf` is parsed as the path
  `/some/path` followed by the unknown keyword `with`. The error message
  (`Unknown keyword "..."`) does not say that a space is the cause.
- **Workaround in use**: space-free symlinks (`PBA_repeat_datasets` →
  `PBA repeat datasets`).
- **Fix**: read the rest of the line for path-valued keywords, or accept quoted
  values.

---

## Verified correct — do not re-investigate

Checked against DIALS during the same investigation:

- **Polarization** (`calculate_correction_coefficient`). Meerkat2 writes
  `P = (1−f)(1−(n̂·ŝ)²) + f(1−(m̂·ŝ)²)` with `m̂ = normalize(n̂ × k̂)`; DIALS writes
  `P = (1−2f)(1−(n̂·ŝ)²) + f(1+cos²2θ)`. Since {m̂, n̂, k̂} is orthonormal these
  are the same expression, and they agree numerically to **1e-15** over 3600
  pixels spanning the whole detector. The
  `// TODO: CHECK THIS: it works differently than in MEERKAT1 ... Is it possible
  the polarization plane components get scrumbled somewhere?` comment can be
  deleted — the formula is right.
- **Lorentz**. Accumulating `sum(I)` and `count` per voxel and dividing at the
  end (`OutputData.cpp:13`) *is* the Lorentz correction: the reciprocal-space
  volume a pixel sweeps per frame is `δV ∝ ΔΩ·Δφ/L`, so the sample density in a
  voxel is itself ∝ L. Verified on data: the residual against XDS is flat to
  ±2 % over a factor of 13 in XDS's own LP factor.
- **Solid angle (`cos³`) and air transmission**. Applied unconditionally, and
  correct. `cos³` is deliberately absent from DIALS, which integrates spots
  rather than building a density map.
- **Geometry** (`Geometry.h`). Sub-voxel Bragg peak positions from a finished
  reconstruction fit a cell error of ε = +4×10⁻⁵ and a rotation-origin error of
  dφ = +0.0013° — i.e. nothing.
