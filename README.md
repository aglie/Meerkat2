# Meerkat2

Meerkat2 is a program for reconstructing reciprocal space from single-crystal diffraction measurements. It takes raw detector frames (CBF or HDF5 format) and an orientation matrix from [XDS](https://xds.mr.mpg.de/) (`XPARM.XDS`) and reconstructs them onto a regular grid in reciprocal space.

Pre-built binaries for Linux, Windows and macOS are available on the [Releases](../../releases) page.

## Usage

```
Meerkat2 configuration_file.mrk
```

Meerkat2 reads a single plain-text configuration file (conventionally `.mrk`). Lines starting with `#` or `!` are comments.

### Example configuration file (CBF)

```
# reconstruct.mrk

DATA_FILE_TEMPLATE ../frames/sample_?????.cbf
XPARM_FILE ../XPARM.XDS
FIRST_FRAME 1
LAST_FRAME 3599
NUMBER_OF_PIXELS 601 601 601
LOWER_LIMITS -6 -6 -22
SYMMETRIC_LIMITS
POLARIZATION_PLANE_NORMAL 1 0 0
POLARIZATION_FACTOR 0.99
OUTPUT_FILENAME reconstruction.h5
MASK masks/mask.h5
```

### Example configuration file (HDF5)

For HDF5 input, provide the file path directly in `DATA_FILE_TEMPLATE` (no `?` wildcards) and specify the internal dataset path with `HDF5_DATASET_NAME`. To find the correct dataset path, inspect your file with `h5ls -r yourfile.h5`.

```
# reconstruct.mrk

DATA_FILE_TEMPLATE /data/experiment/frames.h5
HDF5_DATASET_NAME /entry/data/data
XPARM_FILE ../XPARM.XDS
FIRST_FRAME 1
LAST_FRAME 3600
NUMBER_OF_PIXELS 601 601 601
LOWER_LIMITS -6 -6 -22
SYMMETRIC_LIMITS
POLARIZATION_PLANE_NORMAL 1 0 0
POLARIZATION_FACTOR 0.99
OUTPUT_FILENAME reconstruction.h5
MASK masks/mask.h5
```

### Configuration keywords

| Keyword | Arguments | Description                                                                                                                                                                              |
|---|---|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `DATA_FILE_TEMPLATE` | path | Path to raw frames. For CBF files, replace the frame number with `?` characters following the XDS convention. For HDF5 files, provide the file path directly without wildcards.          |
| `HDF5_DATASET_NAME` | path | Internal HDF5 dataset path to the 3D frame array (e.g. `/entry/data/data`). Required when the input is an HDF5 file. The dataset must have dimensions `[num_frames, height, width]`.    |
| `XPARM_FILE` | path | Path to `XPARM.XDS` or `GXPARM.XDS` with the crystal orientation matrix determined by XDS.                                                                                               |
| `FIRST_FRAME` | n | First frame number to reconstruct.                                                                                                                                                       |
| `LAST_FRAME` | n | Last frame number to reconstruct. Can be omitted.                                                                                                                                        |
| `NUMBER_OF_PIXELS` | Nh Nk Nl | Number of voxels in the output grid along h, k, l. Should be odd.                                                                                                                        |
| `LOWER_LIMITS` | h k l | Minimum h, k, l values in the reconstructed volume. For 3D-∆PDF calculations, use integer values.                                                                                        |
| `UPPER_LIMITS` | h k l | Maximum h, k, l values. Alternatively, use `SYMMETRIC_LIMITS`.                                                                                                                           |
| `SYMMETRIC_LIMITS` | | Flag (no arguments). Sets the upper limits to the negated lower limits, making the grid symmetric around the origin. Required for FFT-based Fourier transform to the PDF map.            |
| `POLARIZATION_PLANE_NORMAL` | x y z | Direction of the polarisation plane normal in the XDS laboratory coordinate system.                                                                                                      |
| `POLARIZATION_FACTOR` | f | Polarization factor: 0.5 for X-ray tube, close to 1.0 for synchrotron radiation.                                                                                                         |
| `OUTPUT_FILENAME` | path | Output file name. The output is in HDF5-based Yell format (see below).                                                                                                                   |
| `MASK` | path | Path to an HDF5 mask file. Must contain a dataset `/data` with the same pixel dimensions as the detector: 1 = reconstruct, 0 = ignore. Use to mask hot pixels, beamstop, etc.            |
| `MICROSTEP_FRAMES` | n | Number of sub-steps per frame. Use n > 1 to reduce aliasing when rotation steps are coarse (e.g. 1 degree). Default: 1.                                                                  |
| `RECONSTRUCT_EVERY_NTH_FRAME` | n | Reconstruct every n-th frame and skip the rest. Speeds up calculation at a price of ignoring experimental data, useful for seeing reconstructions live during an experiment. Default: 1. |
| `DETECTOR` | name | Detector type (e.g. `Pilatus_Si`). Used for absorption correction. Default: no correction.                                                                                               |
| `DETECTOR_THICKNESS` | mm | Detector sensor thickness in mm. Used together with `DETECTOR` for absorption correction.                                                                                                |
| `OUTPUT_MODE` | ARRAY \| TABLE | `ARRAY` (default) writes the classic rebinned 3D array in Yell format. `TABLE` writes a table of voxel runs instead, see below.                                                          |
| `RUN_GAP_FRAMES` | n | `TABLE` mode only. Number of frames a voxel may go unmeasured before the crossing is considered finished and the next hit starts a new run. Default: 20.                                 |
| `MAX_PIXELS_PER_RUN` | n | `TABLE` mode only. Discard runs built from more than n pixels. Removes voxels sitting on the rotation axis, which stare at the same part of reciprocal space for the whole sweep. Default: 0 (keep everything). |

## Output format (voxel table)

With `OUTPUT_MODE TABLE`, Meerkat2 does not average the data down to one number per voxel.
Instead it emits one row per *run*: a stretch of consecutive frames during which the Ewald
sphere sweeps through a given voxel. A voxel is normally crossed twice per 360° rotation, once
on each side of the Ewald sphere, and those two crossings see the crystal under quite different
absorption and illumination conditions. Keeping them apart is what makes it possible to fit the
background and the illuminated volume correction afterwards, following the recipe of
[mdx2](https://doi.org/10.1107/S2059798324002705) (Meisburger & Ando, *Acta Cryst.* D80, 299–313, 2024).

The output HDF5 file contains one 1D dataset per column, all of the same length:

| Dataset | Type | Description |
|---|---|---|
| `voxel_h`, `voxel_k`, `voxel_l` | int16 | Voxel indices in the output grid. |
| `sum_counts` | float32 | `S1`, sum of raw detector counts over the pixels of the run. |
| `sum_corrections` | float32 | `S2`, sum of correction factors over the same pixels, with the `SCALES` frame scale folded in. |
| `n_pixels` | uint32 | Number of pixels contributing to the run. |
| `mean_x`, `mean_y` | float32 | Count-weighted mean detector coordinate of the run. |
| `mean_frame` | float32 | Count-weighted mean frame number of the run. |

plus the grid metadata (`lower_limits`, `step_sizes`, `unit_cell`, `number_of_pixels_*`) and the
settings used (`run_gap_frames`, `max_pixels_per_run`, `first_frame`, `last_frame`).

The intensity of a run and its error are

    I = sum_counts / sum_corrections
    sigma_I = sqrt(sum_counts) / sum_corrections

This is the Poisson maximum-likelihood estimator, and it weights each pixel by its reliability:
pixels with a large correction factor carry more information and count for more. Because
`sum_counts` is a sum of *raw* counts, its Poisson variance is `sum_counts` itself, which is
where the error bar comes from. This is why the frame scale is folded into `sum_corrections`
rather than multiplied onto the counts, and why `BACKGROUND` and `MICROSTEP_FRAMES` are refused
in this mode: both would break the Poisson statistics. Symmetry, merging, and the fitting of the
background and the illuminated volume correction all happen downstream in python.

Rows are not sorted; group them by `(voxel_h, voxel_k, voxel_l)` to find the repeat observations
of a voxel.

## Output format (Yell)

Reconstructions are saved in the Yell file format, an HDF5-based format originally defined for the program Yell. These files can be used for calculation and refinement of the 3D-∆PDF.

Each file contains a 3D data array along with metadata:

| Dataset | Content |
|---|---|
| `format` | Format string (`"Yell 1.0"`) |
| `data` | 3D array of reconstructed intensities |
| `unit_cell` | Unit cell parameters (a, b, c, alpha, beta, gamma) |
| `step_sizes` | Grid step size along h, k, l |
| `lower_limits` | Coordinates of voxel `data[0,0,0]` |
| `is_direct` | `False` for diffuse scattering, `True` for PDF maps |

Yell files can be opened with any HDF5 library (Python/h5py, Matlab, C++, etc.).

### Visualisation

Reconstructed reciprocal space can be visualised with [DensityViewer](https://magnetcondensat.github.io/DensityViewer/) (available for Mac, Windows and Linux). General-purpose tools like Paraview can also open these files but will not display correct voxel aspect ratios.

## Building from source

Meerkat2 uses CMake and automatically downloads its dependencies (HDF5, Eigen, bitshuffle) during the build:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```

On macOS, you can select the target architecture:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DTARGET_ARCH=arm64   # Apple Silicon
cmake -B build -DCMAKE_BUILD_TYPE=Release -DTARGET_ARCH=x86_64  # Intel
```

HDF5 and bitshuffle are built from source and linked statically, so the binary does not depend on
whatever HDF5 happens to be installed on the machine. To link against a system HDF5 instead (it
must provide the C++ API):

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_TOTAL_STATIC=OFF
```

Requires CMake 3.24+ and a C++17 compiler.

## Repository map

### C++ — reconstruction (this directory)

Reads detector frames + an XDS orientation and reconstructs reciprocal space, either as a dense
rebinned array (`OUTPUT_MODE ARRAY`, the classic behaviour) or as a table of voxel runs
(`OUTPUT_MODE TABLE`, for the scaling pipeline). Built with CMake; produces two executables,
`Meerkat2` and `meerkat2-write-yell`.

| area | files |
|---|---|
| entry point, reconstruction loops | `main.cpp` |
| parameters, `.mrk` and `XPARM.XDS` parsing | `ReconstructionParameters.{h,cpp}` |
| geometry, pixel → hkl | `Geometry.{h,cpp}` |
| per-pixel corrections (polarization, solid angle, absorption) | `Corrections.{h,cpp}` |
| frame loading (CBF, HDF5) | `AbstractImageLoader`, `CBFImageLoader`, `HDFImageLoader`, `HDFDataReader`, `ImageLoaderFactory`, `libs/nanocbf/` |
| dense array output (Yell format) | `OutputData.{h,cpp}` |
| voxel-run table output | `VoxelTable.{h,cpp}` |
| HDF5 helpers | `Hdf5HelperFun*.{h,cpp}` |
| `meerkat2-write-yell` tool (one authoritative Yell writer, shared with python) | `write_yell.cpp` |
| HDF5 / Eigen / CBFlib / bitshuffle download + build | `cmake/`, `CMakeLists.txt` |

The `.mrk` keywords, `OUTPUT_MODE TABLE`, and the table's on-disk layout are documented in the
[Usage](#usage) and [Output format](#output-format-voxel-table) sections above.

### Python — scaling, absorption, background, merging (`python/`)

An mdx2-style pipeline that reads the voxel-run tables and fits the corrections the
reconstruction cannot: illuminated volume `b(φ)`, absorption `a(x,y,φ)`, background `c(s)`, then
merges sweeps and symmetry-expands to a final map. Pure python (numpy/scipy/h5py); no build.

* [`python/README.md`](python/README.md) — the reasoning and evidence, with a table of all five
  CLI scripts and the `mdx` library modules.
* [`python/HOWTO.md`](python/HOWTO.md) — the step-by-step recipe to run it on a new crystal.
* `python/tests/` — `pytest` suite (`cd python && python -m pytest tests -q`).

### Documentation

| file | what |
|---|---|
| `README.md` (this file) | the C++ reconstruction program, and this map |
| `python/README.md` | the scaling pipeline: why it does what it does |
| `python/HOWTO.md` | the scaling pipeline: how to run it |

Per-crystal analysis write-ups live with the data, not in the repo — each processed dataset gets
an `ANALYSIS.md` next to its reconstructions recording what was done and what to trust.
