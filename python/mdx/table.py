"""Reading the voxel-run tables written by ``meerkat2`` with ``OUTPUT_MODE TABLE``.

Each row of the table is one *run*: a stretch of consecutive frames during which the Ewald
sphere swept through one voxel. See the README of the main project for the file layout.
"""

from dataclasses import dataclass

import h5py
import numpy as np

COLUMNS = (
    "voxel_h", "voxel_k", "voxel_l",
    "sum_counts", "sum_corrections", "n_pixels",
    "mean_x", "mean_y", "mean_frame",
)


@dataclass
class VoxelTable:
    """A table of voxel runs, plus the grid it was reconstructed on."""

    voxel_h: np.ndarray
    voxel_k: np.ndarray
    voxel_l: np.ndarray
    sum_counts: np.ndarray
    sum_corrections: np.ndarray
    n_pixels: np.ndarray
    mean_x: np.ndarray
    mean_y: np.ndarray
    mean_frame: np.ndarray

    lower_limits: np.ndarray
    step_sizes: np.ndarray
    number_of_pixels: np.ndarray
    unit_cell: np.ndarray
    first_frame: int
    last_frame: int

    def __len__(self):
        return len(self.n_pixels)

    @property
    def intensity(self):
        """Poisson maximum-likelihood intensity of each run, ``S1 / S2``."""
        return self.sum_counts / self.sum_corrections

    @property
    def sigma(self):
        """Its error bar. ``S1`` is a sum of raw counts, so its Poisson variance is ``S1``."""
        return np.sqrt(self.sum_counts) / self.sum_corrections

    @property
    def voxel_index(self):
        """Grid indices as an (N, 3) array."""
        return np.stack([self.voxel_h, self.voxel_k, self.voxel_l], axis=1)

    def hkl(self):
        """Fractional Miller indices at the centre of each run's voxel, as (N, 3)."""
        return self.lower_limits[None, :] + self.voxel_index * self.step_sizes[None, :]

    def centered_index(self):
        """Grid indices measured from the voxel at ``hkl = 0``, as an (N, 3) integer array.

        Symmetry operators of the Laue group are integer matrices in the reciprocal lattice
        basis, so on a grid that is symmetric about the origin they map these integers onto
        other integers exactly. Working in this space keeps the symmetry bookkeeping free of
        rounding. Raises if the grid is not centred on the origin.
        """
        origin = -self.lower_limits / self.step_sizes
        rounded = np.round(origin)
        if np.any(np.abs(origin - rounded) > 1e-4):
            raise ValueError(
                "the reconstruction grid does not have a voxel at hkl = 0 "
                f"(origin would sit at voxel {origin}), so symmetry operators do not map "
                "grid points onto grid points; reconstruct with SYMMETRIC_LIMITS"
            )
        return self.voxel_index - rounded.astype(np.int64)[None, :]

    def select(self, mask):
        """A new table holding only the rows selected by a boolean mask."""
        return VoxelTable(
            **{c: getattr(self, c)[mask] for c in COLUMNS},
            lower_limits=self.lower_limits,
            step_sizes=self.step_sizes,
            number_of_pixels=self.number_of_pixels,
            unit_cell=self.unit_cell,
            first_frame=self.first_frame,
            last_frame=self.last_frame,
        )


def load(filename):
    """Read a voxel-run table written by meerkat2."""
    with h5py.File(filename, "r") as f:
        missing = [c for c in COLUMNS if c not in f]
        if missing:
            raise ValueError(
                f"{filename} is missing the columns {missing}; it does not look like a "
                "meerkat2 table (was it reconstructed with OUTPUT_MODE TABLE?)"
            )
        cols = {c: f[c][:] for c in COLUMNS}
        return VoxelTable(
            **cols,
            lower_limits=f["lower_limits"][:].astype(np.float64),
            step_sizes=f["step_sizes"][:].astype(np.float64),
            number_of_pixels=np.array([
                f["number_of_pixels_h"][()],
                f["number_of_pixels_k"][()],
                f["number_of_pixels_l"][()],
            ]),
            unit_cell=f["unit_cell"][:].astype(np.float64),
            first_frame=int(f["first_frame"][()]),
            last_frame=int(f["last_frame"][()]),
        )
