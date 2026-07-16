"""A piece-by-piece reimplementation of the mdx2 scaling machinery, on meerkat2 voxel tables.

mdx2 (Meisburger & Ando, Acta Cryst. D80, 299-313, 2024) reduces diffuse scattering by fitting
a scaling model to the redundancy in the data:

    I_predicted = a * d * [b * I_0 + c]

with ``a`` absorption over (x, y, phi), ``b`` illuminated volume over (phi), ``c`` an excess
background offset over (s, phi) and ``d`` a detector flat field over (x, y). Each is a
piecewise-linear function on a grid of control points, kept smooth by Tikhonov regularization,
and refined by alternating with a merge of the equivalent observations.

Implemented so far:

* :mod:`mdx.table`     -- reading meerkat2 ``OUTPUT_MODE TABLE`` files
* :mod:`mdx.symmetry`  -- Laue operators and grouping of equivalent voxels
* :mod:`mdx.filters`   -- keeping Bragg peaks and other outliers out of the fit
* :mod:`mdx.scaling`   -- the illuminated volume scale ``b(phi)``

Still to come: the absorption term ``a``, the offset ``c``, the flat field ``d``, and merging
to a final map.
"""

from . import filters, scaling, symmetry, table  # noqa: F401

__all__ = ["table", "symmetry", "filters", "scaling"]
