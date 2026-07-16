"""Deciding which observations are fit to determine a scale factor.

The scale is a property of the crystal and the beam, not of any particular voxel, so it should
be measured on data that is well behaved and plentiful. Anything that is bright, sharp, or
pathologically sampled is a liability here: it carries little information about the scale and
a lot of potential to bias it.
"""

import numpy as np


def bragg_mask(hkl, radius):
    """Keep only voxels further than ``radius`` (in reciprocal lattice units) from a Bragg peak.

    Bragg peaks sit at integer Miller indices. They are orders of magnitude stronger than the
    diffuse signal, their shape depends on mosaicity and beam divergence rather than on
    anything the scaling model knows about, and they saturate and bleed. Excluding a ball
    around every integer node is deliberately conservative: it does not consult the reflection
    conditions, so it also throws away the systematically absent nodes, which cost little and
    would otherwise be a way to get the mask subtly wrong.

    ``radius`` is measured in reciprocal lattice units, which is exact for a cubic cell and an
    approximation for anything else.
    """
    delta = hkl - np.round(hkl)
    return np.linalg.norm(delta, axis=1) >= radius


def sampling_mask(n_pixels, max_pixels=None, min_pixels=1):
    """Drop runs built from an unreasonable number of pixels.

    Voxels lying on the rotation axis barely move through reciprocal space, so the same patch
    of detector points at them for the whole sweep and they pile up pixel counts orders of
    magnitude above the median. Their intensity is an average over one long look at one place,
    which is exactly the kind of measurement a scale factor cannot be inferred from.
    """
    keep = n_pixels >= min_pixels
    if max_pixels is not None:
        keep &= n_pixels <= max_pixels
    return keep


def counting_mask(sum_counts, min_counts=10):
    """Drop runs with too few accumulated counts to have a meaningful weight.

    Weights go as 1/sigma^2 = S2^2/S1, so a run that happened to record very few photons claims
    an enormous weight on the strength of a number that is mostly noise. A floor on the counts
    keeps those from steering the fit. Runs with no counts at all would give infinite weight.
    """
    return sum_counts >= max(min_counts, 1)


def intensity_percentile_mask(intensity, upper_percentile=99.9):
    """Drop the brightest tail outright.

    A blunt instrument against whatever the Bragg mask missed: powder rings from the mount,
    zingers, scattering from ice. Set ``upper_percentile`` to None to keep everything.
    """
    if upper_percentile is None:
        return np.ones(len(intensity), dtype=bool)
    return intensity <= np.percentile(intensity, upper_percentile)


def redundancy_mask(group, n_groups, min_multiplicity=2):
    """Keep only observations of voxels that were measured more than once.

    A voxel seen exactly once tells us nothing about the scale: the merged intensity absorbs
    whatever scale is proposed and the residual is identically zero. Such observations cannot
    influence the fit but do inflate the normalisation of the regularizer, so they are removed
    rather than merely ignored.
    """
    counts = np.bincount(group, minlength=n_groups)
    return counts[group] >= min_multiplicity
