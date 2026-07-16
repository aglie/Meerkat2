"""Laue symmetry: mapping equivalent voxels onto a common representative.

Scaling works by comparing repeat measurements of the same point in reciprocal space, so
something has to say which observations are measurements of the same thing. With a single
rotation a voxel is crossed by the Ewald sphere twice, but the detector only covers a cap of
that sphere, so in practice the second crossing usually misses the detector and almost all the
redundancy comes from symmetry.

Operators are integer matrices acting on Miller indices. On a grid centred on the origin with
equal steps they map grid points exactly onto grid points, so all the bookkeeping here is done
in integer grid coordinates and is free of rounding.
"""

import itertools

import numpy as np


def _signed_permutations():
    """The 48 operators of Laue class m-3m: every permutation of (+-h, +-k, +-l)."""
    ops = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            m = np.zeros((3, 3), dtype=np.int64)
            for row, (col, s) in enumerate(zip(perm, signs)):
                m[row, col] = s
            ops.append(m)
    return np.array(ops)


def _from_generators(gens):
    """Close a set of generator matrices into a group, always including inversion."""
    ops = {tuple(np.eye(3, dtype=np.int64).ravel())}
    gens = list(gens) + [-np.eye(3, dtype=np.int64)]
    changed = True
    while changed:
        changed = False
        for a in list(ops):
            for g in gens:
                m = (g @ np.array(a, dtype=np.int64).reshape(3, 3))
                key = tuple(m.ravel())
                if key not in ops:
                    ops.add(key)
                    changed = True
    return np.array([np.array(o, dtype=np.int64).reshape(3, 3) for o in sorted(ops)])


_ROT_Z4 = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], dtype=np.int64)
_ROT_X2 = np.array([[1, 0, 0], [0, -1, 0], [0, 0, -1]], dtype=np.int64)
_ROT_Z2 = np.array([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], dtype=np.int64)
_ROT_Y2 = np.array([[-1, 0, 0], [0, 1, 0], [0, 0, -1]], dtype=np.int64)

_GROUPS = {
    "-1": lambda: _from_generators([]),
    "2/m": lambda: _from_generators([_ROT_Y2]),
    "mmm": lambda: _from_generators([_ROT_Z2, _ROT_X2]),
    "4/mmm": lambda: _from_generators([_ROT_Z4, _ROT_X2]),
    "m-3": lambda: _from_generators([
        _ROT_Z2, _ROT_X2, np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.int64),
    ]),
    "m-3m": _signed_permutations,
}


def operators(laue_group):
    """Integer operator matrices of a Laue class, as an (n_ops, 3, 3) array."""
    try:
        ops = _GROUPS[laue_group]()
    except KeyError:
        raise ValueError(
            f"unknown Laue group {laue_group!r}; known groups are {sorted(_GROUPS)}"
        ) from None
    return ops


def asu_canonical_key(index, ops, span, chunk=2_000_000):
    """One integer per voxel, equal for exactly the voxels the group maps onto each other.

    ``index`` holds integer grid coordinates measured from the origin, as (N, 3). The key is the
    largest encoding among the voxel's images under the group. Which image that is does not
    matter; that it is the same for every member of the orbit does.

    ``span`` sets the encoding and **must be the same** for every set of voxels whose keys are
    to be compared -- observations and a grid being expanded onto, for instance. Passing a span
    derived from each set separately would silently give the same voxel two different keys.
    """
    index = np.asarray(index, dtype=np.int64)
    if len(index) and int(np.abs(index).max()) > span:
        raise ValueError(f"index reaches {int(np.abs(index).max())}, beyond the given span {span}")
    stride = 2 * span + 1

    best = np.full(len(index), np.iinfo(np.int64).min, dtype=np.int64)
    for start in range(0, len(index), chunk):
        block = index[start:start + chunk]
        block_best = np.full(len(block), np.iinfo(np.int64).min, dtype=np.int64)
        for op in ops:
            image = block @ op.T
            key = ((image[:, 0] + span) * stride + (image[:, 1] + span)) * stride \
                + (image[:, 2] + span)
            np.maximum(block_best, key, out=block_best)
        best[start:start + chunk] = block_best
    return best


def asu_group_index(index, ops, chunk=2_000_000, span=None):
    """Label each observation with which symmetry-equivalent set of voxels it belongs to.

    Returns ``(labels, n_groups)`` with labels in ``0 .. n_groups - 1``. Pass ``span`` when the
    labels have to line up with another set of voxels; see :func:`asu_canonical_key`.
    """
    index = np.asarray(index, dtype=np.int64)
    if span is None:
        span = int(np.abs(index).max()) + 1 if len(index) else 1
    best = asu_canonical_key(index, ops, span, chunk)
    _, labels = np.unique(best, return_inverse=True)
    return labels, int(labels.max()) + 1 if len(labels) else 0
