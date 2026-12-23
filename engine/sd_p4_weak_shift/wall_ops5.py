"""The wall rows of `wall_ops.closed` with one more term: ghosts from 1, z^2, z^3, z^4, z^5 through five centres, z = (r - 12) / h. Off by default.

wall_ops leaves z^5 out, so its two outer D2 rows are third order. These are fourth. The slope at the wall is still zero by construction, not measured.
Derivation, controls and limits: research/sd_p4_wall_closure (Finch, #696). Each row is put together in fractions and rounded once.
Only the last two rows of D1, D2, DA and the face row differ from wall_ops. DA extends r^3 A, which has no slope at a quiet wall (M = 0 with X' = 0).
"""
from fractions import Fraction as F
from functools import lru_cache

import numpy as np

from .wall_ops import R, closed

NODES = tuple(F(-i, 2) for i in (1, 3, 5, 7, 9))
POWERS = (0, 2, 3, 4, 5)


@lru_cache(None)
def extension(z):
    """Weights on NODES, wall inward, that give the value at z of anything in the span."""
    a = [[t**k for t in NODES] + [F(z)**k] for k in POWERS]
    for i in range(5):
        j = next(j for j in range(i, 5) if a[j][i])
        a[i], a[j] = a[j], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(5):
            if j != i:
                a[j] = [u - a[j][i] * v for u, v in zip(a[j], a[i])]
    return tuple(row[-1] for row in a)


def _row(m, i, stencil, cubed):
    out = [F(0)] * m
    for j, w in zip(range(i - 2, i + 3), stencil):
        if j < m:
            out[j] += F(w, 12)
        else:                                               # a ghost, half-integer distance beyond the wall
            for k, v in enumerate(extension(F(2 * (j - m) + 1, 2))):
                l = m - 1 - k
                out[l] += F(w, 12) * v * (F(2 * l + 1, 2 * j + 1)**3 if cubed else 1)
    return np.array([float(x) for x in out])


def closed5(m):
    """D1, D2, DA, face as `closed(m)` gives them, with the wall rows replaced."""
    if type(m) is not int or m < 8:
        raise ValueError("eight rows or more")
    h = R / m
    D1, D2, DA, face = closed(m)
    for i in (m - 2, m - 1):
        D1[i] = _row(m, i, (1, -8, 0, 8, -1), False) / h
        D2[i] = _row(m, i, (-1, 16, -30, 16, -1), False) / h**2
        DA[i] = _row(m, i, (1, -8, 0, 8, -1), True) / h
    face[:] = 0.
    face[-1:-6:-1] = [float(v) for v in extension(F(0))]
    return D1, D2, DA, face
