"""Outward-rounded binary64 interval arrays (used only for the B_update derivative bound).

Every operation rounds to nearest and then widens each endpoint by one ulp outward,
which encloses the exact result under binary64 round-to-nearest.
"""
from fractions import Fraction

import numpy as np

_NINF = -np.inf
_PINF = np.inf


def _dn(x):
    return np.nextafter(x, _NINF)


def _up(x):
    return np.nextafter(x, _PINF)


def enclose(x):
    """Tightest binary64 [lo, hi] around an exact Fraction."""
    f = float(x)
    fx = Fraction(f)
    lo = f if fx <= x else float(np.nextafter(f, _NINF))
    hi = f if fx >= x else float(np.nextafter(f, _PINF))
    return lo, hi


def up_float(x):
    """Smallest-ish binary64 >= exact Fraction x."""
    return enclose(x)[1]


class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = np.asarray(lo, dtype=np.float64)
        hi = lo if hi is None else np.asarray(hi, dtype=np.float64)
        if np.any(lo > hi):
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(x):
        return x if isinstance(x, IV) else IV(x, x)

    @staticmethod
    def frac(xs):
        """Interval array enclosing a list of exact Fractions (or one Fraction)."""
        if isinstance(xs, Fraction):
            lo, hi = enclose(xs)
            return IV(lo, hi)
        pairs = [enclose(x) for x in xs]
        return IV([p[0] for p in pairs], [p[1] for p in pairs])

    def __add__(self, o):
        o = IV.of(o)
        return IV(_dn(self.lo + o.lo), _up(self.hi + o.hi))

    __radd__ = __add__

    def __sub__(self, o):
        o = IV.of(o)
        return IV(_dn(self.lo - o.hi), _up(self.hi - o.lo))

    def __rsub__(self, o):
        return IV.of(o) - self

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __mul__(self, o):
        o = IV.of(o)
        p = np.stack([self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi])
        return IV(_dn(p.min(axis=0)), _up(p.max(axis=0)))

    __rmul__ = __mul__

    def __getitem__(self, k):
        return IV(self.lo[k], self.hi[k])

    def mag(self):
        """Upper bound of |x| over the interval (exact: max of endpoint magnitudes)."""
        return np.maximum(np.abs(self.lo), np.abs(self.hi))

    def contains(self, x):
        return bool(Fraction(float(self.lo)) <= x <= Fraction(float(self.hi)))


def concat(parts):
    return IV(np.concatenate([np.atleast_1d(p.lo) for p in parts]),
              np.concatenate([np.atleast_1d(p.hi) for p in parts]))


def zeros(n):
    return IV(np.zeros(n))


def place(base, k, val):
    """Return base with val added at index k (interval add)."""
    lo = base.lo.copy(); hi = base.hi.copy()
    s = IV(lo[k], hi[k]) + val
    lo[k] = s.lo; hi[k] = s.hi
    return IV(lo, hi)
