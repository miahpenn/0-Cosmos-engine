"""Detached degree-five Neumann wall candidate; not imported by the engine."""
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from engine.sd_p4_weak_shift.wall_ops import closed as control
R = 12.
NODES = tuple(-F(2*i+1, 2) for i in range(5))
POWERS = (0, 2, 3, 4, 5)

@lru_cache(None)
def extension(z):
    """At dimensionless z from the wall, interpolate span 1,z²,z³,z⁴,z⁵."""
    z = F(z)
    a = [[t**k for t in NODES]+[z**k] for k in POWERS]
    for i in range(5):
        j = next(j for j in range(i, 5) if a[j][i])
        a[i], a[j] = a[j], a[i]
        q = a[i][i]
        a[i] = [v/q for v in a[i]]
        for j in range(5):
            if j != i:
                q = a[j][i]
                a[j] = [u-q*v for u,v in zip(a[j], a[i])]
    return tuple(row[-1] for row in a)

def _row(m, i, weights, *, radial_shear=False):
    """Compose centre/outer stencil with exact ghosts, before binary64 rounding.

    For DA the extrapolated even-Neumann variable at the wall is r³ A;
    for D1/D2 it is the actual field. The interior stencil is unchanged.
    """
    out = [F(0)]*m
    for k, w in zip(range(-2, 3), weights):
        j = i+k
        if j < m:
            out[j] += w
        else:
            a = extension(F(2*(j-m)+1,2))
            rg = F(2*j+1, 2)
            for k2, v in enumerate(a):
                l = m-1-k2
                rat = (F(2*l+1,2)/rg)**3 if radial_shear else F(1)
                out[l] += w*v*rat
    return tuple(out)

def closed5(m):
    """Return the control ABI (D1,D2,DA,face), replacing only wall rows.

    Requires five interior centres. The original engine implementation,
    including the origin continuation and all unmodified rows, is the control.
    Not a production selector, solver or time step.
    """
    if type(m) is not int or m < 5:
        raise ValueError("degree-five wall closure requires at least five centres")
    h = R/m
    D1, D2, DA, face = control(m)
    w1 = tuple(F(k,12) for k in (1,-8,0,8,-1))
    w2 = tuple(F(k,12) for k in (-1,16,-30,16,-1))
    for i in (m-2,m-1):
        D1[i] = np.array(_row(m,i,w1),dtype=float)/h
        D2[i] = np.array(_row(m,i,w2),dtype=float)/h**2
        DA[i] = np.array(_row(m,i,w1,radial_shear=True),dtype=float)/h
    face[:] = 0.
    face[-1:-6:-1] = np.array(extension(F(0)),dtype=float)
    return D1,D2,DA,face
