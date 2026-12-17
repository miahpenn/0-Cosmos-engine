"""Manufactured zero-time vacuum audit. Print signed rows as JSON."""
import json
import numpy as np

from engine import lattice_wall as wall, native_geometry as native
from engine import v55_pirk_adapter as adapter
from .geometry import Origin, vacuum_rows
from .centre_reference import centre_reference

GRIDS = (24, 48, 96, 192)
CASES = ("flat", "gauge", "negative", "positive", "mapped_negative",
         "mapped_positive", "lapse", "shear", "tensor")


def manufacture(n, bounded, case):
    ops, vacuum, _ = adapter.vendor_modules()
    vg = (wall.lattice_wall_grid(n, 12., clock="i") if bounded
          else ops.SphericalCellGrid(n, 12.))
    q = vacuum.flat_state(vg)
    r = vg.centers
    x = r / 12
    k = {"negative": -1/512, "positive": 1/512}.get(case.removeprefix("mapped_"), 0.)
    mapped = case == "gauge" or case.startswith("mapped_")
    f = 1 + .01*(1-x*x)**6 if mapped else np.ones(n)
    fp = f - .12*x*x*(1-x*x)**5 if mapped else f
    # A=R'²/(1-kR²), R=r f. Enforce a b²=1.
    scale = fp / np.sqrt(1-k*(r*f)**2)
    q.X[:] = (scale*f*f)**(-1/3)
    q.a[:] = (q.X*scale)**2
    q.b[:] = (q.X*f)**2
    x0 = 1/1.01 if mapped else 1.
    if k < 0:
        q.K[:] = -3*np.sqrt(-k)
    if case in ("flat", "lapse", "shear"):
        x0 = 31/32
        q.X[:] = x0
    if case == "lapse":
        q.alpha[:] = 1+.01*np.cos(np.pi*x)
    if case == "shear":
        q.Aa[:] = .001*x*x*(1-5*x*x/7)
    if case == "tensor":
        # r³(1-b^(3/2)) has zero derivative at the wall.
        q.b[:] = (1-.01*x*x*(1-5*x*x/7))**(2/3)
        q.a[:] = q.b**-2
        q.X[:] = 1+.01*np.cos(np.pi*x)
        x0 = 1.01
    vg = wall.bind(vg, q)
    g = wall.native_wall_grid(vg) if bounded else native.NativeSphericalCellGrid(n, 12.)
    q.Lambda[:] = native.metric_connection_lambda(g, q)
    return vg, g, q, Origin(1., 1., 0., x0), k


def read(n, bounded, case):
    vg, g, q, origin, k = manufacture(n, bounded, case)
    _, vacuum, _ = adapter.vendor_modules()
    ctrl = native.native_bssn_constraints(g, q)
    ref = adapter.geometry_constraints(vg, q)
    raw = native.native_primary_l2_rhs(g, q)
    vendor = vacuum.primary_l2_rhs(vg, q)
    r3, r4 = [vacuum_rows(g, q, origin=origin, regular=flag)
              for flag in (False, True)]
    # Sensitivity to half-ULP input rounding in a and b alone.
    S = np.sqrt(q.b)/q.X
    allowance = (np.spacing(q.a)+np.spacing(q.b))/(g.centers**2*q.a*S**2)
    return dict(r=g.centers, k=k, r3=r3, r4=r4, scalar_ab_allowance=allowance,
                centre_decimal=centre_reference(g, q, r4),
                original=dict(Aa_L2=raw["Aa"], K_L2=raw["K"], H=ctrl["H"], M=ctrl["M"]),
                adapter=dict(Aa_L2=vendor["Aa"], K_L2=vendor["K"],
                             H=ref["hamiltonian"], M=ref["momentum"]))


if __name__ == "__main__":
    print(json.dumps({f"{n}-{edge}-{case}": read(n, edge=="wall", case)
                      for n in GRIDS for edge in ("wall", "open") for case in CASES},
                     default=lambda a: a.tolist(), allow_nan=False))
