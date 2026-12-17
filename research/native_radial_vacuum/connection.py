"""Static vacuum rates for the R4 wall experiment. No stage or registration."""
from dataclasses import replace

import numpy as np

from engine import native_geometry as native
from engine.lattice_wall import LatticeNativeWallGrid
from .geometry import vacuum_rows


def _lambda_l2(grid, state, wall_radius_prime):
    """Zero shift, lambda_m=2. Preserve the native interior M convention."""
    r, h = grid.centers, grid.dr
    a, b, alpha, shear = state.a, state.b, state.alpha, state.Aa
    radius = r * np.sqrt(b) / state.X
    # Odd reflection at the centre only. The outer rows come from W1/W1b
    # primitive extensions, since R does not vanish at the physical wall.
    u = np.r_[-radius[1::-1], radius]
    dr = np.r_[(u[:-4] - 8*u[1:-3] + 8*u[3:-1] - u[4:]) / (12*h),
               wall_radius_prime]
    scalar = replace(grid, tensor_fields=None).cell_derivative_fourth
    ds = grid.cell_derivative_fourth(shear, parity=1)
    gap = shear - (-0.5 * shear)
    momentum = ds - (2/3)*scalar(state.K, parity=1) + 2*gap*dr/radius
    return (-2*(shear*scalar(alpha, parity=1) + alpha*ds)/a
            - 4*alpha*gap/(r*b) + 2*alpha*momentum/a)


def wall_vacuum_rates(grid, state, *, origin):
    """Return instantaneous metric, trace, shear and connection rates.

    Requires a live bound native wall and prescribed positive lapse.
    The caller supplies a vacuum state and its analytic origin limits.
    """
    if not isinstance(grid, LatticeNativeWallGrid) or np.any(state.beta != 0):
        raise ValueError("requires native wall and zero shift")
    rows = vacuum_rows(grid, state, origin=origin, regular=True)
    explicit = native.native_explicit_rhs(grid, state)
    l3 = native.native_primary_l3_rhs(grid, state)
    rates = {key: explicit[key] for key in ("a", "b", "X")}
    for key in ("K", "Aa"):
        rates[key] = rows[key + "_L2"] + l3[key]
    rates["Lambda"] = (_lambda_l2(grid, state, rows["radius_prime"][-2:])
                       + native.native_lambda_l3_rhs(grid, state))
    if not all(np.isfinite(v).all() for v in rates.values()):
        raise ValueError("nonfinite vacuum rate")
    return rates
