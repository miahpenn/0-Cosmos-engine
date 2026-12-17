"""Detached, vacuum-only radial geometry. No production registration."""
from dataclasses import dataclass, replace

import numpy as np

from engine.lattice_wall import LatticeNativeWallGrid
from engine.native_geometry import native_bssn_geometry_terms
from .wall_metric import wall_rows


@dataclass(frozen=True)
class Origin:
    """Analytic limits supplied by the manufacturer, not sampled half cells."""
    a: float
    b: float
    shear: float
    X: float

    def check(self):
        if not np.isfinite([self.a, self.b, self.shear, self.X]).all():
            raise ValueError("nonfinite origin")
        if self.X <= 0 or self.a != self.b or self.a <= 0 or self.shear != 0:
            raise ValueError("irregular origin")


def vacuum_rows(grid, state, *, origin: Origin, regular: bool):
    """Evaluate r3 wall geometry, optionally factoring R=rS on centred rows."""
    origin.check()
    terms = native_bssn_geometry_terms(grid, state)
    r = grid.centers
    a, b, X = state.a, state.b, state.X
    A = a / X**2
    R = terms["areal_radius"]
    D = grid.cell_derivative_fourth
    D2 = grid.cell_second_derivative_fourth
    dA = D(A, parity=1)
    dR = D(R, parity=-1)
    ddR = D2(R, parity=-1)
    wall_rows(grid, state, dA, dR, ddR)
    # The two outer rows keep their existing open or r3 wall closure.
    inner = slice(None, -2)
    if regular:
        S = np.sqrt(b) / X
        ds = D(S, parity=1)
        dds = D2(S, parity=1)
        dR[inner] = (S + r * ds)[inner]
        ddR[inner] = (2 * ds + r * dds)[inner]

    radial = (ddR - 0.5 * (dA / A) * dR) / A
    rr = -2 * radial / R
    theta = (1 - (dR / np.sqrt(A))**2 - R * radial) / R**2
    sectional = (1 - (dR / np.sqrt(A))**2) / R**2
    if regular:
        # (A - S²) / r² is regular for the analytic even, isotropic data.
        angular = ((a - b) / (X**2 * r**2) - 2*S*(ds/r) - ds**2) / (A*S**2)
        theta[inner] = (angular - radial/R)[inner]
        sectional[inner] = angular[inner]

    scalar = rr + 2*theta + terms["delta_R_scalar_connection"]
    radial_mixed = rr + terms["delta_Rr_r_connection"]
    alpha = state.alpha
    # The bound wall dispatch also compares by value. Equal-valued scalar
    # copies must still use scalar W1, even when they coincide with a tensor.
    scalar_grid = (replace(grid, tensor_fields=None)
                   if isinstance(grid, LatticeNativeWallGrid) else grid)
    scalar_d = scalar_grid.cell_derivative_fourth
    da = scalar_d(alpha, parity=1)
    dda = scalar_grid.cell_second_derivative_fourth(alpha, parity=1)
    hess = (dda - 0.5*(dA/A)*da) / A
    lap = hess + 2*dR*da/(A*R)
    shear, trace = state.Aa, state.K
    rows = dict(
        angular=2*sectional, radial=2*rr, connection=terms["delta_R_scalar_connection"],
        R=scalar, Rrr=radial_mixed, Rtheta_metric=theta, radius_prime=dR,
        Aa_L2=-(hess-lap/3) + alpha*(radial_mixed-scalar/3),
        K_L2=-lap,
        H=scalar - shear**2 - 2*(-0.5*shear)**2 + (2/3)*trace**2,
        M=D(shear, parity=1) - (2/3)*scalar_d(trace, parity=1) + 3*shear*dR/R,
    )
    if not all(np.isfinite(row).all() for row in rows.values()):
        raise ValueError("nonfinite vacuum row")
    return rows
