"""First-party native spherical metric, connection, Ricci and lapse witnesses.

Derivation outline
------------------
Write the physical spherical 3-metric as

    dl^2 + R(l)^2 dOmega^2,   dl = sqrt(A(r)) dr,
    A(r) = a(r)/X(r)^2,       R(r) = r sqrt(b(r))/X(r).

For this warped-product metric, the orthonormal/mixed Ricci components follow
from the sectional curvatures:

    R^r_r     = -2 R_{,ll}/R,
    R^theta_theta = (1 - R_{,l}^2 - R R_{,ll})/R^2,
    R_scalar  = R^r_r + 2 R^theta_theta.

The metric-derived tensor and the reference-metric BSSN connection-form
witnesses are kept distinct off the connection-constraint surface. Let
deltaLambda be the difference between the evolved connection variable and its
metric contraction. The radial reduction of the reference-metric Ricci identity
gives separate scalar and radial-component corrections:

    delta(R_scalar) = X^2 partial_r(deltaLambda),
    delta(R^r_r) = X^2 [partial_r(deltaLambda) + (a'/2a) deltaLambda].

Do not infer the scalar by tracing the off-constraint radial component: the
native module preserves the reduced BSSN scalar and radial expressions as
separate witnesses. The raw metric scalar is also returned for independent
curvature checks.
The lapse identities follow from the same warped product:

    D_l D_l alpha = [alpha'' - (A'/2A) alpha']/A,
    D^2 alpha = D_l D_l alpha + 2 R' alpha'/(A R).

No vendor module is imported here. The pinned implementation is used only by
separate tests as a differential comparator. These pure geometry routines are
not wired into the production adapter.
"""

from __future__ import annotations

import math
import numpy as np


def _profile(values, n: int, name: str) -> np.ndarray:
    raw = np.asarray(values)
    if raw.shape != (n,):
        raise ValueError(f"{name} must have shape ({n},)")
    if raw.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real numeric data")
    out = np.asarray(raw, dtype=float)
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    return out


def _source_profile(values, n: int, name: str) -> np.ndarray:
    if values is None:
        return np.zeros(n, dtype=float)
    raw = np.asarray(values)
    if raw.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real numeric data")
    if raw.ndim == 0:
        raw = np.full(n, float(raw))
    if raw.shape != (n,):
        raise ValueError(f"{name} must be scalar or shape ({n},)")
    out = np.asarray(raw, dtype=float)
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    return out


def _d1(grid, values: np.ndarray, parity: int) -> np.ndarray:
    return np.asarray(grid.cell_derivative_fourth(values, parity=parity), dtype=float)


def _d2(grid, values: np.ndarray, parity: int) -> np.ndarray:
    return np.asarray(grid.cell_second_derivative_fourth(values, parity=parity), dtype=float)


def metric_connection_lambda(grid, state) -> np.ndarray:
    """Metric value of the evolved reference-metric connection function.

    Contracting the spherical connection relative to the flat reference metric
    gives Lambda_metric = a'/(2 a^2) - b'/(a b) + 2(1/b - 1/a)/r.
    The fields a,b are even; Lambda_metric is odd at the regular origin.
    """
    r = np.asarray(grid.centers, dtype=float)
    n = len(r)
    a = _profile(state.a, n, "a")
    b = _profile(state.b, n, "b")
    if np.any(a <= 0.0) or np.any(b <= 0.0):
        raise ValueError("conformal metric coefficients a and b must be positive")
    da = _d1(grid, a, 1)
    db = _d1(grid, b, 1)
    result = da / (2.0 * a**2) - db / (a * b) + 2.0 * (1.0 / b - 1.0 / a) / r
    if not np.all(np.isfinite(result)):
        raise ValueError("metric connection lambda produced non-finite values")
    return result


def _wall_radial_metric_outer_jets(grid, a, b, X, *, tangent=None):
    """Last two (A', R', R'') rows, optionally with their directional jets.

    Compose physical metric fields from primary W1/W1b ghosts. R is
    odd at the origin, but it is positive at the reflecting outer
    wall; the generic odd wall-zero extension is not appropriate.
    """
    # Keep import local: lattice_wall imports the native grid API.
    from ..lattice_wall import is_lattice_wall

    if not is_lattice_wall(grid):
        return None
    r = np.asarray(grid.centers, dtype=float)
    h = grid.dr
    rg = grid.r_max + h * np.array([0.5, 1.5])
    if tangent is None:
        ad = bd = Xd = None
    else:
        ad, bd, Xd = (_real_tangent(v, r.shape) for v in tangent)

    def tensor(u, ud, exponent):
        shell = r**3 * (1.0 - u**exponent)
        ext = 1.0 - grid._wall_ghosts(shell, 2) / rg**3
        if not np.all(np.isfinite(ext)) or np.any(ext <= 0.0):
            raise ValueError("invalid W1b primary wall ghost")
        value = np.r_[u[-4:], ext**(1.0 / exponent)]
        if ud is None:
            return value, None
        shell_dot = -r**3 * exponent * u**(exponent - 1.) * ud
        ext_dot = -grid._wall_ghosts(shell_dot, 2) / rg**3
        slope = np.r_[ud[-4:], ext**(1.0/exponent-1.) * ext_dot/exponent]
        return value, slope

    aa, aad = tensor(a, ad, -0.75)
    bb, bbd = tensor(b, bd, 1.5)
    xx = np.r_[X[-4:], grid._wall_ghosts(X, 2)]
    if not np.all(np.isfinite(xx)) or np.any(xx <= 0.0):
        raise ValueError("invalid W1 conformal-factor wall ghost")
    A = aa / xx**2
    R = np.r_[r[-4:], rg] * np.sqrt(bb) / xx

    def first(u):
        return (u[:-4] - 8.0*u[1:-3] + 8.0*u[3:-1] - u[4:])/(12.0*h)

    def jets(w, y):
        # Difference form suppresses cancellation of constant offsets.
        z = y[2:-2]
        second = (16.0*((y[1:-3]-z)+(y[3:-1]-z))
                  - (y[:-4]-z) - (y[4:]-z))/(12.0*h*h)
        return first(w), first(y), second

    value_jets = jets(A, R)
    if tangent is None:
        return value_jets
    xxd = np.r_[Xd[-4:], grid._wall_ghosts(Xd, 2)]
    Ad = A*(aad/aa - 2.0*xxd/xx)
    Rd = R*(0.5*bbd/bb - xxd/xx)
    tangent_jets = jets(Ad, Rd)
    if not all(np.isfinite(y).all() for y in tangent_jets):
        raise ValueError("nonfinite derived wall tangent")
    return value_jets, tangent_jets


def _real_tangent(value, shape):
    a = np.asarray(value)
    if a.shape != shape or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError("expected a finite real primary tangent on the wall grid")
    return a


def _w1_sectional_intrinsic_ricci(grid, a, b, X, lambda_metric):
    """W1 physical-jet sectional Ricci, excluding the existing F8 outer rows."""
    from dataclasses import replace

    from ..lattice_wall import W1_FACE_CLOCK, is_lattice_wall

    if not is_lattice_wall(grid) or grid.clock != W1_FACE_CLOCK:
        return None
    scalar_grid = replace(grid, tensor_fields=None)
    r = grid.centers
    A = a / X**2
    S = np.sqrt(b) / X

    def log_jet(y):
        z = y - y[0]
        first = scalar_grid.cell_derivative_fourth(z, parity=1) / y
        second = scalar_grid.cell_second_derivative_fourth(z, parity=1) / y
        return first, second - first**2

    U, Up = log_jet(A)
    B, Bp = log_jet(S)
    _, xp = log_jet(X)
    J = (a - b) / b
    Jp = (1.0 + J) * (U - 2.0*B)
    vp = scalar_grid.cell_derivative_fourth(lambda_metric, parity=-1)
    ap = scalar_grid.cell_derivative_fourth(a - 1.0, parity=1)
    common = -0.5*Up + xp + ap*lambda_metric - 2.0*Jp/r + 2.0*J/r**2
    scalar = (common - 2.0*Bp + 2.0*J/r**2 - 6.0*B**2 - 12.0*B/r
              + 2.0*U/r + 2.0*U*B) / A + X**2*vp
    # The angular sectional curvature uses only first metric derivatives.
    angular = J/r**2 - 2.0*B/r - B**2
    radial = 0.5*scalar - angular/A
    # A nested radius-two derivative first reaches a ghost at n-4.
    # Direct factored warped curvature on n-4,n-3 keeps that join local.
    ring = slice(-4, -2)
    proper = Bp + B**2 + 2.0*B/r - 0.5*U*(1.0/r+B)
    scalar[ring] = ((2.0*angular - 4.0*proper)/A)[ring]
    radial[ring] = (-2.0*proper/A)[ring]
    return scalar[:-2], radial[:-2]


def native_bssn_geometry_terms(grid, state) -> dict[str, np.ndarray]:
    """Return native physical/BSSN Ricci and lapse-Hessian witnesses.

    Expected state attributes: a, b, X, alpha and Lambda. Returns the raw
    metric-derived Ricci scalar and mixed components alongside the separate
    reference-metric BSSN scalar/radial witnesses. Away from the connection
    constraint, do not assume the latter pair has an exact discrete trace
    identity. State arrays are only read; the function does not mutate input.
    """
    r = np.asarray(grid.centers, dtype=float)
    n = len(r)
    if r.ndim != 1 or r.size < 5 or not np.all(np.isfinite(r)) or np.any(r <= 0.0):
        raise ValueError("grid centres must be a finite positive 1-D profile with at least five cells")
    a = _profile(state.a, n, "a")
    b = _profile(state.b, n, "b")
    X = _profile(state.X, n, "X")
    alpha = _profile(state.alpha, n, "alpha")
    Lambda = _profile(state.Lambda, n, "Lambda")
    if np.any(a <= 0.0) or np.any(b <= 0.0) or np.any(X <= 0.0):
        raise ValueError("metric coefficients a, b and X must be positive")
    if np.any(alpha <= 0.0):
        raise ValueError("lapse alpha must be positive")

    # Physical radial metric coefficient and areal radius from
    # gamma_rr=a/X^2, gamma_OmegaOmega=r^2 b/X^2.
    A = a / X**2
    areal_radius = r * np.sqrt(b) / X
    dA = _d1(grid, A, 1)
    dR = _d1(grid, areal_radius, -1)
    d2R = _d2(grid, areal_radius, -1)
    outer = _wall_radial_metric_outer_jets(grid, a, b, X)
    if outer is not None:
        dA[-2:], dR[-2:], d2R[-2:] = outer
    d_a = _d1(grid, a, 1)

    # Radial proper derivatives: d/dl = A^(-1/2) d/dr.
    dR_dl = dR / np.sqrt(A)
    d2R_dl2 = (d2R - 0.5 * (dA / A) * dR) / A
    Rr_metric = -2.0 * d2R_dl2 / areal_radius
    Rtheta_metric = (
        1.0 - dR_dl**2 - areal_radius * d2R_dl2
    ) / areal_radius**2

    Lambda_metric = metric_connection_lambda(grid, state)
    deltaLambda = Lambda - Lambda_metric
    d_deltaLambda = _d1(grid, deltaLambda, -1)

    # Connection-form correction derived from
    # delta R_tilde_ij = gamma_tilde_{k(i} d_{j)} deltaLambda^k
    #                    + deltaLambda^k Gamma_tilde_(ij)k.
    delta_R_scalar = X**2 * d_deltaLambda
    delta_Rr = X**2 * (
        d_deltaLambda + 0.5 * (d_a / a) * deltaLambda
    )
    R_scalar_metric = Rr_metric + 2.0 * Rtheta_metric
    sectional = _w1_sectional_intrinsic_ricci(grid, a, b, X, Lambda_metric)
    if sectional is not None:
        R_scalar_metric[:-2], Rr_metric[:-2] = sectional
        Rtheta_metric[:-2] = 0.5 * (R_scalar_metric[:-2] - Rr_metric[:-2])
    Rr_r = Rr_metric + delta_Rr
    R_scalar = R_scalar_metric + delta_R_scalar

    # Covariant lapse Hessian from the warped-product metric, rather than a
    # copied vendor RHS expression.
    d_alpha = _d1(grid, alpha, 1)
    d2_alpha = _d2(grid, alpha, 1)
    DrDr_alpha = (d2_alpha - 0.5 * (dA / A) * d_alpha) / A
    lap_alpha = DrDr_alpha + 2.0 * dR * d_alpha / (A * areal_radius)

    out = {
        "R": R_scalar,
        "Rr_r": Rr_r,
        "R_metric": R_scalar_metric,
        "Rr_r_metric": Rr_metric,
        "Rtheta_theta_metric": Rtheta_metric,
        "delta_R_scalar_connection": delta_R_scalar,
        "delta_Rr_r_connection": delta_Rr,
        "Lambda_metric": Lambda_metric,
        "connection_constraint": Lambda - Lambda_metric,
        "areal_radius": areal_radius,
        "DrDr_alpha": DrDr_alpha,
        "lap_alpha": lap_alpha,
    }
    for name, values in out.items():
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{name} geometry witness produced non-finite values")
    return out

