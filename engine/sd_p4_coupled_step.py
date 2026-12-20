"""Detached F21 field-only stage RHS and manufactured trial. No posting entry point.

The geometry substage holds canonical q,p and the medium fixed for its
CMC tangent. The only included owner is the F6 field action.
This cannot stand in for T2 or a live
installed stage. The functions here do not enter the legacy source projection.
"""
from dataclasses import dataclass, replace
from types import MappingProxyType, SimpleNamespace

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded

from . import lattice_wall as wall
from .native_geometry import (
    native_cmc_explicit_metric_rhs,
    native_lambda_l2_rhs,
    native_lambda_l3_rhs,
    native_primary_l2_rhs,
    native_primary_l3_rhs,
)
from .sd_p4_field_observer import _projection
from .sd_p4_field_source import (
    CLOCK, FieldStage, _action_terms, _bond_integrals, _check, _digest, _frozen,
    prepare_field_stage,
)

_W1 = np.array([3675., -1225., 441., -75.]) / 2816.
_KAPPA = 8. * np.pi
_STAGE_FIELDS = ("a", "b", "X", "Aa", "K", "Lambda", "beta", "B")
_BASE = "fc1296b77195f505ef02c92a84d861aafe4cf618"


@dataclass(frozen=True, slots=True)
class StageRHS:
    stage_id: str
    digest: str
    producer: FieldStage
    source: MappingProxyType
    field_rate_readback: MappingProxyType
    geometry_rate: MappingProxyType
    geometry_l2: MappingProxyType
    geometry_l3: MappingProxyType
    source_terms: MappingProxyType
    coarse_lapse: np.ndarray
    lapse_rate: np.ndarray
    K_rate: float
    curvature_trace_residual: np.ndarray
    cmc_stencil_residual: np.ndarray
    raw_wall_lapse_rate: float
    wall_lapse_rate: float
    wall_traction: float
    fixed_wall_work: float = 0.
    owner_scope: str = "manufactured field only; prescribed frozen medium; no archive background"
    tangent_scope: str = "geometry split at fixed canonical q,p; no full coupled tangent"
    clock: str = CLOCK
    qualification: bool = False
    evolution: bool = False


def _readonly(values):
    return MappingProxyType({k: _frozen(v) for k, v in values.items()})


def _face(v):
    return _W1 @ v[-1:-5:-1]


def _interp(grid, y, exponent=None):
    """Spline the primary field, with a W1 or transformed W1b outer face."""
    r, R = grid.centers, grid.r_max
    centre = (9*y[0] - y[1]) / 8
    if exponent is None:
        face, slope = _face(y), 0.
    else:
        transformed = 1. - _face(r**3 * (1. - y**exponent)) / R**3
        if transformed.real <= 0:
            raise ValueError("nonpositive primary W1b wall face")
        face = transformed**(1. / exponent)
        slope = 3. * (1. - face**exponent) / (R*exponent*face**(exponent-1.))
    return CubicSpline(np.r_[0., r, R], np.r_[centre, y, face],
                       bc_type=((1, 0.), (1, slope)))


def _metric(grid, a, b, X, x):
    sa, sb, sx = (_interp(grid, y, e)(x)
                  for y, e in ((a, -.75), (b, 1.5), (X, None)))
    if any(not np.isfinite(y).all() or np.any(y.real <= 0) for y in (sa, sb, sx)):
        raise ValueError("invalid reconstructed stage metric")
    return np.sqrt(sa)/sx, np.sqrt(sb)/sx


def _first_bound(grid, a, b, X):
    """Role-specific first derivatives, including nonlinear W1b ghosts.

    Differentiate this operation for the lapse tangent. The physical stage
    is cross-checked against the actual pinned bound derivative, so an alias
    collision that selects a different role is not silently interpreted.
    """
    # Match the radii calculation used by the pinned bound W1b ghosts.
    r = grid.r_max - (np.arange(grid.n)[::-1] + .5)*grid.dr
    rg = grid.r_max + grid.dr*np.array([.5, 1.5])
    out = []
    for y, power in ((a, -.75), (b, 1.5), (X, None)):
        if power is None:
            right = grid._wall_ghosts(y, 2)
        else:
            t = 1. - grid._wall_ghosts(r**3*(1. - y**power), 2) / rg**3
            if np.any(t.real <= 0):
                raise ValueError("invalid W1b metric ghost")
            right = t**(1./power)
        v = np.r_[y[1::-1], y, right]
        out.append((v[:-4]-8.*v[1:-3]+8.*v[3:-1]-v[4:])/(12.*grid.dr))
    return out


def _coef(grid, a, b, X):
    dr_a, dr_b, dr_X = _first_bound(grid, a, b, X)
    return -0.5*dr_a/a + dr_b/b - dr_X/X + 2./grid.centers, X*X/a


def _lapse_map(grid, c, inv, Q, tangent=None):
    """Native W4 band plus four deferred corrections; optional map derivative."""
    h = grid.dr
    ci = c/(2.*h)
    m, S = Q/inv, 1./inv
    B = np.zeros((3, grid.n))
    B[1] = -2./h**2 - m
    B[0, 1:] = (1./h**2 + ci)[:-1]
    B[2, :-1] = (1./h**2 - ci)[1:]
    B[1, 0] += 1./h**2 - ci[0]
    B[1, -1] += 1./h**2 + ci[-1]
    solve = lambda x: solve_banded((1, 1), B, x, check_finite=True)
    D1 = lambda x: grid.cell_derivative_fourth(x, parity=1)
    D2 = lambda x: grid.cell_second_derivative_fourth(x, parity=1)
    u = solve(-S)
    if tangent is not None:
        dc, di, dQ = tangent
        dm, dS = (dQ-m*di)/inv, -di/inv**2
        dB = np.zeros_like(B)
        dB[1] = -dm
        dB[0, 1:] = dc[:-1]/(2.*h)
        dB[2, :-1] = -dc[1:]/(2.*h)
        dB[1, 0] -= dc[0]/(2.*h)
        dB[1, -1] += dc[-1]/(2.*h)

        def mat_d(v):
            x = dB[1]*v
            x[:-1] += dB[0, 1:]*v[1:]
            x[1:] += dB[2, :-1]*v[:-1]
            return x

        du = solve(-dS-mat_d(u))
    for _ in range(4):
        d1u = D1(u)
        corr = solve(D2(u)+c*d1u-m*u+S)
        if tangent is not None:
            du -= solve(D2(du)+c*D1(du)-m*du+dc*d1u-dm*u+dS-mat_d(corr))
        u -= corr
    if not np.isfinite(u).all() or np.any(u <= 0):
        raise ValueError("field-only W4 lapse is not positive")
    kdot = 1./wall.w1_face_lapse(u)
    alpha = kdot*u
    if tangent is None:
        return alpha, kdot
    # Differentiate the normalization, then make its dependent outer
    # coordinate explicit at roundoff (no modification of archive operands).
    dN = kdot*(du-alpha*_face(du))
    raw = float(_face(dN))
    outer = -(_W1[1:] @ dN[-2:-5:-1])/_W1[0]
    scale = abs(kdot)*np.max(abs(du)) + np.max(abs(dN))
    if abs(outer-dN[-1]) > 32*np.finfo(float).eps*scale:
        raise ArithmeticError("W1 rate normalization discrepancy exceeds roundoff")
    dN[-1] = outer
    return dN, raw


def _scale_projected(grid, cuts, f, a, b, X, records, scale):
    # The fit conserves coordinate-volume shell moments. The result is
    # a point source: convert at that SAME coarse centre, with no
    # implicit determinant-one or conformal-flatness substitution.
    d = _projection(f, cuts, records)
    W = scale*X**3/(np.sqrt(a)*b)
    return {k: y*W for k, y in d.items()}


def evaluate_stage(grid, geometry, q, p, *, stage_id, medium, source_scale,
                   lambda_m=2., enabled=False):
    """Return a fresh sourced RHS and CMC checks, with no state advancement.

    Only the zero-shift manufactured W1-face chart is reviewed. The supplied
    geometry lapse is intentionally not consumed. The CMC problem and
    remaining rates use one new field-only stage from this geometry and
    canonical q,p. The field rates are readbacks, not the CMC tangent.
    """
    if enabled is not True:
        raise ValueError("explicit detached F21 evaluation opt-in required")
    if type(grid) is not wall.LatticeNativeWallGrid or grid.clock != CLOCK or grid.n < 6:
        raise ValueError("requires the native W1-face wall grid")
    if type(stage_id) is not str or not stage_id.strip():
        raise ValueError("explicit stage identity required")
    vals = [_check(z, (), name) for z, name in
            ((medium, "medium"), (source_scale, "source scale"), (lambda_m, "lambda_m"))]
    medium, source_scale, lambda_m = (z.item() for z in vals)
    if not (medium > 0 and source_scale > 0):
        raise ValueError("positive medium and normalization required")
    y = {k: _check(getattr(geometry, k), (grid.n,), k) for k in _STAGE_FIELDS}
    a, b, X, Aa, K = (y[k] for k in _STAGE_FIELDS[:5])
    if min(np.min(a), np.min(b), np.min(X)) <= 0:
        raise ValueError("positive stage metric required")
    if np.any(y["beta"]) or np.any(y["B"]) or not np.all(K == K[0]):
        raise ValueError("CMC zero-shift manufactured state required")
    shape = np.shape(q)
    if len(shape) != 2 or shape[1] != 2 or shape[0] % grid.n or shape[0]//grid.n < 4:
        raise ValueError("need two fields on >=4 equal fine cells per coarse shell")
    q, p = _check(q, shape, "canonical q"), _check(p, shape, "canonical p")
    n = len(q)
    cuts = tuple(range(0, n+1, n//grid.n))
    f = np.arange(n+1)*float(grid.r_max)/n
    r = .5*(f[:-1]+f[1:])
    scalar = replace(grid, tensor_fields=None)
    unclocked = wall.bind(scalar, SimpleNamespace(**y))
    D_ = lambda x: unclocked.cell_derivative_fourth(x, parity=1)
    c, inv = _coef(scalar, a, b, X)
    actual_c = -0.5*D_(a)/a + D_(b)/b - D_(X)/X + 2./grid.centers
    # Constant unit X collides with a tensor only in the static flat
    # control. The intended W1 and W1b derivatives there are both zero,
    # but the W1 weighted contraction can leave one rounding bit.
    geometric_flat = all(np.all(v == 1.) for v in (a, b, X)) and not np.any(Aa)
    if any(np.array_equal(X, v) for v in (a, b, Aa)) and not geometric_flat:
        raise ValueError("conformal factor aliases a W1b tensor")
    ctol = 8*np.finfo(float).eps/scalar.dr if geometric_flat else 0.
    if np.max(abs(c-actual_c)) > ctol:
        raise ValueError("bound geometry roles disagree with staged W1/W1b reconstruction")
    c = actual_c
    L, T = _metric(scalar, a, b, X, r)
    Lf, Tf = _metric(scalar, a, b, X, f)
    E = _action_terms(f, r, q, p, np.ones(n), L, T, medium)
    # F6 rho+pr+2pt = (4*kin-2*pot)/N. At fixed canonical p,
    # kin/N = p²/(2*V), pot/N = V*U. No lagged lapse or other owner.
    trace_amount = 4.*E["kin"]-2.*E["pot"]
    project = lambda z: _scale_projected(scalar, cuts, f, a, b, X, z, source_scale)
    trace_source = project([("T", trace_amount, False)])["T"]
    Q = 1.5*Aa*Aa + K*K/3. + _KAPPA/2.*trace_source
    alpha, kdot = _lapse_map(scalar, c, inv, Q)
    g = SimpleNamespace(**y, alpha=alpha)
    bound = wall.bind(scalar, g)
    for deriv in ("cell_derivative_fourth", "cell_second_derivative_fourth"):
        if not np.array_equal(getattr(bound, deriv)(alpha, parity=1),
                              getattr(scalar, deriv)(alpha, parity=1)):
            raise ValueError("W1 lapse overlaps a tensor role")
    N = CubicSpline(np.r_[0., scalar.centers, scalar.r_max],
                    np.r_[(9.*alpha[0]-alpha[1])/8., alpha, 1.], bc_type="clamped")
    alpha_f = N(f)
    alpha_f[-1] = 1.

    def produce(centre_logs, face_logs):
        return prepare_field_stage(q, p, radius=scalar.r_max, lapse=N(r),
                                   radial_scale=L, angular_scale=T,
                                   face_lapse=alpha_f, face_radial_scale=Lf, face_angular_scale=Tf,
                                   coarse_face_indices=cuts, medium=medium,
                                   stage_id=stage_id, clock=CLOCK, metric_log_rates=centre_logs,
                                   face_metric_log_rates=face_logs, enabled=True, bond_momentum=True)

    def point(src):
        return project([("rho", src.density_load, False),
                        ("j", src.lowered_current, True),
                        ("pr", src.radial_stress_load, False),
                        ("pt", src.tangential_stress_load, False)])

    # Read F6's shared action and bond current at the solved lapse.
    # No second receipt or owner ledger: bind the one final F6 receipt
    # once the geometry-split clock tangent is known.
    Ev = _action_terms(f, r, q, p, N(r), L, T, medium)
    hop1, hop2 = Ev["hops"]
    current, _ = _bond_integrals(f, r, N(r), L, T, alpha_f, Lf, Tf,
                                 np.sum(hop1+hop2, axis=1))
    s = project([("rho", Ev["density"], False), ("j", current, True),
                 ("pr", Ev["radial"], False), ("pt", Ev["tangential"], False)])
    tr = s["rho"]+s["pr"]+2.*s["pt"]
    source_roundoff = 128*np.finfo(float).eps*np.max(abs(s["rho"])+abs(s["pr"])+2.*abs(s["pt"]))
    if np.max(abs(trace_source-tr)) > source_roundoff:
        raise ArithmeticError("CMC scalar trace differs from the bound F6 loads")
    S_Aa = -2.*_KAPPA/3.*alpha*(s["pr"]-s["pt"])
    S_Lambda = -lambda_m*_KAPPA*alpha*s["j"]/a
    S_K = _KAPPA/2.*alpha*tr
    l2 = native_primary_l2_rhs(bound, g)
    l3 = native_primary_l3_rhs(bound, g)
    lambda_l2 = native_lambda_l2_rhs(bound, g, lambda_m=lambda_m)
    lambda_l3 = native_lambda_l3_rhs(bound, g)
    # K_trace is a diagnostic split only. The separate source leg is
    # kept explicit; callers must not add it again to geometry_rate.
    split_l2 = {"Aa": l2["Aa"], "Lambda": lambda_l2, "K_trace": l2["K"]}
    split_l3 = {"Aa": l3["Aa"], "Lambda": lambda_l3, "K_trace": l3["K"]}
    rate = native_cmc_explicit_metric_rhs(bound, g)
    rate.update(Aa=l2["Aa"]+l3["Aa"]+S_Aa,
                Lambda=lambda_l2+lambda_l3+S_Lambda,
                K=np.full(grid.n, kdot), beta=np.zeros(grid.n), B=np.zeros(grid.n))

    # A directional derivative, not a finite step. Geometry split means
    # canonical q,p and medium are fixed in this CMC derivative.
    e = 1e-26j
    z = tuple(y[k]+e*rate[k] for k in ("a", "b", "X"))
    dz = lambda v: np.imag(v)/e.imag
    dL, dT = (dz(v)/base for v, base in zip(_metric(scalar, *z, r), (L, T), strict=True))
    dLf, dTf = (dz(v)/base for v, base in zip(_metric(scalar, *z, f), (Lf, Tf), strict=True))
    dcoarse_logV = .5*rate["a"]/a + rate["b"]/b - 3.*rate["X"]/X
    dA = -(4.*E["kin"]+2.*E["pot"])*(dL+2.*dT)
    dTrace = project([("T", dA, False)])["T"] - trace_source*dcoarse_logV
    dQ = 3.*Aa*rate["Aa"] + (2./3.)*K*kdot + _KAPPA/2.*dTrace
    dc, di = map(dz, _coef(scalar, *z))
    dN, raw = _lapse_map(scalar, c, inv, Q, (dc, di, dQ))
    w1terms = _W1*dN[-1:-5:-1]
    face_rate = float(np.sum(w1terms))
    if abs(face_rate) > 16.*np.finfo(float).eps*np.sum(abs(w1terms)):
        raise ArithmeticError("nonzero signed W1 wall lapse tangent")
    dN_interp = CubicSpline(np.r_[0., scalar.centers, scalar.r_max],
                            np.r_[(9.*dN[0]-dN[1])/8., dN, 0.], bc_type="clamped")
    dNf = dN_interp(f)
    dNf[-1] = 0.
    producer = produce(np.vstack([dN_interp(r)/N(r), dL, dT, np.zeros(n)]),
                       np.vstack([dNf/alpha_f, dLf, dTf]))
    actual = point(producer)
    if any(not np.array_equal(actual[k], s[k]) for k in s):
        raise ArithmeticError("F6 load changed while binding the same stage tangent")
    geom_trace = l2["K"] + l3["K"] + S_K
    a1 = scalar.cell_derivative_fourth(alpha, parity=1)
    a2 = scalar.cell_second_derivative_fourth(alpha, parity=1)
    cmc_check = -(a2+c*a1)*inv + Q*alpha - kdot
    d = _digest((q, p, *y.values(), alpha, dN),
                (_BASE, stage_id, CLOCK, scalar.r_max, scalar.dr, scalar.n,
                 medium, source_scale, lambda_m, producer.digest))
    return StageRHS(stage_id, d, producer, _readonly(actual),
                    _readonly({"q": producer.velocity, "p": producer.force}),
                    _readonly(rate), _readonly(split_l2), _readonly(split_l3),
                    _readonly({"Aa": S_Aa, "Lambda": S_Lambda, "K_trace": S_K}),
                    _frozen(alpha), _frozen(dN), float(kdot),
                    _frozen(geom_trace-kdot), _frozen(cmc_check), raw, face_rate,
                    producer.exact_discrete_traction_on_wall)


@dataclass(frozen=True, slots=True)
class SplitTrial:
    geometry: MappingProxyType
    q: np.ndarray
    p: np.ndarray
    stages: tuple
    field_clock_predictors: tuple
    wall_proper_dt: float
    wall_traction_readback: tuple
    wall_work: float = 0.
    owner_scope: str = "manufactured field only; frozen medium; fixed radius"
    qualified: bool = False
    accepted: bool = False


def _frozen_kick_operands(grid, g, n, light_limit):
    """Metric operands at the fine samples for one canonical field leg."""
    f = np.arange(n+1)*float(grid.r_max)/n
    r = .5*(f[1:]+f[:-1])
    L, T = _metric(grid, g.a, g.b, g.X, r)
    N = CubicSpline(np.r_[0., grid.centers, grid.r_max],
                    np.r_[(9*g.alpha[0]-g.alpha[1])/8, g.alpha, 1.],
                    bc_type="clamped")(r)
    if not np.isfinite(N).all() or np.any(N <= 0):
        raise ValueError("nonpositive interpolated kick lapse")
    if light_limit*np.max(N/L) > .5*np.min(np.diff(f)):
        raise ValueError("manufactured trial exceeds fine cell light-crossing limit")
    return f, r, N, L, T


def _fixed_metric_kdk(grid, g, q, p, dt, medium, light_limit):
    """One Hamiltonian KDK update using one supplied time-centred lapse."""
    f, r, N, L, T = _frozen_kick_operands(grid, g, len(q), light_limit)
    E0 = _action_terms(f, r, q, p, N, L, T, medium)
    ph = p + (.5*dt)*E0["force"]
    q1 = q + dt*(ph/E0["M"][:, None])
    E1 = _action_terms(f, r, q1, ph, N, L, T, medium)
    p1 = ph + (.5*dt)*E1["force"]
    if not (np.isfinite(q1).all() and np.isfinite(p1).all()):
        raise FloatingPointError("nonfinite manufactured field trial")
    return q1, p1


def coupled_trial(grid, geometry, q, p, dt, *, trial_id=None, medium=None,
                  source_scale=None, lambda_m=2., enabled=False):
    """Detached Strang trial, no acceptance, posting, or restart side effects.

    Disabled mode delegates directly to the unchanged native geometry-only
    stepper. Enabled mode uses one fixed-radius, field-only, frozen-medium
    manufactured chart. Its two field half-flows freeze their endpoint
    spatial metrics, with fresh midpoint lapse solves. Every consumed
    geometry operand gets a new F6 stage at the
    same midpoint canonical field data. No constraint projection occurs here.
    """
    from .native_geometry import native_pirk2_step

    if enabled is False:
        return native_pirk2_step(grid, geometry, dt, lambda_m=lambda_m)
    if enabled is not True:
        raise ValueError("explicit boolean trial opt-in required")
    if type(grid) is not wall.LatticeNativeWallGrid or grid.clock != CLOCK or grid.n < 6:
        raise ValueError("requires the native W1-face wall grid")
    if type(trial_id) is not str or not trial_id.strip():
        raise ValueError("explicit manufactured trial identity required")
    h, medium, source_scale = (_check(value, (), name).item()
        for value, name in ((dt, "dt"), (medium, "medium"), (source_scale, "source_scale")))
    if min(h, medium, source_scale) <= 0:
        raise ValueError("positive dt, medium and normalization required")
    shape = np.shape(q)
    if len(shape) != 2 or shape[1] != 2 or shape[0] % grid.n or shape[0]//grid.n < 4:
        raise ValueError("need two fields on >=4 equal fine cells per coarse shell")
    q, p = (_check(x, shape, k) for x, k in ((q, "q"), (p, "p")))
    scalar = replace(grid, tensor_fields=None)
    fields = (*_STAGE_FIELDS, "alpha")
    g0 = SimpleNamespace(**{k: _check(getattr(geometry, k), (grid.n,), k).copy()
                            for k in fields})
    if min(np.min(g0.a), np.min(g0.b), np.min(g0.X), np.min(g0.alpha)) <= 0:
        raise ValueError("positive starting metric and lapse required")
    if abs(_face(g0.alpha)-1.) > 4*np.finfo(float).eps or np.any(g0.beta) or np.any(g0.B):
        raise ValueError("W1 normalized, zero-shift starting geometry required")
    if not np.all(g0.K == g0.K[0]):
        raise ValueError("CMC starting trace required")

    receipts, predictors = [], []
    def fresh(tag, state, q_, p_, *, prediction=False):
        sid = f"{trial_id}:{tag}"
        s = evaluate_stage(scalar, state, q_, p_, stage_id=sid, medium=medium,
                           source_scale=source_scale, lambda_m=lambda_m, enabled=True)
        if s.stage_id != sid or s.producer.stage_id != sid or s.clock != CLOCK:
            raise ArithmeticError("stale F21 stage receipt")
        if any(s.digest == r.digest or s.producer.digest == r.producer.digest
                            for r in (*receipts, *predictors)):
            raise ArithmeticError("reused F21 stage receipt")
        (predictors if prediction else receipts).append(s)
        return s

    def update(state, **delta):
        return SimpleNamespace(**(vars(state) | delta))

    # CMC lapse is algebraic, not an explicit driver variable. Aa matter
    # lies in L3. Lambda's momentum source lies with L2. K uses solved
    # CMC Kdot in a trapezoid; no trace-residual addition.
    U=("a","b","X")
    aa2=lambda s:s.geometry_l2["Aa"]
    aa3=lambda s:s.geometry_l3["Aa"]+s.source_terms["Aa"]
    l2=lambda s:s.geometry_l2["Lambda"]+s.source_terms["Lambda"]
    l3=lambda s:s.geometry_l3["Lambda"]
    def field_leg(tag, state, qi, pi):
        # Midpoint Euler predictor is read-only. KDK restarts from the
        # original canonical inputs using the predicted W1 lapse.
        f,r,N,L,T=_frozen_kick_operands(scalar,state,len(qi),h)
        E=_action_terms(f,r,qi,pi,N,L,T,medium)
        qstar=qi+(.25*h)*E["velocity"]
        pstar=pi+(.25*h)*E["force"]
        mid=fresh(tag,state,qstar,pstar,prediction=True)
        state=update(state,alpha=mid.coarse_lapse)
        return _fixed_metric_kdk(scalar,state,qi,pi,.5*h,medium,h)

    qm,pm=field_leg("left-kick-predictor",g0,q,p)
    s0=fresh("pirk0",g0,qm,pm)
    u1=update(g0, **{k:getattr(g0,k)+h*s0.geometry_rate[k] for k in U})
    su=fresh("pirk1-metric",u1,qm,pm)
    v1=update(u1,Aa=g0.Aa+h*(.5*(aa2(s0)+aa2(su))+aa3(s0)),
              K=g0.K+h*s0.K_rate)
    sv=fresh("pirk1-primary",v1,qm,pm)
    g1=update(v1,Lambda=g0.Lambda+h*(.5*(l2(s0)+l2(sv))+l3(s0)))
    s1=fresh("pirk1",g1,qm,pm)
    u2=update(g1, **{k:getattr(g0,k)+.5*h*(s0.geometry_rate[k]+s1.geometry_rate[k]) for k in U})
    su2=fresh("pirk2-metric",u2,qm,pm)
    v2=update(u2,Aa=g0.Aa+.5*h*(aa2(s0)+aa2(su2)+aa3(s0)+aa3(s1)),
              K=g0.K+.5*h*(s0.K_rate+s1.K_rate))
    sv2=fresh("pirk2-primary",v2,qm,pm)
    g2=update(v2,Lambda=g0.Lambda+.5*h*(l2(s0)+l2(sv2)+l3(s0)+l3(s1)))
    end_metric=fresh("right-kick-metric",g2,qm,pm)
    g2=update(g2,alpha=end_metric.coarse_lapse)
    q2,p2=field_leg("right-kick-predictor",g2,qm,pm)
    # Carry an exact accepted-chart *candidate* lapse at the final field
    # bytes. The post-kick refresh is not applied retroactively to the kick.
    final=fresh("post-kick-readback",g2,q2,p2)
    g2=update(g2,alpha=final.coarse_lapse)
    return SplitTrial(_readonly(vars(g2)),_frozen(q2),_frozen(p2),
                      tuple(receipts),tuple(predictors),h,
                      (s0.wall_traction,final.wall_traction))
