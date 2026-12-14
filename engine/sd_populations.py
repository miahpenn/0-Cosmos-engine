"""Explicit homogeneous S/D opt-in, with all transitions disabled.

Nothing imports or registers this module from the existing engine path.
DOP853 remains caller-owned. A caller may form a guarded RHS with
Adapter.rhs and must commit only validated endpoints, keeping the last
accepted Checkpoint separately. This is not a campaign checkpoint format.
"""
from dataclasses import dataclass, fields, replace
from hashlib import sha256
from importlib.metadata import version
from math import exp, fsum, hypot, isfinite, sqrt
from pathlib import Path
import json

import numpy as np

from . import cosmos
from .model_constants import PHI_TODAY


class PopulationError(ValueError):
    """Malformed active state, restart, configuration or unsupported mode."""


class CoverageStop(PopulationError):
    """Held-family domain refusal; no inference of release or fallback."""

    def __init__(self, j, u, bounds, *, stage=None, bin_index=None, time=None):
        self.J, self.u, self.bounds = j, u, bounds
        self.stage, self.bin_index, self.time = stage, bin_index, time
        super().__init__(f"held lookup refused at J={j!r}, u={u!r}: {bounds}")


def _require(condition, message):
    if not condition:
        raise PopulationError(message)


def _number(value):
    _require(type(value) in (int, float, np.float64), "expected binary64 real scalar")
    try:
        value = float(value)
    except OverflowError as exc:
        raise PopulationError("scalar outside binary64 range") from exc
    _require(isfinite(value), "nonfinite scalar")
    return value


def _medium(phi, beta):
    try:
        u = exp(-2 * beta * phi)
    except OverflowError as exc:
        raise PopulationError("medium coordinate overflow") from exc
    _require(isfinite(u) and u > 0, "medium coordinate must be finite and positive")
    return u


# Source SHA-256, in evaluator/data order: old law, knots, JOIN1 law, right edge.
# d097fb713065f4243487332018aa3d69f305be5737176052d5f96e0c2fc49a8c
# 7fdabad29cee460a7435a654c5bb13e78801cf19bc44704181fc17f72e2a513a
# 90fb1e52173a855e41a44b7585e8b47be9e6ff35057065e433ea75d07158453c
# 37eb4c3121d4d628c43e08d858f08cd72e085cc379334b179d06cc08c4c25f79
_SLICES = (
    (  # u = 0.98
        (75.43046325944744, 150.2261929868697, 1.9295, 2.5766557721198485e-05),
        (78.04230509729055, 155.25224905464552, 1.9195, 6.924669124773598e-05),
        (81.18341777937893, 161.26548438743808, 1.9095, 0.00015237239025238665),
        (84.81436133076716, 168.18013928949802, 1.8995, 0.0002884813602192433),
        (88.931830325033, 175.9801078692387, 1.8895, 0.0004831600635138035),
        (93.55538328120407, 184.69248061791794, 1.8795, 0.0007263388590243803),
        (98.72138411759661, 194.37527797219886, 1.8695, 0.0009862490927770395),
    ),
    (  # u = 1.0
        (79.12760761101036, 158.5167951896781, 1.9295, 0.00010658586861193532),
        (82.42043398958826, 164.85340598850334, 1.9195, 0.00021775224951824137),
        (86.18481202451353, 172.05979749635537, 1.9095, 0.0003885836928374784),
        (90.42731203321492, 180.13900872179954, 1.8995, 0.0006202710905369176),
        (95.17338480056812, 189.12966012964907, 1.8895, 0.0008973000047750756),
        (100.46315300302611, 199.09727399960343, 1.8795, 0.001180402514477941),
        (106.3498483275115, 210.13076560126714, 1.8695, 0.0014039169609200003),
    ),
    (  # u = 1.02
        (83.65972790457793, 168.46562336652892, 1.9295, 0.0002990468951811822),
        (87.5459234203374, 175.94405284093676, 1.9195, 0.0005093136661602916),
        (91.904668648533, 184.28817648997128, 1.9095, 0.0007818040475806102),
        (96.76579623180146, 193.5453318707593, 1.8995, 0.0010911029432989524),
        (102.1722904461967, 203.7868934728194, 1.8895, 0.0013883348909246548),
        (108.17952564419303, 215.1063225492244, 1.8795, 0.0016020156765132129),
        (114.85596576428846, 227.61998342972774, 1.8695, 0.0016461238430359917),
    ),
)
_RIGHT = ((182.03334593520498, 1.9194725312923477, 65.77627671240464, 0.0007172593449114704), (182.12931304995124, 1.9193593176747503, 65.80919462143243, 0.0007205324719722472))

_J_MIN = max(s[0][0] for s in _SLICES)
_J_MAX = min(s[-1][0] for s in _SLICES)
_CELL_J = (90.38, 90.43)
_SEAM = 1.02
_U_MAX = 1.03


def _old_family(j, u):
    # Keep operation order of the pinned three-slice evaluator.
    z = (u - 1) * 50
    E = w = P = Eu = 0.
    for pts, h, dh in zip(_SLICES, (z * (z - 1) / 2, 1 - z*z, z * (z + 1) / 2),
                          (z - .5, -2 * z, z + .5), strict=True):
        left, right = next((l, r) for l, r in zip(pts, pts[1:]) if l[0] <= j <= r[0])
        jl, el, wl, pl = left
        jr, er, wr, pr = right
        d = jr - jl
        t = (j - jl) / d
        slope = (er - el) / d
        b = 3 * slope - 2 * wl - wr
        c = wl + wr - 2 * slope
        energy = el + d*t*(wl + t*(b + t*c))
        E += h*energy
        Eu += 50*dh*energy
        w += h*(wl + t*(2*b + 3*t*c))
        P += h*(pl + t*(pr - pl))
    return E, w, Eu, P


def _basis(x):
    return ((1-x*x*(3-2*x), x*(1-x)**2, x*x*(3-2*x), x*x*(x-1)),
            (6*x*(x-1), 1-4*x+3*x*x, 6*x*(1-x), 3*x*x-2*x))


def _dot(a, b):
    return sum(i*j for i, j in zip(a, b, strict=True))


def _join_family(j, u):
    a, b = _RIGHT
    j_lo, j_hi = _CELL_J
    d = j_hi-j_lo
    s = (j-j_lo)/d
    h, g = _basis(s)
    v = (a[0], d*a[1], b[0], d*b[1])
    right, wr = _dot(h, v), _dot(g, v)/d
    er, pr = a[2]+s*(b[2]-a[2]), a[3]+s*(b[3]-a[3])
    E, w, eu, P = _old_family(j, _SEAM)
    z = (_SEAM-1)*50
    wu = 50*_dot((z-.5, -2*z, z+.5), [_old_family(j, x)[1] for x in (.98, 1., _SEAM)])
    D = _U_MAX-_SEAM
    t = (u-_SEAM)/D
    h, g = _basis(t)
    V = (E, D*eu, right, D*er)
    W = (w, D*wu, wr, D*(b[2]-a[2])/d)
    return _dot(h, V), _dot(h, W), _dot(g, V)/D, P+t*(pr-P)


def family(j, u):
    """The bounded original branch and JOIN1 cell. Returns E, E_J, E_u, P.

    E_u is taken at fixed J from the same energy interpolant. P is an
    archival readout only. The seam matches first derivatives, not curvature.
    """
    j, u = _number(j), _number(u)
    j_bounds = (_J_MIN, _J_MAX) if u <= _SEAM else _CELL_J
    violated = tuple((name, lo, hi)
                     for name, value, (lo, hi) in
                     (("u", u, (.98, _U_MAX)), ("J", j, j_bounds))
                     if not lo <= value <= hi)
    if violated:
        raise CoverageStop(j, u, violated)
    result = (_old_family if u <= _SEAM else _join_family)(j, u)
    _require(all(map(isfinite, result)) and min(result[0], result[1], result[3]) > 0,
             "invalid held-family result")
    return result


@dataclass(frozen=True)
class Held:
    weight: float
    J: float


@dataclass(frozen=True)
class Cohort:
    weight: float
    q: float = 0.


@dataclass(frozen=True)
class State:
    background: tuple  # a, H, phi, Pi, baryons, radiation, shear
    held: tuple[Held, ...] = ()
    free_s: tuple[Cohort, ...] = ()
    cold_d: tuple[Cohort, ...] = ()
    hot_d: tuple[Cohort, ...] = ()


@dataclass(frozen=True)
class Moment:
    rho: float
    pressure: float
    charge: float


@dataclass(frozen=True)
class Stage:
    rhs: tuple
    rho: float
    pressure: float
    sectors: tuple[tuple[str, Moment], ...]
    medium_work: tuple[tuple[str, float], ...]
    scalar_credit: float


def _background(values):
    _require(type(values) is tuple and len(values) == 7, "expected seven background slots")
    values = tuple(map(_number, values))
    _require(values[0] > 0 and min(values[4:]) >= 0, "invalid background")
    return values


def _bins(values, cls, cold=False):
    _require(type(values) is tuple, "populations must be ordered tuples")
    for value in values:
        _require(type(value) is cls, "population type mismatch")
        weight = _number(value.weight)
        if cls is Held:
            _require(weight > 0 and _number(value.J) > 0, "invalid held weight or action")
        else:
            q = _number(value.q)
            _require(weight >= 0 and q >= 0 and (not cold or q == 0), "invalid cohort")


def _moments(group, a, volume, mass2, beta):
    mass = sqrt(mass2)
    rows = []
    for cohort in group:
        k = float(cohort.q)/a
        energy = hypot(mass, k)
        rho = float(cohort.weight)/volume*energy
        rows.append((rho, rho*(k/energy)**2/3, beta*rho*(mass/energy)**2))
    return Moment(*(fsum(row[i] for row in rows) for i in range(3)))


def _canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def _digest(value):
    return sha256(_canonical(value)).hexdigest()


def _keys(obj, *keys):
    _require(type(obj) is dict and set(obj) == set(keys), "wrong checkpoint fields")
    return obj


def _unique(items):
    out = {}
    for key, value in items:
        _require(key not in out, "duplicate checkpoint key")
        out[key] = value
    return out


def _parameter_data(params):
    _require(type(params) is cosmos.CosmosParams, "expected CosmosParams")
    out = {}
    for f in sorted(fields(params), key=lambda f: f.name):
        value = getattr(params, f.name)
        if f.name == "coupled_floor":
            _require(type(value) is bool, "coupled_floor must be boolean")
            out[f.name] = ("bool", value)
        elif value is None and f.name == "f_D":
            out[f.name] = ("null", None)
        else:
            out[f.name] = ("binary64", _number(value).hex())
    return out


@dataclass(frozen=True)
class SolverSpec:
    """DOP853 settings carried by the caller and bound to active restarts."""
    rtol: float
    atol: float
    max_step: float
    first_step: float | None = None

    def options(self):
        """Return validated kwargs for the public SciPy DOP853 constructor."""
        rtol, atol, max_step = map(_number, (self.rtol, self.atol, self.max_step))
        first = None if self.first_step is None else _number(self.first_step)
        _require(min(rtol, atol, max_step) > 0 and (first is None or 0 < first <= max_step),
                 "invalid DOP853 settings")
        return dict(rtol=rtol, atol=atol, max_step=max_step, first_step=first)

    def identity(self):
        return dict(method="DOP853", scipy=version("scipy"),
                    **{k: None if v is None else v.hex() for k, v in self.options().items()})


@dataclass(frozen=True)
class Checkpoint:
    """Accepted state bound to the adapter configuration that accepted it."""
    time: float
    steps: int
    state: State
    binding: bytes


@dataclass(frozen=True)
class Adapter:
    """Default off. For an active lane, opt in and supply a SolverSpec."""
    params: cosmos.CosmosParams = cosmos.CosmosParams()
    enabled: bool = False
    solver: SolverSpec | None = None
    family_version: str = "join1"

    def __post_init__(self):
        _require(type(self.enabled) is bool, "explicit boolean mode required")
        _require(type(self.family_version) is str and self.family_version in ("join1", "node"),
                 "unknown held family")
        if self.enabled:
            _parameter_data(self.params)
            _require(self.params.f_D is None and self.params.beta == self.params.beta_D,
                     "resolved lane requires the production moving split")
            _require(type(self.solver) is SolverSpec, "active mode requires solver settings")
            self.solver.identity()
        else:
            _require(self.solver is None and self.family_version == "join1",
                     "inactive mode does not accept active settings")

    def _family(self, J, u):
        if self.family_version == "node":
            from .sd_held_node import family as node_family
            return node_family(J, u)
        return family(J, u)

    def _active(self, state):
        _require(self.enabled and type(state) is State, "active state requires explicit opt-in")
        values = _background(state.background)
        _bins(state.held, Held)
        _bins(state.free_s, Cohort, cold=True)
        _bins(state.cold_d, Cohort, cold=True)
        _bins(state.hot_d, Cohort)
        return values

    def evaluate(self, state, *, stage="rhs", time=None):
        if not self.enabled:
            _require(type(state) not in (State, Checkpoint), "cannot use active record as legacy")
            return cosmos.cosmos_rhs(state, self.params)
        a, H, phi, pi, baryons, radiation, shear = self._active(state)
        beta = _number(self.params.beta_D)
        u = _medium(phi, beta)
        try:
            volume = _number(a**3)
        except OverflowError as exc:
            raise PopulationError("invalid scale-factor volume") from exc
        _require(volume > 0, "invalid scale-factor volume")
        ms2, md2 = _number(1+3*u), _number(2*u)
        held_density, held_charge = [], []
        for i, held in enumerate(state.held):
            try:
                energy, _, eu, _ = self._family(held.J, u)
            except CoverageStop as exc:
                raise CoverageStop(exc.J, exc.u, exc.bounds, stage=stage,
                                   bin_index=i, time=time) from exc
            n = float(held.weight)/volume
            held_density.append(n*energy)
            held_charge.append(n*2*beta*u*eu)
        sectors = (
            ("held", Moment(fsum(held_density), 0., fsum(held_charge))),
            ("free_s", _moments(state.free_s, a, volume, ms2, beta*3*u/ms2)),
            ("cold_d", _moments(state.cold_d, a, volume, md2, beta)),
            ("hot_d", _moments(state.hot_d, a, volume, md2, beta)),
        )
        potential = cosmos.potential(phi, self.params)
        rho = fsum((.5*pi*pi, potential, baryons, radiation, shear, *(m.rho for _, m in sectors)))
        pressure = fsum((.5*pi*pi, -potential, radiation/3, shear,
                         *(m.pressure for _, m in sectors)))
        charge = fsum(m.charge for _, m in sectors)
        values = (H*a, -.5*(rho+pressure), pi,
                  -3*H*pi-cosmos.dV_dphi(phi, self.params)+charge,
                  -3*H*baryons, -4*H*radiation, -6*H*shear)
        medium_work = tuple((name, -pi*m.charge) for name, m in sectors)
        scalar_credit = pi*charge
        _require(all(isfinite(x) for x in (*values, rho, pressure, charge, scalar_credit,
                                           *(work for _, work in medium_work))),
                 "nonfinite active RHS or budget")
        return Stage(values, rho, pressure, sectors, medium_work, scalar_credit)

    def initialize(self, legacy, *, held_share, J=None):
        """Replace the matched legacy matter once, at the same initial energy."""
        _require(self.enabled and len(legacy) == 9, "expected active nine-slot initialization")
        a, H, phi, pi, dm, b, r, z, s = tuple(map(_number, legacy))
        share = _number(held_share)
        _require(0 <= share <= 1 and min(dm, s) >= 0, "invalid initial composition")
        _background((a, H, phi, pi, b, r, z))
        beta = _number(self.params.beta_D)
        u, u_today = _medium(phi, beta), _medium(PHI_TODAY, beta)
        dr = self.params.dr_share_today
        s_ratio = (1-dr)*sqrt((1+3*u)/(1+3*u_today))
        d_ratio = dr*sqrt(u/u_today)
        total = dm+s
        density_s, density_d = total*s_ratio/(s_ratio+d_ratio), total*d_ratio/(s_ratio+d_ratio)
        _require(abs(dm-cosmos.coupled_fraction(phi, self.params)*total) <= 1e-18+1e-12*abs(dm),
                 "legacy slots do not match the production composition")
        volume = a**3
        held = ()
        if share and density_s:
            j = _number(J)
            _require(j > 0, "invalid held action")
            try:
                energy, _, _, _ = self._family(j, u)
            except CoverageStop as exc:
                raise CoverageStop(exc.J, exc.u, exc.bounds, stage="initialize", bin_index=0) from exc
            held = (Held(volume*density_s*share/energy, j),)
        else:
            _require(J is None, "unused held action")
        free_s = (Cohort(volume*density_s*(1-share)/sqrt(1+3*u)),) if share < 1 else ()
        cold_d = (Cohort(volume*density_d/sqrt(2*u)),)
        state = State((a, H, phi, pi, b, r, z), held, free_s, cold_d)
        self.evaluate(state, stage="initialize")
        return state

    def rhs(self, population):
        """Return a SciPy-style RHS. Only background slots are integrated."""
        self.evaluate(population, stage="integrator_start")

        def evaluate_trial(time, background):
            trial = replace(population, background=tuple(background))
            return self.evaluate(trial, stage="rhs_trial", time=_number(time)).rhs

        return evaluate_trial

    def checkpoint(self, time, steps, state, *, stage="endpoint"):
        """Accept this state under this adapter, or explicitly start a new segment.

        Reusing a state under different settings requires a deliberate call
        here. Encoding or decoding an existing checkpoint cannot rebind it.
        """
        time = _number(time)
        _require(type(steps) is int and steps >= 0, "invalid accepted step count")
        bg = self._active(state)
        normalized = State(bg, tuple(Held(_number(h.weight), _number(h.J)) for h in state.held),
                           *(tuple(Cohort(_number(c.weight), _number(c.q)) for c in group)
                             for group in (state.free_s, state.cold_d, state.hot_d)))
        self.evaluate(normalized, stage=stage, time=time)
        return Checkpoint(time, steps, normalized, _canonical(self._binding()))

    def _binding(self):
        _require(self.enabled, "active checkpoint requires opt-in")
        binding = dict(schema="sd-populations/1", mode="resolved-transitions-off",
                    params_sha256=_digest(_parameter_data(self.params)),
                    family_data_sha256=_digest((_SLICES, _RIGHT)),
                    adapter_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                    solver=self.solver.identity())
        if self.family_version == "node":
            from .sd_held_node import identity
            binding["family_version"] = "node"
            binding["node_table_sha256"] = identity()
        return binding

    def encode(self, checkpoint):
        _require(type(checkpoint) is Checkpoint, "expected active checkpoint")
        # Check the captured identity before any state validation under this
        # encoder. A valid state alone cannot prove which adapter accepted it.
        _require(type(checkpoint.binding) is bytes
                 and checkpoint.binding == _canonical(self._binding()),
                 "checkpoint encoder binding mismatch")
        c = self.checkpoint(checkpoint.time, checkpoint.steps, checkpoint.state)
        _require(checkpoint.binding == c.binding, "checkpoint encoder binding mismatch")
        s = c.state
        body = dict(binding=json.loads(checkpoint.binding), time=c.time, steps=c.steps,
                    background=s.background, held=[(h.weight, h.J) for h in s.held],
                    **{name: [(x.weight, x.q) for x in getattr(s, name)]
                       for name in ("free_s", "cold_d", "hot_d")})
        return _canonical(dict(body=body, sha256=_digest(body))) + b"\n"

    def decode(self, raw):
        try:
            envelope = json.loads(raw, object_pairs_hook=_unique)
            e = _keys(envelope, "body", "sha256")
            b = _keys(e["body"], "binding", "time", "steps", "background",
                      "held", "free_s", "cold_d", "hot_d")
            _require(e["sha256"] == _digest(b), "checkpoint checksum mismatch")
        except (TypeError, ValueError) as exc:
            if isinstance(exc, PopulationError):
                raise
            raise PopulationError("invalid checkpoint encoding") from exc
        _require(b["binding"] == self._binding(), "active checkpoint binding mismatch")
        _require(type(b["background"]) is list, "invalid encoded background")

        def unpack(name, cls):
            group = b[name]
            _require(type(group) is list and all(type(row) is list and len(row) == 2
                                                 for row in group), "malformed population rows")
            return tuple(cls(*map(_number, row)) for row in group)

        state = State(tuple(b["background"]), unpack("held", Held),
                      *(unpack(name, Cohort) for name in ("free_s", "cold_d", "hot_d")))
        return self.checkpoint(b["time"], b["steps"], state, stage="restore")
