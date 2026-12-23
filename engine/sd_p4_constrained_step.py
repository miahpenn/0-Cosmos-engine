"""F23 constrained step: carry the matter and one wall number, solve the geometry again on every stage. Detached, off by default.

Chart: ds^2 = -N^2 dt^2 + X^-2 ((dr + B dt)^2 + r^2 dOmega^2), B = r f, r in [0, 12]. t is wall proper time: N = 1 and B = 0 at r = 12.
Carried: q (S, D at the shell centres), p (canonical, p = M a on the action's own basis, extensive) and x_w = X(12) - 1.
Solved on each stage from that stage's q, p, x_w, by the operator judged in F23-CB2 (sd_p4_weak_shift, files unchanged):
X, A, K, N, Kdot from the point rows H, M, X(12) = X_w, X'(12) = 0, CMC lapse, N(12) = 1; then the shift from the weak momentum row.
Moves: dq, dp by the action's own evaluate() with this stage's N, X and shift; dX_w = X_w (K/3 - A_w/2).

The solve keeps X'(12) = 0. The motion keeps it only up to -X_w/2 (j_w + R_M - 3 delta_w/12), with R_M = A' + 3A/r - j and delta = A - (2/3) r f'/N
at the wall. In the continuum that is zero when no current crosses the wall. Here it isn't exactly zero, so every stage reads it and reports it (`wall`).
The basis gives the field zero slope at the wall whatever its shells hold, so matter that leans there would be bent straight without a word: the kink that
failed the first F23 run. No fit through the last shells can settle that either (Finch: it can see a slope that isn't there, and miss one that is). So the
true slope of a start comes with a receipt bound to its exact samples. Without one the start is unqualified, and only made-up scopes may run it.
Every stage records the fits, as a diagnostic.

Field only, fixed medium, no packets, no uniform background, reflecting wall. This is not F21 (sd_p4_coupled_step.py: zero shift, free evolution)
and it does not use, change or inherit anything from it or from F22. No registered, installed or live entry route.
"""
from dataclasses import dataclass, replace
import hashlib
import json
import os
from pathlib import Path
from types import MappingProxyType

import numpy as np
from scipy.interpolate import CubicSpline

from . import atomic_io
from .sd_p4_weak_shift import geometry_solver as solver, wall_solved
from .sd_p4_weak_shift.action import Action, basis, shift_basis
from .sd_p4_weak_shift.scaling_proposal import scaled_candidate
from .sd_p4_weak_shift.shift_proposal import candidate
from .sd_p4_weak_shift.wall_ops import closed
from .sd_p4_weak_shift.wall_ops5 import closed5

R = 12.
SCHEMA = "p4-f23-constrained-step-1"
CLOCK = "wall-proper"
# The first six are the limits the CB2 producer applied to its solves; shift and velocity are this file's. Judged on the returned stage, with its sources formed again there.
LIMITS = MappingProxyType(dict(H=1e-12, M=1e-13, Xface=1e-14, cmc=1e-12, Nface=1e-14, step=1e-10, shift=1e-12, velocity=1e-12))
# Largest frequency of the field basis is 3.189 / shell width, 3.191 on the solved wall; classical fourth order is stable to 2.8284 of it, so to 0.887 shells a step.
REACH = .75
CHART = "isotropic, r in [0, 12], shells at (i + 1/2) 12/n"
SLOPE = 1e-6                    # the CB2 input gate's cap on the start's true slope at the wall. It is judged on a receipt, never on a fit
# The operator's last two rows. "degree 4" is what CB2, N1 and F20 ran on, and the default. "degree 5" is wall_ops5: only when asked for by name, and none of their verdicts cover it.
# "solved wall" is wall_solved: the equations hold on the wall itself, A is its own integral, and the matter's basis fits a round wall. By name only, and none of them cover it either.
SOLVED = "solved wall"
WALLS = MappingProxyType({"degree 4": closed, "degree 5": closed5, SOLVED: wall_solved.closure})
# Its solve has no face rows: the two borders are H and the lapse equation on the wall. Aintegral is A against its own integral. It is not the momentum constraint: that is read by
# differences, on its own, as M_raw in the stage's wall record.
SOLVED_LIMITS = MappingProxyType(dict(H=1e-12, Aintegral=1e-13, Hwall=1e-12, cmc=1e-12, Cwall=1e-12, step=1e-10, shift=1e-12, velocity=1e-12))
ROWS = 256                      # the standard number of rows for now (Jeremiah, Dec 23 2026). The least the solved wall will take outside made-up scopes; the older walls keep what they ran with
MADE_UP = "made up"             # a scope that begins so may run without a receipt, and stays unqualified
PINS = MappingProxyType({
    "action.py": "557e35da901e28f103142c5a19e4f05a2f87236438d86aa5156443392ab1d113",
    "geometry_solver.py": "b8605b4c02407d05bf815a96415e747f09aeac1a1b03274d99d2387aa9d8734c",
    "scaling_proposal.py": "eeab43269bbb457fd67a88e9d69f6654fce11e133273a02431e88fc2df50e568",
    "shift_proposal.py": "01466caff829739ddebcf86a81fa070222feef2177859b82e6c590e6dd123ed3"})


class Refused(ValueError):
    """Nothing was changed. The previous state and checkpoint stand."""


def _need(ok, why):
    if not ok:
        raise Refused(why)


def _sha(b):
    return hashlib.sha256(b).hexdigest()


def _canon(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def _fix(a, shape, name):
    _need(isinstance(a, np.ndarray) and a.dtype == np.float64 and a.shape == shape and np.isfinite(a).all(), f"{name}: finite float64 {shape}")
    a = np.array(a, order="C")
    a.setflags(write=False)
    return a


def operator_sha():
    """What is on disk now, for the record and for the restart identity."""
    here = Path(__file__).resolve().parent
    out = {k: _sha((here / "sd_p4_weak_shift" / k).read_bytes()) for k in (*PINS, "wall_ops.py", "wall_ops5.py", "wall_solved.py")}
    _need(all(out[k] == v for k, v in PINS.items()), "the operator is not the one CB2 judged")
    out["sd_p4_constrained_step.py"] = _sha(Path(__file__).read_bytes())
    return out


def operator_digest():
    return _sha(_canon(operator_sha()))


# ---------- the start's true slope at the wall
def samples_sha(q, velocity):
    return _sha(b"q, velocity\0" + np.ascontiguousarray(q, "<f8").tobytes() + np.ascontiguousarray(velocity, "<f8").tobytes())


@dataclass(frozen=True, slots=True)
class SlopeReceipt:
    """d/dr at r = 12 of the function the samples were taken from, for q and the velocity, S and D: four closed intervals. Made from that function, not from the shells."""
    samples: str                # samples_sha of the exact arrays
    chart: str
    operator: str               # operator_digest of the code it is meant for
    slopes: tuple               # ((lo, hi) for q_S, q_D, v_S, v_D)
    source: str                 # sha256 of what defines the function
    method: str
    made_by: str
    checked_by: str

    def sha(self):
        return _sha(_canon([self.samples, self.chart, self.operator, [[float(a).hex(), float(b).hex()] for a, b in self.slopes], self.source, self.method, self.made_by, self.checked_by]))

    def judge(self, q, velocity):
        _need(all(type(x) is str and x.strip() for x in (self.method, self.made_by, self.checked_by)) and self.made_by != self.checked_by, "receipt: made by one, checked by another")
        _need(type(self.source) is str and len(self.source) == 64, "receipt: what defines the function")
        _need(self.samples == samples_sha(q, velocity) and self.chart == CHART and self.operator == operator_digest(), "receipt: other samples, chart or code")
        _need(type(self.slopes) is tuple and len(self.slopes) == 4 and all(len(i) == 2 and np.isfinite(i).all() and i[0] <= i[1] for i in self.slopes), "receipt: four intervals")
        _need(not any(a > SLOPE or b < -SLOPE for a, b in self.slopes), "the start is not flat at the wall")
        _need(all(-SLOPE <= a and b <= SLOPE for a, b in self.slopes), "unresolved: the slope interval straddles the limit")
        return self.sha()


# ---------- settings and state
@dataclass(frozen=True, slots=True)
class Settings:
    m: int                      # geometry rows
    n: int                      # matter shells
    dt: float
    unit: float                 # coupling: kappa times the source scale
    medium: float               # fixed
    beta: float
    scope: str                  # what this run is allowed to be, in words. Goes into the identity
    wall: str = "degree 4"      # which of WALLS. Goes into the identity

    def check(self):
        _need(type(self.m) is int and type(self.n) is int and self.m >= 8 and self.n % self.m == 0 and self.n // self.m >= 4, "rows and shells")
        _need(all(type(x) is float and np.isfinite(x) for x in (self.dt, self.unit, self.medium, self.beta)) and min(self.dt, self.unit, self.medium) > 0, "numbers")
        _need(type(self.scope) is str and self.scope.strip(), "scope")
        _need(type(self.wall) is str and self.wall in WALLS, "a wall operator by its name")
        _need(self.wall != SOLVED or self.m >= ROWS or self.scope.startswith(MADE_UP), f"the solved wall takes {ROWS} rows or more outside made-up scopes")
        # its basis would bend a start to q''' + 2 q''/R = 0 at the wall without a word, and a SlopeReceipt says nothing about that
        _need(self.wall != SOLVED or self.scope.startswith(MADE_UP), "the solved wall is for made-up scopes only, until a receipt vouches for q''' + 2 q''/R = 0 at the wall as well as the slope")
        return self

    def identity(self):
        self.check()
        return _sha(_canon(dict(schema=SCHEMA, clock=CLOCK, m=self.m, n=self.n, dt=self.dt.hex(), unit=self.unit.hex(), medium=self.medium.hex(),
                                beta=self.beta.hex(), scope=self.scope, wall=self.wall, operator=operator_sha())))


@dataclass(frozen=True, slots=True)
class State:
    identity: str
    index: int
    tau: float
    q: np.ndarray
    p: np.ndarray
    x_w: float
    warm: np.ndarray            # where the next solve starts: carried so that a restart repeats the same arithmetic
    head: str                   # hash chain over the accepted steps
    receipt: str                # sha of the start's slope receipt, or "" for an unqualified made-up start

    def sha(self):
        return _sha(_canon([self.identity, self.index, self.tau.hex(), self.x_w.hex(), self.head, self.receipt]) + self.q.tobytes() + self.p.tobytes() + self.warm.tobytes())


@dataclass(frozen=True, slots=True)
class Frontier:
    identity: str
    index: int
    state_sha: str
    head: str


def frontier(state):
    return Frontier(state.identity, state.index, state.sha(), state.head)


@dataclass(frozen=True, slots=True)
class Stage:
    tag: str
    inputs_sha: str             # of the q, p, x_w it was solved from
    x: np.ndarray               # X - 1
    N1: np.ndarray              # N - 1
    A: np.ndarray
    K: float
    Kdot: float
    b: np.ndarray
    shell_X: np.ndarray
    shell_N: np.ndarray
    source: np.ndarray          # rho, j, p_r, p_t at the rows, times the coupling
    residual: MappingProxyType  # on this returned stage
    dq: np.ndarray
    dp: np.ndarray
    dx_w: float
    Xdot: np.ndarray            # the independent rates of X and A in the same chart. The solve does not use them
    Adot: np.ndarray
    wall: MappingProxyType
    warm: np.ndarray

    def sha(self):
        """Everything the stage holds, by name: also the residuals it was judged on, the wall traces, and the rates the drift is made from."""
        h = hashlib.sha256()
        for name in self.__slots__:
            v = getattr(self, name)
            h.update(name.encode() + b"\0" + (v.tobytes() if isinstance(v, np.ndarray) else _canon({k: float(x).hex() for k, x in v.items()} if isinstance(v, MappingProxyType)
                                                                                                 else v.hex() if isinstance(v, float) else v)) + b"\0")
        return h.hexdigest()


def inputs_sha(q, p, x_w):
    return _sha(q.tobytes() + p.tobytes() + float(x_w).hex().encode())


# ---------- the wall
def lean(y):
    """Diagnostic only: d/dr at r = 12 of each column, by the polynomial through its last six shells. It proves nothing either way."""
    n = len(y)
    x = (np.arange(n - 6, n) + .5) - n
    return np.linalg.inv(np.vander(x, 6, increasing=True))[1] / (R / n) @ y[-6:]


def wall_defect(X_w, j, R_M, delta):
    """The rate at which the motion bends X'(12) away from the zero the solve asks for, where X' = N' = 0 (Finch, Dec 22 2026)."""
    return -X_w / 2 * (j + R_M - 3 * delta / R)


def no_current(j):
    """On its own, never through the sum above: a current and a shift mismatch can cancel in it."""
    _need(j == 0., "a current at the wall: the wall law and the solve would disagree")


# ---------- one stage
_grids = {}


def _grid(m, n, wall):
    if (m, n, wall) not in _grids:
        r = (np.arange(m) + .5) * R / m
        z = r[-6:] - R                                      # six rows, no assumption about the slope at the wall
        V = np.linalg.inv(np.vander(z / (R / m), 6, increasing=True))
        ops, on = WALLS[wall](m), wall == SOLVED
        field = wall_solved.basis if on else basis
        if on:
            ops, closure = (ops["D1"], ops["D2"], ops["DA"], None), ops
        _grids[m, n, wall] = dict(r=r, ops=ops, solved=closure if on else None, action=wall_solved.WallAction if on else Action, P=field(n, R, r), Pw=field(n, R, np.array([R])), F=shift_basis(m, R, r), Fw=shift_basis(m, R, np.array([R])),
                            value=V[0], slope=V[1] / (R / m))
    return _grids[m, n, wall]


def to_shells(d, n, wall):
    """The operator's own spline (geometry_solver.fine) with its value at the wall given. With wall = 0 it is that function."""
    m = len(d)
    r = (np.arange(m) + .5) * R / m
    return CubicSpline(np.r_[0., r, R], np.r_[(9 * d[0] - d[1]) / 8, d, wall], bc_type="clamped")((np.arange(n) + .5) * R / n)


def solve_stage(s, q, p, x_w, warm, tag, *, background=None):
    """Everything on one stage from one (q, p, x_w). `background` is for the static comparison with CB2 only; the step never passes it."""
    if s.wall == SOLVED:                                    # callers may come here directly: its refusals hold here too
        s.check()
    m, n = s.m, s.n
    g = _grid(m, n, s.wall)
    D1, D2, DA, face = g["ops"]
    on, act, limits = g["solved"], g["action"], SOLVED_LIMITS if g["solved"] else LIMITS
    _need(not on or background is None, "the static comparison is with CB2, not with the solved wall")
    r = g["r"]
    mu = np.full(n, s.medium)
    zero = np.zeros(m)
    bg = np.zeros((5, 1)) if background is None else background

    def sources(z):
        x, _, _, n1, _ = solver.split(z)
        xf, nf = 1 + to_shells(x, n, x_w), 1 + to_shells(n1, n, 0.)
        _need(min(xf.min(), nf.min(), (1 + x).min(), (1 + n1).min()) > 0 and np.isfinite(z).all(), "X and N have to stay positive")
        t = act(R, nf, 1 / xf, 1 / xf, mu, zero, s.beta, order=16)
        # on the solved wall: the sources at r = 12 as well, and the integral that gives A
        more = (s.unit * t.point(q, p, np.array([R]), np.array([1 / (1 + x_w)]), np.array([s.medium]))[:, 0], s.unit * t.moment(q, p, m)) if on else None
        return bg + s.unit * t.point(q, p, r, 1 / (1 + x), np.full(m, s.medium)), t, xf, nf, more

    def rows(z, src, more):
        if on:
            return wall_solved.equations(z, src, *more, on, x_w)
        e = solver.equations(z, src, g["ops"])
        e[2 * m] -= x_w
        return e

    z, last = wall_solved.first(warm, on, x_w) if on else np.array(warm), np.inf
    for _ in range(25):
        src, *_, more = sources(z)
        d = np.linalg.solve(wall_solved.jacobian(z, src, more[1], on, x_w) if on else solver.jacobian(z, src, g["ops"]), -rows(z, src, more))
        z = z + d
        size = float(np.abs(d).max())
        if size <= 1e-15 or (size <= 1e-12 and size > .5 * last):     # as small as rounding lets it get. Judged below, not here
            break
        last = size
    src, t, xf, nf, more = sources(z)                       # formed again on the returned stage
    left = (wall_solved if on else solver).blocks(rows(z, src, more))
    x, A, K, n1, Kd = solver.split(z)
    _need(K < 0, "the branch with K < 0")

    # the shift: linear once p, X and N are given
    c = (2 / 3) * t.w * t.r**2 / t.N
    W = (t.shift_df.T @ t.shift_df.multiply(c[:, None])).toarray()
    a = t.solve(p)
    load = -s.unit * (t.S.T @ (t.w * -((t.P @ a) * (t.G @ q)).sum(1)))
    b, _ = scaled_candidate(W, load)
    t = act(R, nf, 1 / xf, 1 / xf, mu, b, s.beta, order=16)
    e = t.evaluate(q, p)
    # and CB2's own solve, from the velocity this stage has just found: the same shift, or this stage is not that operator's
    if on:
        again, miss = wall_solved.candidate(q, e["dq"], nf, xf, mu, s.beta, m, s.unit)
    else:
        again, _, miss, _ = candidate(q, e["dq"], nf, xf, mu, s.beta, m, s.unit, scaled=True, audit=lambda _: None)
    top = max(float(np.abs(b).max()), 1e-300)
    left.update(step=size, shift=float(np.abs(again - b).max()) / top if np.any(load) else 0., velocity=float(np.abs(miss).max()) / max(1., float(np.abs(e["dq"]).max())))
    bad = [k for k in limits if not left[k] <= limits[k]]
    _need(not bad, f"stage {tag}: over its limit in {', '.join(f'{k} {left[k]:.1e}' for k in bad)}")

    X, N, f = 1 + x, 1 + n1, g["F"][0] @ b
    y = x - x_w if on else x                                # the solved wall's rows are for X less its wall value
    B, dx, ddx, dn, ddn = f * r, D1 @ y, D2 @ y, D1 @ n1, D2 @ n1
    Xdot = X * N * K / 3 - X * (N * A / 2 + f) + B * dx
    Adot = 2 / 3 * X * X * (N * (ddx - dx / r) / X - (ddn - dn / r) - 2 * dn * dx / X) + N * K * A - 2 / 3 * N * (src[2] - src[3]) + B * (DA @ A)
    X_w = 1 + x_w
    A_w = X_w**3 * float(more[1][-1]) / R**3 if on else float(face @ (r**3 * A)) / R**3

    # wall traces, read by a fit through the last six rows that assumes no slope
    val, slo = lambda y: float(g["value"] @ y[-6:]), lambda y: float(g["slope"] @ y[-6:])
    aw, gw, qw = (g["Pw"][0] @ a)[0], (g["Pw"][1] @ q)[0], (g["Pw"][0] @ q)[0]
    j_w = -s.unit * float(aw @ gw)
    fw1 = float((g["Fw"][1] @ b)[0])
    R_M = slo(A) + 3 * val(A) / R - j_w
    delta = val(A) - 2 / 3 * R * fw1
    U = s.medium
    pot = qw[0]**2 / 2 + (qw[0]**4 + 6 * qw[0]**2 * qw[1]**2 + (qw[1]**2 - 2 * U)**2) / 8
    pr_w = s.unit * float(aw @ aw / 2 - pot + X_w**2 * (gw @ gw) / 2) + float(bg[2, 0])
    ra = R / X_w
    speed = -ra * (K / 3 - A_w / 2)
    wall = dict(j=j_w, A=A_w, A_fit=val(A), X_slope=slo(x), N_slope=slo(n1), R_M=R_M, delta=delta, slope_rate=slo(Xdot),
                slope_rate_expected=wall_defect(X_w, j_w, R_M, delta),
                q_lean=float(np.abs(lean(q)).max()), v_lean=float(np.abs(lean(e["dq"])).max()), j_lean=-s.unit * float(aw @ lean(q)), p_r=pr_w, areal_radius=ra, areal_speed=speed, mass=ra * speed**2 / 2,
                power=-.5 * ra**2 * pr_w * speed)
    if on:
        wall.update(wall_solved.raw(z, src, *more, on, x_w))
    no_current(j_w)                                         # the basis makes this zero whatever the shells hold: not evidence that none flows
    fz = lambda v: _fix(np.asarray(v), np.shape(v), "stage")
    return Stage(tag, inputs_sha(q, p, x_w), fz(x), fz(n1), fz(A), float(K), float(Kd), fz(b), fz(xf), fz(nf), fz(src[:4]), MappingProxyType({k: left[k] for k in limits}),
                 fz(e["dq"]), fz(e["dp"]), float(X_w * (K / 3 - A_w / 2)), fz(Xdot), fz(Adot), MappingProxyType(wall), fz(z))


# ---------- start, step, acceptance
def initialize(s, q, velocity, *, receipt=None, enabled=False):
    """X_w = 1 and p for the wanted wall-clock velocity: lift, solve and lift again until they agree. No receipt: unqualified, and for made-up scopes only."""
    _need(enabled is True, "off by default")
    s.check()
    q, v = _fix(q, (s.n, 2), "q"), _fix(velocity, (s.n, 2), "velocity")
    _need(receipt is None or type(receipt) is SlopeReceipt, "a SlopeReceipt")
    _need(receipt is not None or s.scope.startswith(MADE_UP), "unqualified: no receipt for the start's slope at the wall")
    seal = "" if receipt is None else receipt.judge(q, v)
    one, mu, act = np.ones(s.n), np.full(s.n, s.medium), _grid(s.m, s.n, s.wall)["action"]
    p = np.asarray(act(R, one, one, one, mu, np.zeros(s.m), s.beta, order=16).lift(q, v))
    energy = s.unit * float(act(R, one, one, one, mu, np.zeros(s.m), s.beta, order=16).evaluate(q, p)["proper"].sum()) / (4 / 3 * np.pi * R**3)
    _need(energy > 0, "no positive energy to set the branch K < 0")
    warm = np.zeros(3 * s.m + 2)
    warm[2 * s.m] = -np.sqrt(3 * energy)
    for k in range(40):
        g = solve_stage(s, q, p, 0., warm, f"start-{k}")
        new = np.asarray(act(R, g.shell_N, 1 / g.shell_X, 1 / g.shell_X, mu, g.b, s.beta, order=16).lift(q, v))
        gap, p, warm = float(np.abs(new - p).max()), new, g.warm
        if gap <= 1e-15 * max(1., float(np.abs(p).max())):
            break
    else:
        raise Refused("the start does not settle")
    ident = s.identity()
    return State(ident, 0, 0., q, _fix(p, (s.n, 2), "p"), 0., _fix(np.array(warm), (3 * s.m + 2,), "warm"), _sha(b"genesis" + ident.encode() + seal.encode()), seal)


@dataclass(frozen=True, slots=True)
class Trial:
    before: Frontier
    after: State
    stages: tuple               # the four consumed stages, then the end one
    drift: MappingProxyType     # over this step: geometry solved at both ends against its own rate, and the wall balance
    row: bytes


def trial(s, state, *, enabled=False, check=None):
    """One step. Returns a candidate and changes nothing, on disk or in `state`.

    An optional check(tag, tau, q, p, x_w, stage) must return True before
    each solved stage is used, including the endpoint. Exceptions and any
    other result refuse the trial. Checks see detached, read-only arrays.
    """
    _need(enabled is True, "off by default")
    _need(type(state) is State and state.identity == s.identity(), "another setting, grid or code")
    _need(state.receipt or s.scope.startswith(MADE_UP), "unqualified: no receipt for the start's slope at the wall")
    _need(check is None or callable(check), "stage check must be callable")
    h, stages, warm = s.dt, [], state.warm

    def ask(q, p, x_w, tag, fraction):
        nonlocal warm
        g = solve_stage(s, q, p, x_w, warm, f"{state.index}:{tag}")
        _need(g.inputs_sha == inputs_sha(q, p, x_w) and all(g.sha() != o.sha() for o in stages), "a stage that belongs to other matter")
        r = np.arange(s.m + 1) * R / s.m
        shift = float(np.abs(r[:, None] * (shift_basis(s.m, R, np.minimum(r, R))[0] @ g.b)[:, None]).max())
        _need(h * (float((g.shell_N * g.shell_X).max()) + shift) <= REACH * R / s.n, "time step past the stable reach of the finest shell")
        if check is not None:
            def snapshot(a):
                return np.frombuffer(a.tobytes(), dtype=a.dtype).reshape(a.shape)

            view = replace(g, **{k: snapshot(v) for k in g.__slots__
                                if isinstance(v := getattr(g, k), np.ndarray)})
            try:
                verdict = check(tag, (state.index + fraction) * h,
                                snapshot(q), snapshot(p), float(x_w), view)
            except Exception as exc:
                raise Refused(f"stage check raised at {state.index}:{tag}") from exc
            _need(verdict is True, f"stage check refused at {state.index}:{tag}")
        stages.append(g)
        warm = g.warm
        return g

    q, p, w = state.q, state.p, state.x_w
    k1 = ask(q, p, w, "k1", 0.)
    k2 = ask(q + h / 2 * k1.dq, p + h / 2 * k1.dp, w + h / 2 * k1.dx_w, "k2", .5)
    k3 = ask(q + h / 2 * k2.dq, p + h / 2 * k2.dp, w + h / 2 * k2.dx_w, "k3", .5)
    k4 = ask(q + h * k3.dq, p + h * k3.dp, w + h * k3.dx_w, "k4", 1.)
    mean = lambda f: h / 6 * (f(k1) + 2 * f(k2) + 2 * f(k3) + f(k4))
    q, p, w = q + mean(lambda g: g.dq), p + mean(lambda g: g.dp), w + mean(lambda g: g.dx_w)
    end = ask(q, p, w, "end", 1.)
    drift = dict(X=(end.x - k1.x) - mean(lambda g: g.Xdot), A=(end.A - k1.A) - mean(lambda g: g.Adot), K=(end.K - k1.K) - mean(lambda g: g.Kdot),
                 wall=(end.wall["mass"] - k1.wall["mass"]) - mean(lambda g: g.wall["power"]))
    row = _canon(dict(index=state.index + 1, before=state.sha(), stages=[g.sha() for g in stages],
                      residual={k: max(g.residual[k] for g in stages).hex() for k in stages[0].residual},
                      drift={k: float(np.abs(v).max()).hex() for k, v in drift.items()}, slope_rate=float(end.wall["slope_rate"]).hex(), head=state.head))
    after = State(state.identity, state.index + 1, (state.index + 1) * h, _fix(q, (s.n, 2), "q"), _fix(p, (s.n, 2), "p"), float(w), end.warm, _sha(row), state.receipt)
    return Trial(frontier(state), after, tuple(stages), MappingProxyType(drift), row)


def readback(s, stage, q, p, x_w, *, probe=2.**-10):
    """H, M and their rates on every row, by the engine's own reader (native_geometry) and not by the rows the solve used.
    Rates: the geometry is moved by its own Xdot, Adot, Kdot and the matter by dq, dp, both ways by `probe`, and nothing is solved again."""
    from types import SimpleNamespace
    from . import lattice_wall
    from .native_geometry import native_bssn_constraints
    grid = lattice_wall.LatticeNativeWallGrid(s.m, R, clock="i-w1-face")
    one, mu, zero = np.ones(s.m), np.full(s.n, s.medium), np.zeros(s.m)

    def at(e):
        x, A, K, w = stage.x + e * stage.Xdot, stage.A + e * stage.Adot, stage.K + e * stage.Kdot, x_w + e * stage.dx_w
        xf = 1 + to_shells(x, s.n, w)
        src = s.unit * _grid(s.m, s.n, s.wall)["action"](R, stage.shell_N, 1 / xf, 1 / xf, mu, zero, s.beta, order=16).point(q + e * stage.dq, p + e * stage.dp, _grid(s.m, s.n, s.wall)["r"], 1 / (1 + x), np.full(s.m, s.medium))
        g = SimpleNamespace(a=one, b=one, X=1 + x, Aa=A, K=np.full(s.m, K), Lambda=zero, alpha=1 + stage.N1, beta=zero, B=zero)
        c = native_bssn_constraints(lattice_wall.bind(grid, g), g, rho=src[0], radial_momentum_source=src[1], kappa=1.)
        return np.array([c["H"], c["M"]])

    now, rate = at(0.), [(at(e) - at(-e)) / (2 * e) for e in (probe, 2 * probe)]
    return MappingProxyType(dict(H=now[0], M=now[1], Hdot=rate[0][0], Mdot=rate[0][1], Hdot2=rate[1][0], Mdot2=rate[1][1]))


# ---------- checkpoint
def encode(s, state):
    _need(state.identity == s.identity(), "another setting, grid or code")
    d = dict(schema=SCHEMA, identity=state.identity, index=state.index, tau=state.tau.hex(), x_w=state.x_w.hex(), head=state.head, receipt=state.receipt, state_sha=state.sha(),
             **{k: getattr(state, k).astype("<f8").tobytes().hex() for k in ("q", "p", "warm")})
    return _canon(dict(data=d, sha256=_sha(_canon(d))))


def resume(s, raw, *, expected):
    """A state from checkpoint bytes, only if it is the frontier the caller already holds from elsewhere."""
    _need(type(raw) is bytes and type(expected) is Frontier, "bytes and a trusted Frontier")
    try:
        env = json.loads(raw)
        d = env["data"]
        num = lambda t: float.fromhex(t)
        arr = lambda k, shape: _fix(np.frombuffer(bytes.fromhex(d[k]), dtype="<f8").reshape(shape), shape, k)
        _need(env["sha256"] == _sha(_canon(d)) and d["schema"] == SCHEMA, "checkpoint digest or schema")
        _need(d["identity"] == s.identity() == expected.identity, "another setting, grid or code")
        state = State(d["identity"], d["index"], num(d["tau"]), arr("q", (s.n, 2)), arr("p", (s.n, 2)), num(d["x_w"]), arr("warm", (3 * s.m + 2,)), d["head"], d["receipt"])
        _need(type(state.index) is int and encode(s, state) == raw, "checkpoint bytes")
    except (KeyError, TypeError, ValueError, AttributeError) as e:
        if isinstance(e, Refused):
            raise
        raise Refused("not a checkpoint") from e
    _need(frontier(state) == expected, "a stale or another frontier")
    return state


def _lock(folder):
    import fcntl
    fd = os.open(folder, os.O_RDONLY | os.O_DIRECTORY)
    fcntl.flock(fd, fcntl.LOCK_EX)
    return fd


def seal_initial(s, path, state, *, enabled=False):
    _need(enabled is True and state.index == 0, "off by default, and the start only")
    path, raw = Path(path), encode(s, state)
    fd = _lock(path.parent)
    try:
        _need(not os.path.lexists(path), "a checkpoint is already there")
        atomic_io.atomic_write_text(path, raw.decode("ascii"))
    finally:
        os.close(fd)
    return frontier(state)


def accept(s, path, t, *, expected, veto=None, enabled=False):
    """Publish one trial. Until the replace at the very end, the file and the caller's state are the old ones."""
    _need(enabled is True and type(t) is Trial and type(expected) is Frontier, "off by default")
    _need(t.before == expected and t.after.index == expected.index + 1 and t.after.head == _sha(t.row), "this trial does not follow that frontier")
    path, raw = Path(path), encode(s, t.after)
    _need(veto is None or veto(t) is True, "late veto")
    fd = _lock(path.parent)
    try:
        resume(s, path.read_bytes(), expected=expected)
        atomic_io.atomic_write_text(path, raw.decode("ascii"))
    finally:
        os.close(fd)
    return frontier(t.after)
