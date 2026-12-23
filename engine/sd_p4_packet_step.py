"""F20 packet step: the constrained step (sd_p4_constrained_step.py) with thin shells of free particles in it. Detached, off by default.

Read the field-only step first: same chart, clock, carried matter, solve and limits. It is imported here, unchanged. With an empty roster this file hands
every start and step to it, so the no-packet arm is that step, bit for bit.

A packet is a thin shell at r_a: fixed mass m and L^2 per particle, canonical radial momentum p, own clock, and a fixed count c = 8 pi G times the particles
per unit solid angle (the recipe's count):    8 pi G rho = c E X^3 / r^2 delta(r - r_a),    E = sqrt(m^2 + X^2 (p^2 + L^2 / r^2)).
Packets meet the fields only through the geometry: the medium is fixed and there is no scalar force.

The shells are not put on the rows as sources. A thin shell leaves exact jumps, from the step's own H, M and lapse rows:
    [X'] = c E X^2 / 2r^2      [N'] = N c X (E + X^2 (p^2 + L^2/r^2) / E) / 2r^2      [A] = c p X^3 / r^2
They are carried as numbers. Outside a packet X and N hold a known kink, in powers of 1/r (`Kinks`), and A holds c p r_a X^3 / r^3, which solves the momentum row
on its own. The rows' differences act on what is left, which is smooth. The shift splits the same way, exactly: the packets' part has the closed form in
`packet_shift`, and it takes their own current out of the weak row, so what is left is the field-only shift problem.
The force on a packet takes the mean of the two sides. It is linear in X', N' and A, so that is exact.

Two packets that meet pass through each other. The force on each jumps there, so the step stops where they meet, they change places, and it goes on.
What comes out is held against the exact law for that event (`crossing`).

Refused, with nothing changed: a slice, a set of jumps or a meeting that does not settle, a meeting that breaks the law, more than one meeting at once,
a packet too near the centre or the wall for the rows.
Not here: release, return, cooling, transitions, floors, live entry. Nothing here approves a run.
"""
from dataclasses import dataclass, replace
import json
import os
from pathlib import Path
from types import MappingProxyType

import numpy as np
from scipy.interpolate import CubicSpline

from . import atomic_io
from . import sd_p4_constrained_step as S
from .sd_p4_constrained_step import CLOCK, LIMITS, MADE_UP, R, REACH, Frontier, Refused, _canon, _fix, _lock, _need, _sha
from .sd_p4_weak_shift import geometry_solver as solver
from .sd_p4_weak_shift.action import Action, shift_basis
from .sd_p4_weak_shift.scaling_proposal import scaled_candidate
from .sd_p4_weak_shift.shift_proposal import candidate

SCHEMA = "p4-f20-packet-step-1"
INNER, OUTER = 4, 6             # rows a packet has to stay away from the centre, and from the wall
TOUCH = 1e-13                   # two packets touch when their radii agree to this
LAW = 1e-9                      # the most a meeting may miss the exact law by, in own speeds and in 2 x mass / radius


# ---------- settings and state
@dataclass(frozen=True, slots=True)
class Packet:
    name: str
    count: float                # 8 pi G x particles per unit solid angle
    mass: float                 # of one particle, in the fixed medium
    L2: float                   # angular momentum squared, per particle


@dataclass(frozen=True, slots=True)
class Settings:
    field: S.Settings
    roster: tuple = ()

    def check(self):
        _need(type(self.field) is S.Settings and type(self.roster) is tuple and all(type(k) is Packet for k in self.roster), "field settings and a tuple of Packets")
        self.field.check()
        _need(self.field.wall != S.SOLVED, "packets have no jumps worked out for the solved wall: A is an integral there, and theirs isn't in it")
        for k in self.roster:
            _need(type(k.name) is str and k.name.strip() and all(type(x) is float and np.isfinite(x) for x in (k.count, k.mass, k.L2)), "packet: a name and floats")
            _need(k.count >= 0 and k.mass > 0 and k.L2 >= 0, "packet: count, mass, L2")
        _need(len({k.name for k in self.roster}) == len(self.roster), "packet: one name each")
        return self

    def identity(self):
        self.check()
        return _sha(_canon(dict(schema=SCHEMA, clock=CLOCK, field=self.field.identity(), code=_sha(Path(__file__).read_bytes()),
                                roster=[[k.name, k.count.hex(), k.mass.hex(), k.L2.hex()] for k in self.roster])))

    def columns(self):
        return np.array([[k.count, k.mass, k.L2] for k in self.roster]).T


@dataclass(frozen=True, slots=True)
class State:
    identity: str
    index: int
    tau: float
    q: np.ndarray
    p: np.ndarray
    x_w: float
    y: np.ndarray               # a row per packet: r, p, own clock
    order: tuple                # who is inside whom, innermost first. Two packets that touch have no order but this one
    warm: np.ndarray
    head: str
    receipt: str

    def sha(self):
        return _sha(_canon([self.identity, self.index, self.tau.hex(), self.x_w.hex(), list(self.order), self.head, self.receipt])
                    + self.q.tobytes() + self.p.tobytes() + self.y.tobytes() + self.warm.tobytes())


def frontier(state):
    return Frontier(state.identity, state.index, state.sha(), state.head)


@dataclass(frozen=True, slots=True)
class Stage:
    field: S.Stage              # the whole geometry and the field's rates, packets included. Its b is only the smooth part of the shift
    packets: MappingProxyType   # for each packet what it stood in (means of the two sides, and the jumps) and how it moves
    order: tuple

    def sha(self):
        return _sha(self.field.sha().encode() + b"".join(k.encode() + b"\0" + v.tobytes() for k, v in sorted(self.packets.items())) + _canon(list(self.order)))


# ---------- the jumps, and what they leave outside
def _near(m, r):
    """Six rows round each r: which, and their weights for the value and for the slope there. A row below the centre is its mirror image."""
    i = np.floor(r * m / R - .5).astype(int)[:, None] + np.arange(-2, 4)
    V = np.linalg.inv(np.vander((i + .5 - r[:, None] * m / R).ravel(), 6, increasing=True).reshape(len(r), 6, 6))
    return np.where(i < 0, -1 - i, i), V[:, 0], V[:, 1] * m / R


class Kinks:
    """The packets' jumps in the geometry z, and the parts of X, N and A that carry them.

    Outside a packet, with u = 1 - r_a / r, the kink in X and in N is k1 u + k2 u^2 + k3 u^3: the jumps of their first three derivatives, taken from the rows' own equations on
    the two sides. The field's own part of A has one through X', to second order. The jumps depend on X, N, X', N' and A at the packet, read from the rows with the kinks taken
    out: repeated until it stands still. `src`: the field's rho, j, p_r, p_t on the rows. They're continuous there. Their slopes jump with X', as a ~ X^3 at given momentum.
    `step`: only for a field whose own slope breaks at the packets. How much those four jump at each, and how much more than that the slopes of rho, j and (rho + p_r + 2 p_t) / 2 do."""

    def __init__(self, s, z, y, order, src, step=None):
        m, g = s.field.m, S._grid(s.field.m, s.field.n, s.field.wall)
        r, (x, A, K, n1, Kd) = g["r"], solver.split(z)
        self.a = a = y[:, 0]
        p, (c, mass, L2) = y[:, 1], s.columns()
        rank = np.argsort(order)
        half = (rank[:, None] > rank[None, :]) + .5 * np.eye(len(a))                    # how much of packet b's jump is felt at packet a
        out = 1. * (r[:, None] > a)
        rows, w0, w1 = _near(m, a)
        at, sum_ = lambda w, v: (w * v[rows]).sum(1), lambda w, v: (w * v).sum(1)
        P2, kap, side = p * p + L2 / a**2, c * p * a, np.array([[-.5], [.5]])
        rho, j, pr, pt = (at(w0, v) for v in src[:4]) if step is None else (at(w0, v - sum_(out, d)) + sum_(half, d) + side * d for v, d in zip(src, step[0]))
        rho1, j1, q1 = (0., 0., 0.) if step is None else (side * d for d in step[1])
        Ak = sum_(out, kap) * ((1 + x) / r)**3
        self.k, old = np.zeros((3, 3, len(a))), None
        for _ in range(40):
            left = [v - sum_(out, self.kink(i, r)[0]) for i, v in enumerate((x, n1, A - Ak))]
            (ex, ex1, _), (en, en1, _), (ea, _, _) = (self.kink(i, a) for i in range(3))
            X, N, own = 1 + (at(w0, left[0]) + sum_(half, ex)), 1 + (at(w0, left[1]) + sum_(half, en)), at(w0, left[2]) + sum_(half, ea)
            Xr, Nr, Am = at(w1, left[0]) + sum_(half, ex1), at(w1, left[1]) + sum_(half, en1), own + sum_(half, kap) * (X / a)**3
            E = np.sqrt(mass**2 + X * X * P2)
            dX, dN, dA = c * E * X * X / (2 * a * a), N * c * X * (E + X * X * P2 / E) / (2 * a * a), c * p * X**3 / a**2
            V, W, B = Xr + side * dX, Nr + side * dN, Am + side * dA                    # X', N' and A, inside and outside
            h, q, l = 6 * V * V + 1.5 * B * B - 2 * K * K / 3 + 2 * rho, K * K / 3 + 1.5 * B * B + .5 * (rho + pr + 2 * pt), V / X
            V2, B1, C1 = h / (4 * X) - 2 * V / a, j - 3 * B * (1 / a - l), j - 3 * own * (1 / a - l)
            V3 = (12 * V * V2 + 3 * B * B1 + 2 * (3 * (rho + pt) + pr - pt) * l + 2 * rho1 - h * l) / (4 * X) - 2 * V2 / a + 2 * V / a**2
            C2 = 3 * j * l + j1 - 3 * C1 * (1 / a - l) + 3 * own * (1 / a**2 + V2 / X - l * l)
            W2 = l * W + (N * q - Kd) / X**2 - 2 * W / a
            W3 = (V2 / X - l * l) * W + l * W2 + (W * q + N * (3 * B * B1 + 6 * (rho + pt) * l + q1) - 2 * (N * q - Kd) * l) / X**2 - 2 * W2 / a + 2 * W / a**2
            one, two, three = (np.array([v[1] - v[0] for v in d]) for d in ((V, W, C1), (V2, W2, C2), (V3, W3)))
            one = a * one
            two = a**2 * two / 2 + one
            self.k = np.stack([one, two, np.append(a**3 * three / 6 - one[:2] + 2 * two[:2], 0 * two[2:], 0)], 1)
            if old is not None and np.abs(self.k - old).max() <= 1e-14 * np.abs(self.k).max():
                break
            old = self.k
        else:
            raise Refused("the jumps at the packets do not settle")
        self.kap = kap
        self.here = dict(X=X, N=N, E=E, X_r=Xr, N_r=Nr, A=Am, jump_X=dX, jump_N=dN, jump_A=dA)
        # a kink's own derivatives in place of its differences. The last two rows are closed by the wall and reach no packet: they stay as they are
        D1, D2, DA, _ = g["ops"]
        inside = np.arange(m) < m - 2
        (ex, ex1, ex2), (en, en1, en2), (ea, ea1, _) = ([sum_(out, v) for v in self.kink(i, r)] for i in range(3))
        self.dx, self.ddx, self.dn, self.ddn = (inside * (d - D @ v) for d, D, v in ((ex1, D1, ex), (ex2, D2, ex), (en1, D1, en), (en2, D2, en)))
        rest = ea1 - DA @ (Ak + ea)
        self.dA = lambda lx: inside * (rest - 3 * Ak * (1 / r - lx))

    def kink(self, i, t):
        """Each packet's kink at t, taken as outside it: value, slope, second derivative. i = 0 for X, 1 for N, 2 for the field's part of A."""
        (one, two, three), a, t = self.k[i], self.a, t[:, None]
        u, u1, u2 = 1 - a / t, a / t**2, -2 * a / t**3
        d = one + u * (2 * two + 3 * u * three)
        return u * (one + u * (two + u * three)), u1 * d, u2 * d + u1**2 * (2 * two + 6 * three * u)

    def shells(self, i, d, n, wall):
        """S.to_shells for what is left, then the kinks back."""
        m, end = len(d), self.kink(i, np.array([R]))
        r, t = (np.arange(m) + .5) * R / m, (np.arange(n) + .5) * R / n
        d = d - ((r[:, None] > self.a) * self.kink(i, r)[0]).sum(1)
        fit = CubicSpline(np.r_[0., r, R], np.r_[(9 * d[0] - d[1]) / 8, d, wall - end[0].sum()], bc_type=((1, 0.), (1, 0. - end[1].sum())))
        return fit(t) + ((t[:, None] > self.a) * self.kink(i, t)[0]).sum(1)


def equations(z, src, ops, k):
    """solver.equations, with the kinks' own derivatives. With no count the kinks are zero and these are its bits. Also returns the derivatives."""
    D1, D2, DA, face = ops
    x, A, K, n1, Kd = solver.split(z)
    r = (np.arange(len(x)) + .5) * R / len(x)
    X, dx, dn = 1 + x, D1 @ x + k.dx, D1 @ n1 + k.dn
    lx = dx / X
    ddx, ddn, dA = D2 @ x + k.ddx, D2 @ n1 + k.ddn, DA @ A + k.dA(lx)
    rho, j, pr, pt = src[:4]
    H = 4 * X * (ddx + 2 * dx / r) - 6 * dx**2 + 2 * K * K / 3 - 1.5 * A * A - 2 * rho
    M = dA + 3 * A * (1 / r - lx) - j
    Q = K * K / 3 + 1.5 * A * A + .5 * (rho + pr + 2 * pt)
    C = X**2 * (ddn + (2 / r - lx) * dn) - (1 + n1) * Q + Kd
    return np.r_[H, M, face @ x, C, face @ n1], (dx, ddx, dn, ddn, dA)


def packet_shift(N, X, a, kap):
    """The packets' part of f = B / r, as a function of r: minus the sum over packets of c p r_a Int_max(r, r_a)^12 (3/2) N X^3 / r^4 dr, with N and X constant on a shell
    as the action has them. It has f' = (3/2) N A / r for A = c p r_a X^3 / r^3, and f = 0 at the wall. Put into the weak row, it gives minus c p r_a F_i(r_a) for every F_i:
    just what the packets' own current puts there."""
    n = len(N)
    c, edge = .5 * N * X**3, 1 / (np.arange(1, n + 1) * R / n)**3
    beyond = np.r_[np.cumsum((c[1:] * (edge[:-1] - edge[1:]))[::-1])[::-1], 0.]

    def f(r):
        t = np.maximum(r[:, None], a)
        i = np.minimum((t * n / R).astype(int), n - 1)
        return 0. - (kap * (beyond[i] + c[i] * (1 / t**3 - edge[i]))).sum(1)
    return f


# ---------- one stage
def solve_stage(s, q, p, x_w, y, order, warm, tag):
    """S.solve_stage with the packets y in it. Same unknowns, same rows, same shift solve, same limits."""
    m, n = s.field.m, s.field.n
    if not s.roster:
        return Stage(S.solve_stage(s.field, q, p, x_w, warm, tag), MappingProxyType({}), ())
    a, pr, (c, mass, L2) = y[:, 0], y[:, 1], s.columns()
    _need(np.isfinite(y).all() and a.min() >= INNER * R / m and a.max() <= R - OUTER * R / m, f"stage {tag}: a packet too near the centre or the wall")
    g, unit, beta = S._grid(m, n, s.field.wall), s.field.unit, s.field.beta
    ops, r, face = g["ops"], g["r"], g["ops"][3]
    mu, zero = np.full(n, s.field.medium), np.zeros(m)

    def sources(z, seen):
        x, _, _, n1, _ = solver.split(z)
        k = Kinks(s, z, y, order, seen)
        xf, nf = 1 + k.shells(0, x, n, x_w), 1 + k.shells(1, n1, n, 0.)
        _need(min(xf.min(), nf.min(), (1 + x).min(), (1 + n1).min()) > 0 and np.isfinite(z).all(), "X and N have to stay positive")
        t = Action(R, nf, 1 / xf, 1 / xf, mu, zero, beta, order=16)
        return 0. + unit * t.point(q, p, r, 1 / (1 + x), np.full(m, s.field.medium)), t, xf, nf, k         # 0. +: the field-only step's zero background, no -0.

    def rows(z, src, k):
        e, slopes = equations(z, src, ops, k)
        e[2 * m] -= x_w
        return e, slopes

    z, last, src = np.array(warm), np.inf, np.zeros((4, m))
    for _ in range(25):
        src, _, _, _, k = sources(z, src)
        d = np.linalg.solve(solver.jacobian(z, src, ops), -rows(z, src, k)[0])
        z = z + d
        size = float(np.abs(d).max())
        if size <= 1e-15 or (size <= 1e-12 and size > .5 * last):
            break
        last = size
    src, t, xf, nf, k = sources(z, src)
    left, (dx, ddx, dn, ddn, dA) = rows(z, src, k)
    left = solver.blocks(left)
    x, A, K, n1, Kd = solver.split(z)
    _need(K < 0, "the branch with K < 0")

    # the shift: the field-only problem for the smooth part, and the packets' part in closed form
    w = (2 / 3) * t.w * t.r**2 / t.N
    W = (t.shift_df.T @ t.shift_df.multiply(w[:, None])).toarray()
    v = t.solve(p)
    grad = t.G @ q
    load = -unit * (t.S.T @ (t.w * -((t.P @ v) * grad).sum(1)))
    b, _ = scaled_candidate(W, load)
    fk = packet_shift(nf, xf, a, k.kap)
    t = Action(R, nf, 1 / xf, 1 / xf, mu, b, beta, order=16)
    extra = t.r * fk(t.r)
    t.B = t.B + extra
    e = t.evaluate(q, p)
    # CB2's own solve, from the velocity without the packets' part of the shift: the same smooth part, or this stage is not that operator's
    again, _, miss, _ = candidate(q, e["dq"] - t.solve(t.P.T @ ((t.w * extra)[:, None] * grad)), nf, xf, mu, beta, m, unit, scaled=True, audit=lambda _: None)
    top = max(float(np.abs(b).max()), 1e-300)
    left.update(step=size, shift=float(np.abs(again - b).max()) / top if np.any(load) else 0., velocity=float(np.abs(miss).max()) / max(1., float(np.abs(e["dq"]).max())))
    bad = [i for i in LIMITS if not left[i] <= LIMITS[i]]
    _need(not bad, f"stage {tag}: over its limit in {', '.join(f'{i} {left[i]:.1e}' for i in bad)}")

    X, N, f = 1 + x, 1 + n1, g["F"][0] @ b + fk(r)
    B = f * r
    Xdot = X * N * K / 3 - X * (N * A / 2 + f) + B * dx
    Adot = 2 / 3 * X * X * (N * (ddx - dx / r) / X - (ddn - dn / r) - 2 * dn * dx / X) + N * K * A - 2 / 3 * N * (src[2] - src[3]) + B * dA
    A_w, X_w = float(face @ (r**3 * A)) / R**3, 1 + x_w

    # wall traces, as in the field-only step. No packet is near enough to the wall to enter them by itself
    val, slo = lambda u: float(g["value"] @ u[-6:]), lambda u: float(g["slope"] @ u[-6:])
    aw, gw, qw = (g["Pw"][0] @ v)[0], (g["Pw"][1] @ q)[0], (g["Pw"][0] @ q)[0]
    j_w = -unit * float(aw @ gw)
    fw1 = float((g["Fw"][1] @ b)[0]) + float(1.5 * nf[-1] * xf[-1]**3 * k.kap.sum() / R**4)
    R_M, delta, U = slo(A) + 3 * val(A) / R - j_w, val(A) - 2 / 3 * R * fw1, s.field.medium
    pot = qw[0]**2 / 2 + (qw[0]**4 + 6 * qw[0]**2 * qw[1]**2 + (qw[1]**2 - 2 * U)**2) / 8
    pr_w = unit * float(aw @ aw / 2 - pot + X_w**2 * (gw @ gw) / 2)
    ra = R / X_w
    speed = -ra * (K / 3 - A_w / 2)
    wall = dict(j=j_w, A=A_w, A_fit=val(A), X_slope=slo(x), N_slope=slo(n1), R_M=R_M, delta=delta, slope_rate=slo(Xdot), slope_rate_expected=S.wall_defect(X_w, j_w, R_M, delta),
                q_lean=float(np.abs(S.lean(q)).max()), v_lean=float(np.abs(S.lean(e["dq"])).max()), j_lean=-unit * float(aw @ S.lean(q)), p_r=pr_w, areal_radius=ra, areal_speed=speed,
                mass=ra * speed**2 / 2, power=-.5 * ra**2 * pr_w * speed)
    S.no_current(j_w)

    # the packets
    o = dict(k.here, r=a, p=pr, f=shift_basis(m, R, a)[0] @ b + fk(a))
    P2, Xa, Na, Ea = pr * pr + L2 / a**2, o["X"], o["N"], o["E"]
    o["dr"] = Na * Xa**2 * pr / Ea - a * o["f"]
    o["dp"] = -o["N_r"] * Ea - Na * (Xa * o["X_r"] * P2 - Xa**2 * L2 / a**3) / Ea + (o["f"] + 1.5 * Na * o["A"]) * pr
    o["dclock"] = Na * mass / Ea

    fz = lambda u: _fix(np.asarray(u), np.shape(u), "stage")
    field = S.Stage(tag, S.inputs_sha(q, p, x_w), fz(x), fz(n1), fz(A), float(K), float(Kd), fz(b), fz(xf), fz(nf), fz(src[:4]), MappingProxyType({i: left[i] for i in LIMITS}),
                    fz(e["dq"]), fz(e["dp"]), float(X_w * (K / 3 - A_w / 2)), fz(Xdot), fz(Adot), MappingProxyType(wall), fz(z))
    return Stage(field, MappingProxyType({i: fz(u) for i, u in o.items()}), tuple(order))


# ---------- two packets meeting
def crossing(rad, f0, m1, m2, V1, V2):
    """Two thin shells pass through each other at areal radius `rad`. Shell 1 is inside before, shell 2 after. What has to hold after, from what holds before.

    V = dR / d(own clock), m = G x rest mass, f = 1 - 2 M / R in each region, f0 inside both. Across a shell sqrt(f + V^2) drops by m / R.
    Each shell keeps its own four-velocity and the metric is continuous there, so the boost between them is one number in every region:
    cosh(eta) = (G1 G2 - V1 V2) / f. grad R changes across shell a by m_a / R along its normal, so V2 changes by -m1 sinh(eta) / R and V1 by -m2 sinh(eta) / R.
    Returns V1, V2 and f between them after, and f outside both, before and after: the last two are one number if the law holds together."""
    G1 = np.sqrt(f0 + V1 * V1) - m1 / rad
    f = G1 * G1 - V1 * V1
    G2 = np.sqrt(f + V2 * V2)
    ch = (G1 * G2 - V1 * V2) / f
    sh = np.sqrt(ch * ch - 1)
    U1, U2 = V1 - m2 * sh / rad, V2 - m1 * sh / rad
    mid = (np.sqrt(f0 + U2 * U2) - m2 / rad)**2 - U2 * U2
    return U1, U2, mid, (G2 - m2 / rad)**2 - V2 * V2, (np.sqrt(mid + U1 * U1) - m1 / rad)**2 - U1 * U1


def _seen(s, g, y, i, j):
    """Of packets i (inner) and j (outer), as stage g has them: own speeds, f inside both, between, outside both, and the areal radius."""
    k, K = {a: b[[i, j]] for a, b in g.packets.items()}, g.field.K
    a, p, V = y[[i, j], 0], y[[i, j], 1], k["X_r"]
    rad = a / k["X"]
    U, G = lambda A: -rad * (K / 3 - A / 2), lambda V: 1 - rad * V
    f = lambda e: G(V + e * k["jump_X"] / 2)**2 - U(k["A"] + e * k["jump_A"] / 2)**2
    own = (U(k["A"]) * k["E"] + G(V) * k["X"] * p) / np.sqrt(k["E"]**2 - (k["X"] * p)**2)
    return own, float(f(-1)[0]), f(1), rad


def meet(s, before, after, y, i, j):
    """The stage after two packets have changed places, against the exact law from the stage before. Returns the receipt, or refuses."""
    (V1, V2), f0, f, rad = _seen(s, before, y, i, j)
    (W2, W1), h0, h, _ = _seen(s, after, y, j, i)
    c = s.columns()[0]
    k = before.packets
    rest = c * np.sqrt(k["E"]**2 - (k["X"] * y[:, 1])**2) / 2                     # G x rest mass of the shell, its particles' sideways motion included
    U1, U2, mid, far, back = crossing(rad[0], f0, rest[i], rest[j], V1, V2)
    miss = dict(speeds=max(abs(W1 - U1), abs(W2 - U2)), inside=abs(h0 - f0), between=max(abs(f[0] - ((np.sqrt(f0 + V1 * V1) - rest[i] / rad[0])**2 - V1 * V1)), abs(h[0] - mid)),
                outside=max(abs(f[1] - far), abs(h[1] - far), abs(back - far)))
    _need(all(v <= LAW for v in miss.values()), f"a meeting off the exact law: {', '.join(f'{a} {b:.1e}' for a, b in miss.items())}")
    return dict(inner_before=i, outer_before=j, r=float(y[i, 0]), areal=float(rad[0]), V_before=(float(V1), float(V2)), V_after=(float(W1), float(W2)),
                f_inside=f0, f_between=(float(f[0]), float(h[0])), f_outside=(float(f[1]), float(h[1])), **{f"miss_{a}": float(b) for a, b in miss.items()})


# ---------- start, step
def _lift(s, q, v, y, order, g):
    """The canonical field momentum for a wanted wall-clock velocity, in the geometry and the whole shift of stage g (or in flat space, no shift, before there is one)."""
    f, n = s.field, s.field.n
    one, mu = np.ones(n), np.full(n, f.medium)
    if g is None:
        return np.asarray(Action(R, one, one, one, mu, np.zeros(f.m), f.beta, order=16).lift(q, v))
    X, N = g.field.shell_X, g.field.shell_N
    t = Action(R, N, 1 / X, 1 / X, mu, g.field.b, f.beta, order=16)
    t.B = t.B + t.r * packet_shift(N, X, y[:, 0], s.columns()[0] * y[:, 1] * y[:, 0])(t.r)
    return np.asarray(t.lift(q, v))


def initialize(s, q, velocity, packets=(), *, receipt=None, enabled=False):
    """S.initialize with the packets in the slice. `packets`: (r, p) for each, in the roster's order. X_w = 1, own clocks at 0."""
    _need(enabled is True, "off by default")
    s.check()
    f = s.field
    _need(len(packets) == len(s.roster), "a start for every packet in the roster")
    y = _fix(np.array([[a, b, 0.] for a, b in packets], dtype=float).reshape(-1, 3), (len(s.roster), 3), "packets")
    if not s.roster:
        a = S.initialize(f, q, velocity, receipt=receipt, enabled=True)
        return State(s.identity(), 0, 0., a.q, a.p, a.x_w, y, (), a.warm, _sha(b"genesis" + s.identity().encode() + a.receipt.encode()), a.receipt)
    q, v = _fix(q, (f.n, 2), "q"), _fix(velocity, (f.n, 2), "velocity")
    _need(receipt is None or type(receipt) is S.SlopeReceipt, "a SlopeReceipt")
    _need(receipt is not None or f.scope.startswith(MADE_UP), "unqualified: no receipt for the start's slope at the wall")
    seal = "" if receipt is None else receipt.judge(q, v)
    order = tuple(int(i) for i in np.argsort(y[:, 0], kind="stable"))
    _need(len(order) < 2 or np.diff(y[list(order), 0]).min() > TOUCH, "two packets start at one radius")
    one, mu, (c, mass, L2) = np.ones(f.n), np.full(f.n, f.medium), s.columns()
    p = _lift(s, q, v, y, order, None)
    energy = f.unit * float(Action(R, one, one, one, mu, np.zeros(f.m), f.beta, order=16).evaluate(q, p)["proper"].sum()) / (4 / 3 * np.pi * R**3)
    energy += 3 * float((c * np.sqrt(mass**2 + y[:, 1]**2 + L2 / y[:, 0]**2)).sum()) / R**3
    _need(energy > 0, "no positive energy to set the branch K < 0")
    warm = np.zeros(3 * f.m + 2)
    warm[2 * f.m] = -np.sqrt(3 * energy)
    for i in range(40):
        g = solve_stage(s, q, p, 0., y, order, warm, f"start-{i}")
        new = _lift(s, q, v, y, order, g)
        gap, p, warm = float(np.abs(new - p).max()), new, g.field.warm
        if gap <= 1e-15 * max(1., float(np.abs(p).max())):
            break
    else:
        raise Refused("the start does not settle")
    ident = s.identity()
    return State(ident, 0, 0., q, _fix(p, (f.n, 2), "p"), 0., y, order, _fix(np.array(warm), (3 * f.m + 2,), "warm"), _sha(b"genesis" + ident.encode() + seal.encode()), seal)


@dataclass(frozen=True, slots=True)
class Trial:
    before: Frontier
    after: State
    stages: tuple               # four consumed stages and the end one, for every piece of the step
    meetings: tuple             # a receipt for each pair that changed places
    drift: MappingProxyType     # as in the field-only step, summed over the pieces. Rows that a packet went over in this step are left out: X' and A jump there
    row: bytes


def trial(s, state, *, enabled=False, check=None):
    """One step. Returns a candidate and changes nothing, on disk or in `state`.

    An optional check(tag, tau, q, p, x_w, y, stage) must return True before each solved stage is used, the ones that look for a meeting and the endpoint included."""
    _need(enabled is True, "off by default")
    _need(type(state) is State and state.identity == s.identity(), "another setting, grid or code")
    _need(state.receipt or s.field.scope.startswith(MADE_UP), "unqualified: no receipt for the start's slope at the wall")
    _need(check is None or callable(check), "stage check must be callable")
    f, h, stages, warm = s.field, s.field.dt, [], state.warm
    copy = lambda a: np.frombuffer(a.tobytes(), dtype=a.dtype).reshape(a.shape)

    if not s.roster:                                        # the field-only step itself
        see = None if check is None else lambda tag, tau, q, p, x_w, g: check(tag, tau, q, p, x_w, state.y, Stage(g, MappingProxyType({}), ()))
        t = S.trial(f, S.State(f.identity(), state.index, state.tau, state.q, state.p, state.x_w, state.warm, state.head, state.receipt), enabled=True, check=see)
        a = t.after
        row = _canon(dict(index=a.index, before=state.sha(), head=state.head, field=t.row.decode("ascii")))
        return Trial(frontier(state), State(state.identity, a.index, a.tau, a.q, a.p, a.x_w, state.y, (), a.warm, _sha(row), state.receipt),
                     tuple(Stage(g, MappingProxyType({}), ()) for g in t.stages), (), t.drift, row)

    rows, count = S._grid(f.m, f.n, f.wall)["r"], s.columns()[0]
    face = np.arange(f.m + 1) * R / f.m

    def ask(z, order, tag, late):
        """One solved and checked stage, `late` into the step."""
        nonlocal warm
        q, p, x_w, y = z
        g = solve_stage(s, q, p, x_w, y, order, warm, f"{state.index}:{tag}")
        a, u = y[:, 0], g.field
        _need(u.inputs_sha == S.inputs_sha(q, p, x_w) and np.array_equal(g.packets["r"], a) and np.array_equal(g.packets["p"], y[:, 1]), "a stage that belongs to other matter")
        push = shift_basis(f.m, R, np.minimum(face, R))[0] @ u.b + packet_shift(u.shell_N, u.shell_X, a, count * y[:, 1] * a)(face)
        _need(h * (float((u.shell_N * u.shell_X).max()) + float(np.abs(face * push).max())) <= REACH * R / f.n, "time step past the stable reach of the finest shell")
        if check is not None:
            view = Stage(replace(u, **{k: copy(v) for k in u.__slots__ if isinstance(v := getattr(u, k), np.ndarray)}), MappingProxyType({k: copy(v) for k, v in g.packets.items()}), g.order)
            try:
                verdict = check(tag, state.index * h + late, copy(q), copy(p), float(x_w), copy(y), view)
            except Exception as exc:
                raise Refused(f"stage check raised at {state.index}:{tag}") from exc
            _need(verdict is True, f"stage check refused at {state.index}:{tag}")
        warm = u.warm
        return g

    def rate(g):
        return g.field.dq, g.field.dp, g.field.dx_w, np.column_stack([g.packets["dr"], g.packets["dp"], g.packets["dclock"]])

    def advance(z, order, u, k1, late, part):
        """RK4 over a piece u of the step, from its first stage k1."""
        go = lambda g, v: tuple(a + v * b for a, b in zip(z, rate(g)))
        k2 = ask(go(k1, u / 2), order, part + "k2", late + u / 2)
        k3 = ask(go(k2, u / 2), order, part + "k3", late + u / 2)
        k4 = ask(go(k3, u), order, part + "k4", late + u)
        return tuple(a + u / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(z, *map(rate, (k1, k2, k3, k4)))), (k1, k2, k3, k4)

    gaps = lambda z, order: np.diff(z[3][list(order), 0])

    def locate(z, order, left, k1, late, part, new, four, n):
        """The piece that ends where the n-th packet from the inside touches the next one: the whole piece if they touch at its very end."""
        gap = lambda z: float(gaps(z, order)[n])
        u, lo, hi, at_lo, at_hi = left, 0., left, gap(z), gap(new)
        for _ in range(12):
            if abs(gap(new)) <= TOUCH:
                return u, new, four
            u = lo - at_lo * (hi - lo) / (at_hi - at_lo)
            new, four = advance(z, order, u, k1, late, part + "meet-")
            lo, at_lo, hi, at_hi = (u, gap(new), hi, at_hi) if gap(new) > 0 else (lo, at_lo, u, gap(new))
        raise Refused("the meeting is not located")

    drift, over, meetings = dict(X=0., A=0., K=0., wall=0.), np.zeros(f.m, bool), []

    def book(four, end, u, was, now):
        mean = lambda v: u / 6 * (v(four[0].field) + 2 * v(four[1].field) + 2 * v(four[2].field) + v(four[3].field))
        a, b = four[0].field, end.field
        for k, d, v in (("X", b.x - a.x, lambda g: g.Xdot), ("A", b.A - a.A, lambda g: g.Adot), ("K", b.K - a.K, lambda g: g.Kdot), ("wall", b.wall["mass"] - a.wall["mass"], lambda g: g.wall["power"])):
            drift[k] = drift[k] + (d - mean(v))
        over[((rows[:, None] >= np.minimum(was, now)) & (rows[:, None] <= np.maximum(was, now))).any(1)] = True
        stages.extend((*four, end))

    z, order, left, late = (state.q, state.p, state.x_w, state.y), state.order, h, 0.
    k1 = ask(z, order, "k1", late)
    while True:
        part = f"{len(meetings) + 1}:" if meetings else ""
        u, (new, four) = left, advance(z, order, left, k1, late, part)
        # A pair meets in the piece in which it was apart and then touches or is past each other, at the very end of the step too.
        # A pair that touches at the start of a piece has just met: it has to be parting in the order it stands in
        was, now = gaps(z, order), gaps(new, order)
        parting = np.diff(k1.packets["dr"][list(order)]) > 0
        _need((was >= -TOUCH).all() and (parting & (now >= -TOUCH))[was <= TOUCH].all(), "packets out of order")
        who = np.flatnonzero((was > TOUCH) & (now <= TOUCH))
        if len(who):
            # Stop where they meet, let them change places and go on: one step across that moment would only be first order
            _need(len(who) == 1 and len(meetings) < len(order)**2, "more than one meeting at once")
            u, new, four = locate(z, order, left, k1, late, part, new, four, int(who[0]))
            _need(((was > TOUCH) & (gaps(new, order) <= TOUCH)).sum() == 1, "more than one meeting at once")
        end = ask(new, order, part + "end", late + u)
        book(four, end, u, z[3][:, 0], new[3][:, 0])
        z, left, late = new, left - u, late + u
        if not len(who):
            break
        n = int(who[0])
        i, j = order[n:n + 2]
        order = (*order[:n], j, i, *order[n + 2:])
        k1 = ask(z, order, f"{len(meetings) + 2}:k1", late)
        meetings.append(MappingProxyType(dict(meet(s, end, k1, z[3], i, j), t=state.index * h + late)))
        if left <= 0:                                       # they met at the very end of the step
            end = k1
            stages.append(end)
            break
    q, p, w, y = z
    drift = {k: np.where(over, 0., v) if isinstance(v, np.ndarray) else v for k, v in drift.items()}
    text = lambda v: v.hex() if isinstance(v, float) else [i.hex() for i in v] if isinstance(v, tuple) else v
    row = _canon(dict(index=state.index + 1, before=state.sha(), stages=[g.sha() for g in stages], residual={k: max(g.field.residual[k] for g in stages).hex() for k in LIMITS},
                      drift={k: float(np.abs(v).max()).hex() for k, v in drift.items()}, rows_passed=np.flatnonzero(over).tolist(), slope_rate=float(end.field.wall["slope_rate"]).hex(),
                      meetings=[{k: text(v) for k, v in e.items()} for e in meetings], head=state.head))
    after = State(state.identity, state.index + 1, (state.index + 1) * h, _fix(q, (f.n, 2), "q"), _fix(p, (f.n, 2), "p"), float(w), _fix(y, (len(order), 3), "packets"), order,
                  end.field.warm, _sha(row), state.receipt)
    return Trial(frontier(state), after, tuple(stages), tuple(meetings), MappingProxyType(drift), row)


def seams(s, stage):
    """The jumps as the rows hold them: [X'], [N'] and [A] at each packet, from six rows inside it and six outside, a polynomial in 1/r through each six and nothing from the
    packet. nan where another packet or an end of the rows comes in between. To be held against what the packet carries: jump_X, jump_N, jump_A of the stage."""
    m, g, a = s.field.m, stage.field, stage.packets["r"]
    r, read = S._grid(m, s.field.n, s.field.wall)["r"], np.full((len(a), 3), np.nan)
    for i, b in enumerate(a):
        k = int(np.searchsorted(r, b, side="right"))
        others = np.delete(a, i)
        if 8 <= k <= m - 6 and not ((others > r[k - 6]) & (others < r[k + 5])).any():
            (v0, s0), (v1, s1) = (np.linalg.inv(np.vander(t / b * m, 6, increasing=True))[:2] * [[1.], [m / b]] for t in (b - b * b / r[k - 6:k], b - b * b / r[k:k + 6]))
            read[i] = [s1 @ v[k:k + 6] - s0 @ v[k - 6:k] for v in (g.x, g.N1)] + [v1 @ g.A[k:k + 6] - v0 @ g.A[k - 6:k]]
    return read


def junctions(s, stage):
    """Each packet's own balance on the two sides the stage gives it: sqrt(f + V^2) inside less outside, against its rest mass over its radius (G = 1), as a fraction of that.
    It needs no rows, so it also holds where another packet is too near for `seams`. V, f as in `crossing`."""
    k, c = stage.packets, s.columns()[0]
    rad, Xp = k["r"] / k["X"], k["X"] * k["p"]
    U, G = lambda e: -rad * (stage.field.K / 3 - (k["A"] + e * k["jump_A"] / 2) / 2), lambda e: 1 - rad * (k["X_r"] + e * k["jump_X"] / 2)
    rest = np.sqrt(k["E"]**2 - Xp**2)
    V = (U(0) * k["E"] + G(0) * Xp) / rest
    inside, outside = (np.sqrt(G(e)**2 - U(e)**2 + V**2) for e in (-1, 1))
    return (inside - outside) * rad / (c * rest / 2) - 1


def readback(s, stage, q, p, x_w, y, *, probe=2.**-10):
    """H, M and their rates on every row, two ways, as S.readback does it: geometry, matter and packets are moved by their own rates, both ways by `probe`, and nothing is solved again.
    H, M, Hdot, Mdot: the engine's own reader. It knows nothing of packets, so it says something only on the rows in `clear`, whose stencil no packet cuts.
    rows_H, rows_M and their rates: the solve's own rows, kinks and all. A row that a packet is moved over has no rate there, nor has any row whose stencil holds that one: they
    are named in `passed`."""
    from types import SimpleNamespace
    from . import lattice_wall
    from .native_geometry import native_bssn_constraints
    f, g, k = s.field, stage.field, stage.packets
    _need(len(s.roster) > 0, "no packets: use the field-only step's readback")
    r = S._grid(f.m, f.n, f.wall)["r"]
    grid = lattice_wall.LatticeNativeWallGrid(f.m, R, clock="i-w1-face")
    one, mu, zero = np.ones(f.m), np.full(f.n, f.medium), np.zeros(f.m)

    def at(e):
        x, A, K, w = g.x + e * g.Xdot, g.A + e * g.Adot, g.K + e * g.Kdot, x_w + e * g.dx_w
        z, u = np.r_[x, A, K, g.N1, g.Kdot], y + e * np.column_stack([k["dr"], k["dp"], k["dclock"]])
        src = g.source
        for _ in range(2):
            kinks = Kinks(s, z, u, stage.order, src)
            xf = 1 + kinks.shells(0, x, f.n, w)
            src = f.unit * Action(R, g.shell_N, 1 / xf, 1 / xf, mu, zero, f.beta, order=16).point(q + e * g.dq, p + e * g.dp, r, 1 / (1 + x), np.full(f.m, f.medium))
        own = equations(z, src, S._grid(f.m, f.n, f.wall)["ops"], kinks)[0]
        n = SimpleNamespace(a=one, b=one, X=1 + x, Aa=A, K=np.full(f.m, K), Lambda=zero, alpha=1 + g.N1, beta=zero, B=zero)
        c = native_bssn_constraints(lattice_wall.bind(grid, n), n, rho=src[0], radial_momentum_source=src[1], kappa=1.)
        return np.array([c["H"], c["M"], own[:f.m], own[f.m:2 * f.m]])

    now, rate = at(0.), [(at(e) - at(-e)) / (2 * e) for e in (probe, 2 * probe)]
    far = np.abs(r[:, None] - y[:, 0])
    over = (far <= 2 * probe * np.maximum(2., np.abs(k["dr"]))).any(1)          # all that each packet is moved over, and no less than at a speed of 2
    passed = over | np.any([abs(o) @ (1. * over) > 0 for o in S._grid(f.m, f.n, f.wall)["ops"][:3]], axis=0)
    names = ("H", "M", "rows_H", "rows_M")
    return MappingProxyType(dict(zip(names, now), **{f"{a}dot": b for a, b in zip(names, rate[0])}, **{f"{a}dot2": b for a, b in zip(names, rate[1])},
                                 clear=far.min(1) > 3 * R / f.m, passed=passed))


# ---------- checkpoint
def encode(s, state):
    _need(state.identity == s.identity(), "another setting, roster, grid or code")
    d = dict(schema=SCHEMA, identity=state.identity, index=state.index, tau=state.tau.hex(), x_w=state.x_w.hex(), order=list(state.order), head=state.head, receipt=state.receipt,
             state_sha=state.sha(), **{k: getattr(state, k).astype("<f8").tobytes().hex() for k in ("q", "p", "y", "warm")})
    return _canon(dict(data=d, sha256=_sha(_canon(d))))


def resume(s, raw, *, expected):
    """A state from checkpoint bytes, only if it is the frontier the caller already holds from elsewhere."""
    _need(type(raw) is bytes and type(expected) is Frontier, "bytes and a trusted Frontier")
    f = s.field
    try:
        env = json.loads(raw)
        d = env["data"]
        arr = lambda k, shape: _fix(np.frombuffer(bytes.fromhex(d[k]), dtype="<f8").reshape(shape), shape, k)
        _need(env["sha256"] == _sha(_canon(d)) and d["schema"] == SCHEMA, "checkpoint digest or schema")
        _need(d["identity"] == s.identity() == expected.identity, "another setting, roster, grid or code")
        _need(type(d["index"]) is int and all(type(i) is int for i in d["order"]) and sorted(d["order"]) == list(range(len(s.roster))), "checkpoint numbers")
        state = State(d["identity"], d["index"], float.fromhex(d["tau"]), arr("q", (f.n, 2)), arr("p", (f.n, 2)), float.fromhex(d["x_w"]), arr("y", (len(s.roster), 3)), tuple(d["order"]),
                      arr("warm", (3 * f.m + 2,)), d["head"], d["receipt"])
        _need(encode(s, state) == raw, "checkpoint bytes")
    except (KeyError, TypeError, ValueError, AttributeError) as e:
        if isinstance(e, Refused):
            raise
        raise Refused("not a checkpoint") from e
    _need(frontier(state) == expected, "a stale or another frontier")
    return state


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
