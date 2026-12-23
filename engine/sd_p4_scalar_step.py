"""P4 scalar step: the packet step (sd_p4_packet_step.py) with the scalar phi moving. Detached, off by default.

Read the field-only step and the packet step first: same chart, clock, solve, jumps, meetings and limits. Both are imported here, unchanged. With no phi, use them: a phi that is
zero and feels nothing (beta = 0) goes through every line here and leaves the packet step's bits.

phi is a third field on the shells' own basis, in units with 8 pi G = 1: its energy density is (Pi^2 + X^2 phi'^2) / 2. It has no potential of its own and no floor (F30a's declared
choice). It meets the rest only through the medium
    u = medium exp(-2 beta phi)
which stands in the fields' potential, U = S^2/2 + (S^4 + 6 S^2 D^2 + (D^2 - 2u)^2) / 8, and in what a packet weighs, m^2 = bare + pull u (free D: 0, 2; free S in the sea: 1, 3).
One action gives both sides of every exchange, so what one side gets the other gives, in the same sum:
    phi and the fields:     phi's momentum gets   -unit N beta u (D^2 - 2u)
    phi and a packet:       phi's momentum gets   +4 pi c N beta pull u / E at r_a,     the packet's own   +N beta pull u phi' / E
There is no other force, friction or source: the matter is all here, so a beta rho term would count it twice.

At a packet phi' jumps, by -c beta pull u X E / (r_a^2 (m^2 + X^2 L^2 / r_a^2)). Unlike the jumps in X, N and A that one isn't carried as a number on the shells. The packet's push on
phi is a smooth bump eighteen shells wide, and it reads phi with the same bump. A bare delta on the shells would shake the grid as the packet passes, and that noise doesn't get smaller
with the shells where it comes together, at the centre. For the same reason a start puts each packet's own phi round it, moving with it, to the second order (`around`): without it a
front would run out. The rows of the geometry are told where the packet stands: to them the jump is sharp (`OnRows`).

Made-up starts only: no slope receipt covers phi. Not here: a potential for phi, a floor, release, return, cooling, transitions, live entry. Nothing here approves a run.
"""
from dataclasses import dataclass, replace
import json
from math import comb, factorial
import os
from pathlib import Path
from types import MappingProxyType, SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

from . import atomic_io
from . import sd_p4_constrained_step as S
from . import sd_p4_packet_step as T
from .sd_p4_constrained_step import CLOCK, LIMITS, MADE_UP, R, REACH, Frontier, Refused, _canon, _fix, _lock, _need, _sha, frontier
from .sd_p4_packet_step import INNER, OUTER, TOUCH
from .sd_p4_weak_shift import geometry_solver as solver
from .sd_p4_weak_shift.action import Action, basis, shift_basis
from .sd_p4_weak_shift.scaling_proposal import scaled_candidate

SCHEMA = "p4-scalar-step-1"
SPECIES = MappingProxyType(dict(d=(0., 2.), free_s=(1., 3.)))           # bare and pull
WALLS = ("degree 4", "degree 5")                                        # the walls phi was tried on. Any other is refused, whatever the field-only step can do with it
WIDE = 3                                                                # shells to a unit of `bump`, which is six units wide


# ---------- settings and state
@dataclass(frozen=True, slots=True)
class Packet:
    name: str
    count: float                # 8 pi G x particles per unit solid angle
    bare: float                 # m^2 = bare + pull u, for one particle
    pull: float
    L2: float                   # angular momentum squared, per particle


@dataclass(frozen=True, slots=True)
class Settings:
    field: S.Settings           # its beta is phi's coupling, its medium is u where phi = 0
    roster: tuple = ()

    def check(self):
        _need(type(self.field) is S.Settings and type(self.roster) is tuple and all(type(k) is Packet for k in self.roster), "field settings and a tuple of Packets")
        self.field.check()
        _need(self.field.scope.startswith(MADE_UP), "made-up scopes only: no receipt covers phi")
        _need(self.field.wall in WALLS, f"phi was tried on these walls only: {', '.join(WALLS)}")
        for k in self.roster:
            _need(type(k.name) is str and k.name.strip() and all(type(x) is float and np.isfinite(x) for x in (k.count, k.bare, k.pull, k.L2)), "packet: a name and floats")
            _need(k.count >= 0 and k.bare >= 0 and k.pull >= 0 and k.bare + k.pull > 0 and k.L2 >= 0, "packet: count, bare, pull, L2")
        _need(len({k.name for k in self.roster}) == len(self.roster), "packet: one name each")
        return self

    def identity(self):
        self.check()
        code = [_sha(Path(a.__file__).read_bytes()) for a in (T, S)] + [_sha(Path(__file__).read_bytes())]
        return _sha(_canon(dict(schema=SCHEMA, clock=CLOCK, field=self.field.identity(), code=code,
                                roster=[[k.name, k.count.hex(), k.bare.hex(), k.pull.hex(), k.L2.hex()] for k in self.roster])))

    def columns(self):
        return np.array([[k.count, k.bare, k.pull, k.L2] for k in self.roster]).reshape(-1, 4).T

    def medium(self, phi):
        return self.field.medium * np.exp(-2 * self.field.beta * phi)


CARRIED = ("q", "p", "phi", "pi", "y", "warm")


@dataclass(frozen=True, slots=True)
class State:
    identity: str
    index: int
    tau: float
    q: np.ndarray               # S and D on the shells
    p: np.ndarray               # and their canonical momenta
    phi: np.ndarray             # phi on the shells
    pi: np.ndarray              # and its canonical momentum
    x_w: float
    y: np.ndarray               # a row per packet: r, p, own clock
    order: tuple                # who is inside whom, innermost first
    warm: np.ndarray
    head: str

    def sha(self):
        return _sha(_canon([self.identity, self.index, self.tau.hex(), self.x_w.hex(), list(self.order), self.head]) + b"".join(getattr(self, k).tobytes() for k in CARRIED))


@dataclass(frozen=True, slots=True)
class Stage:
    base: T.Stage               # the whole geometry, the fields' and the packets' rates, phi included
    scalar: MappingProxyType    # phi's rates, phi and its flow on the rows, and the power it gives away

    def sha(self):
        return _sha(self.base.sha().encode() + b"".join(k.encode() + b"\0" + np.asarray(v).tobytes() for k, v in sorted(self.scalar.items())))


def scalar_sha(phi, pi):
    return _sha(phi.tobytes() + pi.tobytes())


# ---------- one stage
class NoKinks:
    """In place of T.Kinks where there is no packet."""
    kap, here, dx, ddx, dn, ddn = np.zeros(0), MappingProxyType({}), 0., 0., 0., 0.
    dA = staticmethod(lambda lx: 0.)

    @staticmethod
    def shells(i, d, n, wall):
        return S.to_shells(d, n, wall)


def bump(x):
    """What stands for a packet's delta in phi's equation: a quintic B-spline less a quarter of the cubic one's second difference. It has two smooth derivatives and keeps the first
    three moments."""
    spline = lambda x, k: sum((-1)**j * comb(k + 1, j) * np.maximum(x + (k + 1) / 2 - j, 0.)**k for j in range(k + 2)) / factorial(k)
    return spline(x, 5) - .25 * (spline(x + 1, 3) - 2 * spline(x, 3) + spline(x - 1, 3))


def _points():
    z, w = np.polynomial.legendre.leggauss(8)
    x, w = (np.arange(-3, 3)[:, None] + (1 + z) / 2).ravel(), np.tile(w / 2, 6)
    w = w * bump(x)
    return x, w / w.sum()


BLUR = _points()


def round_packets(n, a):
    """The basis and its slope, averaged round each packet with the same bump: what a packet reads is what it gives, and the slope is the exact change with r_a."""
    x, w = BLUR
    P, G = basis(n, R, (a[:, None] + x * WIDE * R / n).ravel())
    mean = csr_matrix((np.tile(w, len(a)), np.arange(len(a) * len(x)), np.arange(len(a) + 1) * len(x)), shape=(len(a), len(a) * len(x)))
    return mean @ P, mean @ G


def packets_in(s, phi, y):
    """What the packets are where they stand: settings the packet step's own functions can read, with the masses of this moment; the medium and phi' there; the basis there."""
    c, bare, pull, L2 = s.columns()
    if not len(c):
        return SimpleNamespace(field=s.field, columns=lambda: np.zeros((3, 0))), np.zeros(0), np.zeros(0), None
    P, G = round_packets(s.field.n, y[:, 0])
    u = s.medium(P @ phi)
    mass = np.sqrt(bare + pull * u)
    return SimpleNamespace(field=s.field, columns=lambda: np.array([c, mass, L2])), u, G @ phi, P


def kinks_of(s, y, u, X):
    """The jumps in phi' and in phi's flow at each packet. phi itself is continuous along the packet's way, so the two go together. u, X: the medium and the metric there."""
    (c, bare, pull, L2), a, p = s.columns(), y[:, 0], y[:, 1]
    m2 = bare + pull * u + X * X * L2 / a**2
    E = np.sqrt(m2 + X * X * p * p)
    slope = -c * s.field.beta * pull * u * X * E / (m2 * a * a)
    return slope, -slope * X * X * p / E


def next_kinks(s, y, u, K, k, slope, flow, curve, flow_slope):
    """The jumps in phi'' and in the slope of phi's flow at each packet, from phi's own equation on the two sides and from how `kinks_of` changes along the packet's way: that is known
    at every moment. k: what the packets stand in. slope, flow, curve, flow_slope: phi', its flow and their slopes there, means of the two sides. The shift drops out of a slice, so it is
    left out. Then what the two jumps do to the slopes of rho, j and (rho + p_r + 2 p_t) / 2, beyond what a jump in X' does to any field: T.Kinks has that already."""
    (c, bare, pull, L2), a, p = s.columns(), y[:, 0], y[:, 1]
    X, N, E, Xr, Nr, A, dX, dN, dA = (k[i] for i in ("X", "N", "E", "X_r", "N_r", "A", "jump_X", "jump_N", "jump_A"))
    beta, v = s.field.beta, N * X * X * p / E
    force = -Nr * E - N * (X * Xr * (p * p + L2 / a**2) - X * X * L2 / a**3) / E + 1.5 * N * A * p + N * beta * pull * u * slope / E
    u_t, X_t = -2 * beta * u * (N * flow + v * slope), X * N * (K / 3 - A / 2) + v * Xr                              # d/dt along it, as v is r's and force is p's
    m2 = bare + pull * u + X * X * L2 / a**2
    m2_t = pull * u_t + 2 * X * L2 / a**2 * (X_t - X * v / a)
    E_t = (m2_t + 2 * X * p * (p * X_t + X * force)) / (2 * E)
    J, F = kinks_of(s, y, u, X)
    J_t = J * (u_t / u + X_t / X + E_t / E - m2_t / m2 - 2 * v / a)
    F_t = -(X * X * p * J_t + J * X * (2 * p * X_t + X * force)) / E - F * E_t / E
    known = J_t - Nr * F - flow * dN - 1.5 * N * (A * J + slope * dA)
    bend = (F_t - v / N * known - N * K * F - N * X * X * ((2 / a + Nr / N - Xr / X) * J + slope * (dN / N - dX / X))) / (N * X * X - v * v / N)
    flow_bend = (known - v * bend) / N
    side = np.array([[-.5], [.5]])
    f, g, g1, X1 = flow + side * F, slope + side * J, curve + side * bend, Xr + side * dX
    f1 = flow_slope + side * flow_bend - 3 * f * X1 / X
    return bend, flow_bend, np.array([d[1] - d[0] for d in (f * f1 + X * X * g * g1, -f1 * g - f * g1, 2 * f * f1)])


def own(n, a, r):
    """phi round each packet as its bump makes it, for a jump of one in the first slope, and for one in the second: phi, and its slope. phi's flow has the slopes' shapes. Rows of packets,
    columns of r. Outside the bump: a^2 (1 / a - 1 / r) and a^2 / 2 - a^3 / r + a^4 / (2 r^2), nothing inside it."""
    (z, w), h, b = np.polynomial.legendre.leggauss(12), WIDE * R / n, a[:, None]
    x, up_to = (r - b) / h, 0.                              # the bump's integral up to r, with the place to the powers 0, -1, 2, 3, 4 in it
    for lo in range(-3, 3):
        half = (np.clip(x, lo, lo + 1) - lo)[..., None] / 2
        t = lo + half * (1 + z)
        v, at = half * w * bump(t), b[..., None] + t * h
        up_to = up_to + np.array([(v * at**k).sum(-1) for k in (0, -1, 2, 3, 4)])
    one, over, two, three, four = up_to
    return (b * b * (over - one / r), b * b * one / r**2), (two / 2 - three / r + four / (2 * r * r), three / r**2 - four / r**3)


def around(s, y, u, X, more):
    """phi's own start round each packet, moving with it: phi on the shells, and X^-3 x its flow. `more`: what has to come on top of the jumps in phi'' and X^-3 x the flow's slope for
    the second order to be right too. phi stays flat at the wall, and even in r."""
    n, a, (slope, flow) = s.field.n, y[:, 0], kinks_of(s, y, u, X)
    r, flow = (np.arange(n) + .5) * R / n, flow / X**3
    (phi_1, slope_1), (phi_2, slope_2) = own(n, a, r)
    level = a * a / R**2 * np.array([slope, flow]) + (R - a) * a**3 / R**3 * more                      # what the slopes would be at the wall
    return slope @ phi_1 + more[0] @ phi_2 - level[0].sum() * r * r / (2 * R), flow @ slope_1 + more[1] @ slope_2 - level[1].sum() * r * r / R**2


def lacking(y, X, X_r, jump_X, flow, jumps):
    """`more` for `around`: what the wanted jumps (phi', the flow, phi'', the flow's slope) have beyond the ones the first two bring with them."""
    (J, F, bend, flow_bend), a = jumps, y[:, 0]
    return np.array([bend + 2 * J / a, (flow_bend - 3 * (X_r * F + flow * jump_X) / X + 2 * F / a) / X**3])


def stress(A, slope, X):
    """rho, j, p_r, p_t of phi, from its flow along the normal and its slope."""
    a, b = A * A / 2, (X * slope)**2 / 2
    return np.array([a + b, -A * slope, a + b, a - b])


def shift_again(N, X, m, unit, beta, medium, fields):
    """CB2's own shift solve from the velocities (shift_proposal.candidate), with phi beside S and D at its own weight. `fields`: weight, values and wall-clock velocity of each.
    Also how far those velocities come back from the momenta they give."""
    n = len(N)
    t = Action(R, N, 1 / X, 1 / X, medium, np.zeros(m), beta, order=16)
    lu = splu(t.W.tocsc())
    H, rhs = (t.shift_df.T @ t.shift_df.multiply(((2 / 3) * t.w * t.r**2 / t.N)[:, None])).toarray(), np.zeros(m)
    for k, q, v in fields:
        C = (t.P.T @ t.S.multiply((t.w * (t.G @ q))[:, None])).toarray()
        H += k * C.T @ lu.solve(C)
        rhs += k * C.T @ lu.solve(t.M @ v)
    b, _ = scaled_candidate(H, rhs)
    t = Action(R, N, 1 / X, 1 / X, medium, b, beta, order=16)
    q, v = (np.column_stack([f[i] for f in fields]) for i in (1, 2))
    a, g = t.P @ t.solve(t.lift(q, v)), t.G @ q
    return b, t.solve(t.P.T @ (t.w[:, None] * (t.N[:, None] * a + t.B[:, None] * g))) - v


class OnRows:
    """phi's stress on the rows, and its jumps at the packets. To the rows phi's kink is a kink: near a packet its own phi is taken off, just as the shells hold it and hand it to that row,
    and the sharp one put in. The jumps in the stress and in its slope go to T.Kinks. Without either a central difference answers with a sawtooth in A, on every row inside.
    `seen`: what `packets_in` gives. The fields' potential comes in because phi's kink breaks its slope too."""

    def __init__(self, s, q, phi, y, seen):
        m, n = s.field.m, s.field.n
        self.s, self.y, self.k, g = s, y, len(y), S._grid(m, n, s.field.wall)
        self.P, G = g["P"]
        self.slope = G @ phi
        if not self.k:
            return
        _, self.u, self.slope_a, self.Pa = seen
        self.lean = s.field.unit * s.field.beta * self.u * ((self.Pa @ q[:, 1])**2 - 2 * self.u)     # dU / dphi
        r, a = g["r"][:, None], y[:, 0]
        self.out = (r > a) * (a / r)**2
        self.near = i = np.flatnonzero((np.abs(r - a) < (3 * WIDE + 3) * R / n).any(1))              # two shells beyond the bump, so that a row reads nothing of it when it is let go
        j = np.unique(np.r_[self.P[i].indices, G[i].indices])
        (phi_1, slope_1), (phi_2, slope_2) = own(n, a, (j + .5) * R / n)
        sharp = np.array([self.out[i], self.out[i] * (r[i] - a) * a / r[i]])
        self.phi, self.flow = sharp - [G[i][:, j] @ v.T for v in (phi_1, phi_2)], sharp - [self.P[i][:, j] @ v.T for v in (slope_1, slope_2)]
        self.rows, _, self.w = T._near(m, a)

    def __call__(self, flow, X, K, here):
        """From phi's flow on the shells and what the packets stand in: the stress on the rows, its jumps for T.Kinks, and what they are made from."""
        flow_a, slope, flow = self.Pa @ flow if self.k else None, self.slope.copy(), self.P @ flow
        if not self.k:
            return stress(flow, slope, X), None, (slope, flow, np.zeros((5, 0)))
        a, slope_a, (J, F) = self.y[:, 0], self.slope_a, kinks_of(self.s, self.y, self.u, here["X"])
        slope[self.near], flow[self.near] = slope[self.near] + self.phi[0] @ J, flow[self.near] + self.flow[0] @ F
        mean_slope = lambda v, d: (self.w * (v - self.out @ d)[self.rows]).sum(1) - d / a                             # what is left has no jump. The kink taken off falls as 1 / r^2 outside
        bend, flow_bend, slopes = next_kinks(self.s, self.y, self.u, K, here, slope_a, flow_a, mean_slope(slope, J), mean_slope(flow, F))
        slope[self.near], flow[self.near] = slope[self.near] + self.phi[1] @ (bend + 2 * J / a), flow[self.near] + self.flow[1] @ (flow_bend + 2 * F / a)
        up, across = flow_a * F, here["X"]**2 * slope_a * J
        jumps = np.array([up + across, -flow_a * J - slope_a * F, up + across, up - across])
        return stress(flow, slope, X), (jumps, slopes + np.array([[1.], [0.], [-1.]]) * self.lean * J), (slope, flow, np.array([J, F, bend, flow_bend, flow_a]))


def solve_stage(s, q, p, phi, pi, x_w, y, order, warm, tag):
    """T.solve_stage with phi in it. Same unknowns, same rows, same shift solve, same limits."""
    s.check()                                               # callers may come here directly: its refusals hold here too
    f, (c, bare, pull, L2) = s.field, s.columns()
    m, n, unit, beta, a, pr = f.m, f.n, f.unit, f.beta, y[:, 0], y[:, 1]
    _need(np.isfinite(y).all() and np.isfinite([phi, pi]).all() and (not len(a) or a.min() >= INNER * R / m and a.max() <= R - OUTER * R / m), f"stage {tag}: a packet too near the centre or the wall")
    g = S._grid(m, n, f.wall)
    ops, r, face = g["ops"], g["r"], g["ops"][3]
    here, u_a, slope_a, Pa = seen = packets_in(s, phi, y)
    mu, zero, u_row, on_rows = np.full(n, f.medium), np.zeros(m), s.medium(g["P"][0] @ phi), OnRows(s, q, phi, y, seen)

    def sources(z, seen):
        x, _, _, n1, _ = solver.split(z)
        k = T.Kinks(here, z, y, order, *seen) if len(a) else NoKinks
        xf, nf = 1 + k.shells(0, x, n, x_w), 1 + k.shells(1, n1, n, 0.)
        _need(min(xf.min(), nf.min(), (1 + x).min(), (1 + n1).min()) > 0 and np.isfinite(z).all(), "X and N have to stay positive")
        t = Action(R, nf, 1 / xf, 1 / xf, mu, zero, beta, order=16)
        flow = t.solve(pi)
        its, step, made_from = on_rows(flow, 1 + x, float(solver.split(z)[2]), k.here)
        return (0. + unit * t.point(q, p, r, 1 / (1 + x), u_row))[:4] + its, step, t, xf, nf, k, made_from

    def rows(z, src, k):
        e, slopes = T.equations(z, src, ops, k)
        e[2 * m] -= x_w
        return e, slopes

    z, last, src, step = np.array(warm), np.inf, np.zeros((4, m)), None
    for _ in range(25):
        src, step, _, _, _, k, _ = sources(z, (src, step))
        d = np.linalg.solve(solver.jacobian(z, src, ops), -rows(z, src, k)[0])
        z = z + d
        size = float(np.abs(d).max())
        if size <= 1e-15 or (size <= 1e-12 and size > .5 * last):
            break
        last = size
    src, step, t, xf, nf, k, (slope, flow, jumps) = sources(z, (src, step))
    left, (dx, ddx, dn, ddn, dA) = rows(z, src, k)
    left = solver.blocks(left)
    x, A, K, n1, Kd = solver.split(z)
    _need(K < 0, "the branch with K < 0")

    # the shift, as in the packet step, with phi's current beside the fields'
    w = (2 / 3) * t.w * t.r**2 / t.N
    W = (t.shift_df.T @ t.shift_df.multiply(w[:, None])).toarray()
    v, v_phi = t.solve(p), t.solve(pi)
    grad, grad_phi, flow_phi = t.G @ q, t.G @ phi, t.P @ v_phi
    load = -unit * (t.S.T @ (t.w * -((t.P @ v) * grad).sum(1))) + t.S.T @ (t.w * flow_phi * grad_phi)
    b, _ = scaled_candidate(W, load)
    fk = T.packet_shift(nf, xf, a, k.kap)
    t = Action(R, nf, 1 / xf, 1 / xf, mu, b, beta, order=16)
    extra = t.r * fk(t.r)
    t.B, t.u = t.B + extra, s.medium(t.P @ phi)
    e = t.evaluate(q, p)

    # phi: its own wave, and what the fields and the packets give it
    dphi = t.solve(t.P.T @ (t.w * (t.N * flow_phi + t.B * grad_phi)))
    charge = -beta * t.u * ((t.P @ q)[:, 1]**2 - 2 * t.u)                                                               # -dU/dphi
    from_fields = unit * (t.P.T @ (t.w * t.N * charge))
    from_packets = 4 * np.pi * c * k.here["N"] * beta * pull * u_a / k.here["E"] if len(a) else np.zeros(0)
    given = from_fields + (Pa.T @ from_packets if len(a) else 0.)
    dpi = given - t.G.T @ (t.w * (t.N / t.L**2 * grad_phi + t.B * flow_phi))

    # CB2's own solve, from the velocities without the packets' part of the shift
    smooth = lambda v, g: v - t.solve(t.P.T @ ((t.w * extra)[:, None] * g))
    dq = smooth(e["dq"], grad)
    again, miss = shift_again(nf, xf, m, unit, beta, mu, ((unit, q[:, 0], dq[:, 0]), (unit, q[:, 1], dq[:, 1]), (1., phi, smooth(dphi[:, None], grad_phi[:, None])[:, 0])))
    top = max(float(np.abs(b).max()), 1e-300)
    left.update(step=size, shift=float(np.abs(again - b).max()) / top if np.any(load) else 0., velocity=float(np.abs(miss).max()) / max(1., float(np.abs(e["dq"]).max())))
    bad = [i for i in LIMITS if not left[i] <= LIMITS[i]]
    _need(not bad, f"stage {tag}: over its limit in {', '.join(f'{i} {left[i]:.1e}' for i in bad)}")

    X, N, sh = 1 + x, 1 + n1, g["F"][0] @ b + fk(r)
    B = sh * r
    Xdot = X * N * K / 3 - X * (N * A / 2 + sh) + B * dx
    Adot = 2 / 3 * X * X * (N * (ddx - dx / r) / X - (ddn - dn / r) - 2 * dn * dx / X) + N * K * A - 2 / 3 * N * (src[2] - src[3]) + B * dA
    A_w, X_w = float(face @ (r**3 * A)) / R**3, 1 + x_w

    # wall traces, as in the packet step. phi has no slope there either
    val, slo = lambda u: float(g["value"] @ u[-6:]), lambda u: float(g["slope"] @ u[-6:])
    (aw, gw, qw), (aw_phi, gw_phi, phi_w) = ([(o @ h)[0] for o, h in zip((*g["Pw"], g["Pw"][0]), three)] for three in ((v, q, q), (v_phi, phi, phi)))
    j_w = -unit * float(aw @ gw) - float(aw_phi * gw_phi)
    fw1 = float((g["Fw"][1] @ b)[0]) + float(1.5 * nf[-1] * xf[-1]**3 * k.kap.sum() / R**4)
    R_M, delta, U = slo(A) + 3 * val(A) / R - j_w, val(A) - 2 / 3 * R * fw1, float(s.medium(phi_w))
    pot = qw[0]**2 / 2 + (qw[0]**4 + 6 * qw[0]**2 * qw[1]**2 + (qw[1]**2 - 2 * U)**2) / 8
    pr_w = unit * float(aw @ aw / 2 - pot + X_w**2 * (gw @ gw) / 2) + float(aw_phi**2 / 2 + X_w**2 * gw_phi**2 / 2)
    ra = R / X_w
    speed = -ra * (K / 3 - A_w / 2)
    wall = dict(j=j_w, A=A_w, A_fit=val(A), X_slope=slo(x), N_slope=slo(n1), R_M=R_M, delta=delta, slope_rate=slo(Xdot), slope_rate_expected=S.wall_defect(X_w, j_w, R_M, delta),
                q_lean=float(np.abs(S.lean(q)).max()), v_lean=float(np.abs(S.lean(e["dq"])).max()), j_lean=-unit * float(aw @ S.lean(q)), p_r=pr_w, areal_radius=ra, areal_speed=speed,
                mass=ra * speed**2 / 2, power=-.5 * ra**2 * pr_w * speed)
    S.no_current(j_w)

    # the packets: the packet step's force, and phi's
    o = {}
    if len(a):
        o = dict(k.here, r=a, p=pr, f=shift_basis(m, R, a)[0] @ b + fk(a))
        P2, Xa, Na, Ea = pr * pr + L2 / a**2, o["X"], o["N"], o["E"]
        mass = here.columns()[1]
        o["dr"] = Na * Xa**2 * pr / Ea - a * o["f"]
        o["dp"] = -o["N_r"] * Ea - Na * (Xa * o["X_r"] * P2 - Xa**2 * L2 / a**3) / Ea + (o["f"] + 1.5 * Na * o["A"]) * pr + Na * beta * pull * u_a * slope_a / Ea
        o["dclock"] = Na * mass / Ea

    fz = lambda u: _fix(np.asarray(u), np.shape(u), "stage")
    field = S.Stage(tag, S.inputs_sha(q, p, x_w), fz(x), fz(n1), fz(A), float(K), float(Kd), fz(b), fz(xf), fz(nf), fz(src), MappingProxyType({i: left[i] for i in LIMITS}),
                    fz(e["dq"]), fz(e["dp"]), float(X_w * (K / 3 - A_w / 2)), fz(Xdot), fz(Adot), MappingProxyType(wall), fz(z))
    more = dict(of=np.frombuffer(bytes.fromhex(scalar_sha(phi, pi)), dtype=np.uint8), dphi=fz(dphi), dpi=fz(dpi), row=fz(g["P"][0] @ phi), row_slope=fz(slope), row_flow=fz(flow),
                u=fz(u_a), slope=fz(slope_a), jumps=fz(jumps), step=fz(np.concatenate(step) if step else np.zeros((7, 0))), gives=float(-(given @ dphi)), to_fields=float(-(from_fields @ dphi)), to_packets=fz(-from_packets * (Pa @ dphi) if len(a) else np.zeros(0)))
    return Stage(T.Stage(field, MappingProxyType({i: fz(u) for i, u in o.items()}), tuple(order)), MappingProxyType(more))


# ---------- start, step
def _lift(s, q, v, y, g):
    """The fields' canonical momentum for a wanted wall-clock velocity, in the geometry and the whole shift of stage g (or in flat space, no shift, before there is one)."""
    f, n = s.field, s.field.n
    one, mu, zero = np.ones(n), np.full(n, f.medium), np.zeros(f.m)
    if g is None:
        t = Action(R, one, one, one, mu, zero, f.beta, order=16)
    else:
        X, N, c = g.base.field.shell_X, g.base.field.shell_N, s.columns()[0]
        t = Action(R, N, 1 / X, 1 / X, mu, g.base.field.b, f.beta, order=16)
        t.B = t.B + t.r * T.packet_shift(N, X, y[:, 0], c * y[:, 1] * y[:, 0])(t.r)
    return np.asarray(t.lift(q, v))


def initialize(s, q, velocity, phi, phi_flow, packets=(), *, enabled=False):
    """A solved start. `velocity`: of S and D, by the wall's clock. `packets`: (r, p) for each, in the roster's order. X_w = 1, own clocks at 0.
    `phi` and `phi_flow`, X^-3 x its flow along the normal, are the smooth part. The phi round each packet is added here (`around`), so the state's phi is the whole of it."""
    _need(enabled is True, "off by default")
    s.check()
    f, c = s.field, s.columns()[0]
    _need(len(packets) == len(c), "a start for every packet in the roster")
    y = _fix(np.array([[a, b, 0.] for a, b in packets], dtype=float).reshape(-1, 3), (len(c), 3), "packets")
    _need(not len(c) or y[:, 0].min() >= INNER * R / f.m and y[:, 0].max() <= R - OUTER * R / f.m, "a packet too near the centre or the wall")
    q, v = _fix(q, (f.n, 2), "q"), _fix(velocity, (f.n, 2), "velocity")
    phi, phi_flow = _fix(phi, (f.n,), "phi"), _fix(phi_flow, (f.n,), "phi's flow")
    order = tuple(int(i) for i in np.argsort(y[:, 0], kind="stable"))
    _need(len(order) < 2 or np.diff(y[list(order), 0]).min() > TOUCH, "two packets start at one radius")
    one = np.ones(f.n)
    flat = Action(R, one, one, one, one, np.zeros(f.m), f.beta, order=16)

    def whole(g, u, X, more):
        """The momenta and all of phi, from the geometry of g and what the packets stand in."""
        own, flow = around(s, y, u, X, more) if len(c) else (0., 0.)
        return _lift(s, q, v, y, g), phi + own, flat.M @ (phi_flow + flow)
    here, u, _, _ = packets_in(s, phi, y)
    p, full, pi = whole(None, u, np.ones(len(c)), np.zeros((2, len(c))))
    flat.u = s.medium(flat.P @ full)
    energy = f.unit * float(flat.evaluate(q, p)["proper"].sum()) + float((flat.w * stress(flat.P @ flat.solve(pi), flat.G @ full, 1.)[0]).sum())
    energy = energy / (4 / 3 * np.pi * R**3) + 3 * float((c * np.sqrt(here.columns()[1]**2 + y[:, 1]**2 + s.columns()[3] / y[:, 0]**2)).sum()) / R**3
    _need(energy > 0, "no positive energy to set the branch K < 0")
    warm, last = np.zeros(3 * f.m + 2), np.inf
    warm[2 * f.m] = -np.sqrt(3 * energy)
    for i in range(40):
        g = solve_stage(s, q, p, full, pi, 0., y, order, warm, f"start-{i}")
        k, (*jumps, flow_a) = g.base.packets, g.scalar["jumps"]
        new = whole(g, g.scalar["u"], *((k["X"], lacking(y, k["X"], k["X_r"], k["jump_X"], flow_a, jumps)) if len(c) else (None, None)))
        gap = max(float(np.abs(a - b).max()) for a, b in zip(new, (p, full, pi))) / max(1., *(float(np.abs(a).max()) for a in new))
        (p, full, pi), warm = new, g.base.field.warm
        if gap <= 1e-15 or (gap <= 1e-12 and gap > .5 * last):                                     # as small as rounding lets it get
            break
        last = gap
    else:
        raise Refused("the start does not settle")
    ident = s.identity()
    return State(ident, 0, 0., q, _fix(p, (f.n, 2), "p"), _fix(full, (f.n,), "phi"), _fix(pi, (f.n,), "pi"), 0., y, order, _fix(np.array(warm), (3 * f.m + 2,), "warm"),
                 _sha(b"genesis" + ident.encode()))


@dataclass(frozen=True, slots=True)
class Trial:
    before: Frontier
    after: State
    stages: tuple               # four consumed stages and the end one, for every piece of the step
    meetings: tuple             # a receipt for each pair that changed places
    drift: MappingProxyType     # as in the packet step
    row: bytes


def trial(s, state, *, enabled=False, check=None):
    """One step. Returns a candidate and changes nothing, on disk or in `state`. T.trial with phi carried along: same stages, meetings and refusals.

    An optional check(tag, tau, q, p, phi, pi, x_w, y, stage) must return True before each solved stage is used, the ones that look for a meeting and the endpoint included."""
    _need(enabled is True, "off by default")
    _need(type(state) is State and state.identity == s.identity(), "another setting, grid or code")
    _need(check is None or callable(check), "stage check must be callable")
    f, h, stages, warm = s.field, s.field.dt, [], state.warm
    rows, face, count = S._grid(f.m, f.n, f.wall)["r"], np.arange(f.m + 1) * R / f.m, s.columns()[0]
    copy = lambda a: np.frombuffer(a.tobytes(), dtype=a.dtype).reshape(a.shape) if isinstance(a, np.ndarray) else a

    def ask(z, order, tag, late):
        """One solved and checked stage, `late` into the step."""
        nonlocal warm
        q, p, phi, pi, x_w, y = z
        g = solve_stage(s, q, p, phi, pi, x_w, y, order, warm, f"{state.index}:{tag}")
        a, u, k = y[:, 0], g.base.field, g.base.packets
        _need(u.inputs_sha == S.inputs_sha(q, p, x_w) and g.scalar["of"].tobytes().hex() == scalar_sha(phi, pi)
              and (not len(a) or np.array_equal(k["r"], a) and np.array_equal(k["p"], y[:, 1])), "a stage that belongs to other matter")
        push = shift_basis(f.m, R, np.minimum(face, R))[0] @ u.b + T.packet_shift(u.shell_N, u.shell_X, a, count * y[:, 1] * a)(face)
        _need(h * (float((u.shell_N * u.shell_X).max()) + float(np.abs(face * push).max())) <= REACH * R / f.n, "time step past the stable reach of the finest shell")
        if check is not None:
            seen = lambda d: MappingProxyType({i: copy(b) for i, b in d.items()})
            view = Stage(T.Stage(replace(u, **{i: copy(b) for i in u.__slots__ if isinstance(b := getattr(u, i), np.ndarray)}), seen(k), g.base.order), seen(g.scalar))
            try:
                verdict = check(tag, state.index * h + late, *(copy(b) for b in (q, p, phi, pi)), float(x_w), copy(y), view)
            except Exception as exc:
                raise Refused(f"stage check raised at {state.index}:{tag}") from exc
            _need(verdict is True, f"stage check refused at {state.index}:{tag}")
        warm = u.warm
        return g

    def rate(g):
        u, k = g.base.field, g.base.packets
        return u.dq, u.dp, g.scalar["dphi"], g.scalar["dpi"], u.dx_w, np.column_stack([k["dr"], k["dp"], k["dclock"]]) if len(count) else np.zeros((0, 3))

    def advance(z, order, u, k1, late, part):
        """RK4 over a piece u of the step, from its first stage k1."""
        go = lambda g, v: tuple(a + v * b for a, b in zip(z, rate(g)))
        k2 = ask(go(k1, u / 2), order, part + "k2", late + u / 2)
        k3 = ask(go(k2, u / 2), order, part + "k3", late + u / 2)
        k4 = ask(go(k3, u), order, part + "k4", late + u)
        return tuple(a + u / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(z, *map(rate, (k1, k2, k3, k4)))), (k1, k2, k3, k4)

    gaps = lambda z, order: np.diff(z[5][list(order), 0])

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
        mean = lambda v: u / 6 * (v(four[0].base.field) + 2 * v(four[1].base.field) + 2 * v(four[2].base.field) + v(four[3].base.field))
        a, b = four[0].base.field, end.base.field
        for k, d, v in (("X", b.x - a.x, lambda g: g.Xdot), ("A", b.A - a.A, lambda g: g.Adot), ("K", b.K - a.K, lambda g: g.Kdot), ("wall", b.wall["mass"] - a.wall["mass"], lambda g: g.wall["power"])):
            drift[k] = drift[k] + (d - mean(v))
        over[((rows[:, None] >= np.minimum(was, now)) & (rows[:, None] <= np.maximum(was, now))).any(1)] = True
        stages.extend((*four, end))

    z, order, left, late = tuple(getattr(state, k) for k in ("q", "p", "phi", "pi", "x_w", "y")), state.order, h, 0.
    k1 = ask(z, order, "k1", late)
    while True:
        part = f"{len(meetings) + 1}:" if meetings else ""
        u, (new, four) = left, advance(z, order, left, k1, late, part)
        # which step a meeting belongs to, and who may stand where: the packet step's rule
        was, now = gaps(z, order), gaps(new, order)
        parting = np.diff(rate(k1)[5][list(order), 0]) > 0
        _need((was >= -TOUCH).all() and (parting & (now >= -TOUCH))[was <= TOUCH].all(), "packets out of order")
        who = np.flatnonzero((was > TOUCH) & (now <= TOUCH))
        if len(who):
            _need(len(who) == 1 and len(meetings) < len(order)**2, "more than one meeting at once")
            u, new, four = locate(z, order, left, k1, late, part, new, four, int(who[0]))
            _need(((was > TOUCH) & (gaps(new, order) <= TOUCH)).sum() == 1, "more than one meeting at once")
        end = ask(new, order, part + "end", late + u)
        book(four, end, u, z[5][:, 0], new[5][:, 0])
        z, left, late = new, left - u, late + u
        if not len(who):
            break
        n = int(who[0])
        i, j = order[n:n + 2]
        order = (*order[:n], j, i, *order[n + 2:])
        k1 = ask(z, order, f"{len(meetings) + 2}:k1", late)
        meetings.append(MappingProxyType(dict(T.meet(s, end.base, k1.base, z[5], i, j), t=state.index * h + late)))
        if left <= 0:                                       # they met at the very end of the step
            end = k1
            stages.append(end)
            break
    q, p, phi, pi, w, y = z
    drift = {k: np.where(over, 0., v) if isinstance(v, np.ndarray) else v for k, v in drift.items()}
    text = lambda v: v.hex() if isinstance(v, float) else [i.hex() for i in v] if isinstance(v, tuple) else v
    row = _canon(dict(index=state.index + 1, before=state.sha(), stages=[g.sha() for g in stages], residual={k: max(g.base.field.residual[k] for g in stages).hex() for k in LIMITS},
                      drift={k: float(np.abs(v).max()).hex() for k, v in drift.items()}, rows_passed=np.flatnonzero(over).tolist(), slope_rate=float(end.base.field.wall["slope_rate"]).hex(),
                      meetings=[{k: text(v) for k, v in e.items()} for e in meetings], head=state.head))
    after = State(state.identity, state.index + 1, (state.index + 1) * h, _fix(q, (f.n, 2), "q"), _fix(p, (f.n, 2), "p"), _fix(phi, (f.n,), "phi"), _fix(pi, (f.n,), "pi"), float(w),
                  _fix(y, (len(order), 3), "packets"), order, end.base.field.warm, _sha(row))
    return Trial(frontier(state), after, tuple(stages), tuple(meetings), MappingProxyType(drift), row)


def readback(s, stage, q, p, phi, pi, x_w, y, *, probe=2.**-10):
    """H, M and their rates on every row, two ways, as T.readback does it, with phi moved by its own rates too. Nothing is solved again.
    H, M, Hdot, Mdot: the engine's own reader. It knows nothing of packets, so it says something only on the rows in `clear`, whose stencil no packet cuts.
    rows_H, rows_M and their rates: the solve's own rows, kinks and all. A row that a packet is moved over has no rate there, nor has any row whose stencil holds that one: they
    are named in `passed`."""
    from . import lattice_wall
    from .native_geometry import native_bssn_constraints
    f, g, k = s.field, stage.base.field, stage.base.packets
    own_grid = S._grid(f.m, f.n, f.wall)
    r, Pr = own_grid["r"], own_grid["P"][0]
    grid = lattice_wall.LatticeNativeWallGrid(f.m, R, clock="i-w1-face")
    one, mu, zero, moves = np.ones(f.m), np.full(f.n, f.medium), np.zeros(f.m), len(y) > 0

    def at(e):
        x, A, K, w = g.x + e * g.Xdot, g.A + e * g.Adot, g.K + e * g.Kdot, x_w + e * g.dx_w
        z, u = np.r_[x, A, K, g.N1, g.Kdot], y + e * np.column_stack([k["dr"], k["dp"], k["dclock"]]) if moves else y
        fields, v, flow = q + e * g.dq, phi + e * stage.scalar["dphi"], pi + e * stage.scalar["dpi"]
        here, *_ = seen = packets_in(s, v, u)
        on_rows, src, step = OnRows(s, fields, v, u, seen), g.source, (stage.scalar["step"][:4], stage.scalar["step"][4:])
        for _ in range(2):
            kinks = T.Kinks(here, z, u, stage.base.order, src, step) if moves else NoKinks
            xf = 1 + kinks.shells(0, x, f.n, w)
            t = Action(R, g.shell_N, 1 / xf, 1 / xf, mu, zero, f.beta, order=16)
            its, step, _ = on_rows(t.solve(flow), 1 + x, float(K), kinks.here)
            src = f.unit * t.point(fields, p + e * g.dp, r, 1 / (1 + x), s.medium(Pr @ v))[:4] + its
        own = T.equations(z, src, own_grid["ops"], kinks)[0]
        n = SimpleNamespace(a=one, b=one, X=1 + x, Aa=A, K=np.full(f.m, K), Lambda=zero, alpha=1 + g.N1, beta=zero, B=zero)
        c = native_bssn_constraints(lattice_wall.bind(grid, n), n, rho=src[0], radial_momentum_source=src[1], kappa=1.)
        return np.array([c["H"], c["M"], own[:f.m], own[f.m:2 * f.m]])

    now, rate = at(0.), [(at(e) - at(-e)) / (2 * e) for e in (probe, 2 * probe)]
    far = np.abs(r[:, None] - y[:, 0])
    over = (far <= 2 * probe * np.maximum(2., np.abs(k["dr"]))).any(1) if moves else np.zeros(f.m, bool)
    passed = over | np.any([abs(o) @ (1. * over) > 0 for o in own_grid["ops"][:3]], axis=0)
    names = ("H", "M", "rows_H", "rows_M")
    return MappingProxyType(dict(zip(names, now), **{f"{a}dot": b for a, b in zip(names, rate[0])}, **{f"{a}dot2": b for a, b in zip(names, rate[1])},
                                 clear=(far > 3 * R / f.m).all(1), passed=passed))


# ---------- checkpoint
def encode(s, state):
    _need(state.identity == s.identity(), "another setting, roster, grid or code")
    d = dict(schema=SCHEMA, identity=state.identity, index=state.index, tau=state.tau.hex(), x_w=state.x_w.hex(), order=list(state.order), head=state.head, state_sha=state.sha(),
             **{k: getattr(state, k).astype("<f8").tobytes().hex() for k in CARRIED})
    return _canon(dict(data=d, sha256=_sha(_canon(d))))


def resume(s, raw, *, expected):
    """A state from checkpoint bytes, only if it is the frontier the caller already holds from elsewhere. Without phi or its momentum it is no checkpoint."""
    _need(type(raw) is bytes and type(expected) is Frontier, "bytes and a trusted Frontier")
    f, k = s.field, len(s.roster)
    try:
        env = json.loads(raw)
        d = env["data"]
        arr = lambda name, *shape: _fix(np.frombuffer(bytes.fromhex(d[name]), dtype="<f8").reshape(shape), shape, name)
        _need(env["sha256"] == _sha(_canon(d)) and d["schema"] == SCHEMA, "checkpoint digest or schema")
        _need(d["identity"] == s.identity() == expected.identity, "another setting, roster, grid or code")
        _need(type(d["index"]) is int and all(type(i) is int for i in d["order"]) and sorted(d["order"]) == list(range(k)), "checkpoint numbers")
        state = State(d["identity"], d["index"], float.fromhex(d["tau"]), arr("q", f.n, 2), arr("p", f.n, 2), arr("phi", f.n), arr("pi", f.n), float.fromhex(d["x_w"]), arr("y", k, 3),
                      tuple(d["order"]), arr("warm", 3 * f.m + 2), d["head"])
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
