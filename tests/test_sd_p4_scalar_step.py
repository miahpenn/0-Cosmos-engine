"""phi on the P4 packet step (engine/sd_p4_scalar_step.py). Made-up data only, on small grids. What decides: the packet step's own bits, the main engine's own scalar system, exact
solutions in flat space, one Hamiltonian, and a second code (research/sd_p4_phi/reference.py)."""
from dataclasses import replace
import json
import os
from pathlib import Path
import subprocess
import sys
from types import MappingProxyType, SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from engine import atomic_io, lattice_wall, scalar_system, sd_p4_constrained_step as field_only, sd_p4_packet_step as packets_only, sd_p4_scalar_step as step
from engine.model_constants import KAPPA
from engine.sd_p4_weak_shift.action import Action, basis
from engine.sd_p4_zero_step import _mass

ROOT = Path(__file__).resolve().parents[1]
UNIT = KAPPA * .001
D, S = step.Packet("D", 1 / 64, *step.SPECIES["d"], 0.), step.Packet("S", 1 / 128, *step.SPECIES["free_s"], 0.)
NEAR = ((3.74, .9), (3.88, -.6))                            # they meet 0.17 in, in the third step of 1/16


def setting(roster=(D, S), m=24, n=None, dt=1 / 16, beta=-.04, unit=UNIT, scope="made up", wall="degree 4"):
    return step.Settings(field_only.Settings(m, n or 4 * m, dt, unit, 1., beta, scope, wall), roster)


def shells(n):
    return (np.arange(n) + .5) * 12 / n


def bump(r, centre, half):
    return np.maximum(0, 1 - ((r - centre) / half)**2)**4


def matter(n):
    """S and D and their velocities, as in the packet step's tests."""
    b = bump(shells(n), 3.6, 2.4)
    return np.column_stack([-.045 * b, np.sqrt(2) + .035 * b]), np.column_stack([.025 * b, -.02 * b])


def sea(n):
    return np.column_stack([np.zeros(n), np.full(n, np.sqrt(2))]), np.zeros((n, 2))


def wave(n, a=.02, v=.5):
    b = a * bump(shells(n), 4.5, 2.2)
    return b, v * b


def begin(s, fields=matter, phi=wave, packets=NEAR):
    return step.initialize(s, *fields(s.field.n), *phi(s.field.n), packets, enabled=True)


def go(s, x, steps):
    out = []
    for _ in range(steps):
        out.append(step.trial(s, x, enabled=True))
        x = out[-1].after
    return x, out


def solved(s, x, tag="one"):
    return step.solve_stage(s, x.q, x.p, x.phi, x.pi, x.x_w, x.y, x.order, x.warm, tag)


@pytest.fixture(scope="module")
def met():
    """Four steps with everything moving. The two packets meet in the third."""
    s = setting()
    x = begin(s)
    return (s, x, *go(s, x, 4))


# ---------- without phi it is the packet step
@pytest.mark.parametrize("roster, packets, wall", (((D, S), NEAR, "degree 4"), ((D, S), NEAR, "degree 5"), ((), (), "degree 4")))
def test_a_silent_phi_leaves_the_packet_steps_bits(roster, packets, wall):
    """phi zero and feeling nothing goes through every line here, through a meeting too, and every state and stage record is the packet step's (or, with no packet, the field-only one's)."""
    s, none = setting(roster, beta=0., wall=wall), lambda n: (np.zeros(n), np.zeros(n))
    old = packets_only.Settings(s.field, tuple(packets_only.Packet(k.name, k.count, float(np.sqrt(k.bare + k.pull)), k.L2) for k in roster))
    x, z = begin(s, phi=none, packets=packets), packets_only.initialize(old, *matter(s.field.n), packets, enabled=True)
    same = lambda: all(getattr(x, k).tobytes() == getattr(z, k).tobytes() for k in ("q", "p", "y", "warm")) and x.x_w == z.x_w and not x.phi.any() and not x.pi.any()
    assert same()
    meetings = 0
    for _ in range(4):
        t, u = step.trial(s, x, enabled=True), packets_only.trial(old, z, enabled=True)
        x, z = t.after, u.after
        meetings += len(t.meetings)
        assert same() and [g.base.sha() for g in t.stages] == [g.sha() for g in u.stages] and [dict(e) for e in t.meetings] == [dict(e) for e in u.meetings]
    assert meetings == (1 if roster else 0)


# ---------- held against the main engine's own scalar system
def off_the_main_engine(m, monkeypatch):
    """One stage without packets, phi strongly coupled so that every term shows. The main engine's scalar_rhs_arrays and scalar_projection on this stage's own geometry, against the
    stage's rates and sources. Its lambda is KAPPA / unit, which scales S and D by 1 / sqrt(lambda). It has a potential for phi (off here) and keeps the floor -u^2 / 2 lambda, which this
    step leaves out: put back by hand below."""
    s = setting((), m=m, n=12 * m, beta=-.4)
    x = begin(s, packets=())
    g, f, n = solved(s, x), s.field, s.field.n
    k, lam, u = g.base.field, KAPPA / f.unit, f.medium
    for name, v in dict(SD_QUARTIC_LAMBDA=lam, BETA_S=0., BETA_D=f.beta, V0=0.).items():
        monkeypatch.setattr(scalar_system, name, v)
    r, P = field_only._grid(m, n, f.wall)["r"], field_only._grid(m, n, f.wall)["P"][0]
    B = r * (field_only._grid(m, n, f.wall)["F"][0] @ k.b)
    one, X = np.ones(m), 1 + k.x
    geometry = SimpleNamespace(a=one, b=one, X=X, alpha=1 + k.N1, beta=B, K=np.full(m, k.K))
    fine = lambda v, e, w: 1 + field_only.to_shells(v + e * w, n, x.x_w + e * k.dx_w)
    flow = lambda e: Action(12., k.shell_N, 1 / fine(k.x, e, k.Xdot), 1 / fine(k.x, e, k.Xdot), np.ones(n), np.zeros(m), f.beta).solve(
        np.column_stack([x.p + e * k.dp, x.pi + e * g.scalar["dpi"]]))
    now, rate = P @ flow(0.), (P @ flow(1e-4) - P @ flow(-1e-4)) / 2e-4
    big = np.array([lam**-.5, lam**-.5, 1.])
    q, dq = P @ np.column_stack([x.q, x.phi]), P @ np.column_stack([k.dq, g.scalar["dphi"]])
    fields = scalar_system.ScalarFields(*(v for i in range(3) for v in (big[i] * q[:, i], big[i] * now[:, i])))
    grid = lattice_wall.LatticeNativeWallGrid(m, 12., clock="i-w1-face")
    bound = lattice_wall.bind(grid, SimpleNamespace(**vars(geometry), Aa=k.A, Lambda=0 * r, B=0 * r))
    e = scalar_system.scalar_rhs_arrays(bound, geometry, fields)
    med = u * np.exp(-2 * f.beta * q[:, 2])
    inner = slice(0, m - 3)                                 # the main grid's wall closure is not this step's
    their = [e.S, e.PS, e.D, e.PD, e.phi, e.Pi - (1 + k.N1) * KAPPA * -2 * f.beta * med**2 / lam]       # less N x d/dphi of the floor's u^2 / 2 lambda
    mine = [big[i // 2] * (dq if i % 2 == 0 else rate)[:, i // 2] for i in range(6)]
    rho, pr, pt, j = scalar_system.scalar_projection(bound, geometry, fields)
    floor = med**2 / (2 * lam)
    their += [KAPPA * v for v in (rho + floor, j, pr - floor, pt - floor)]
    mine += list(k.source)
    return {name: float(np.abs(a - b)[inner].max() / np.abs(b).max()) for name, a, b in
            zip(("S", "flow of S", "D", "flow of D", "phi", "flow of phi", "rho", "j", "p_r", "p_t"), mine, their)}


def test_every_rate_and_source_is_the_main_engines(monkeypatch):
    coarse, fine = off_the_main_engine(32, monkeypatch), off_the_main_engine(64, monkeypatch)
    assert max(fine.values()) < 8e-3 and all(fine[k] < coarse[k] / 3.5 for k in fine), (coarse, fine)


@pytest.mark.parametrize("species", ("d", "free_s"))
def test_a_packet_weighs_and_feels_what_the_engines_does(species):
    """_mass(species, u, beta) gives the mass and the charge beta x (D's share), with d ln m / dphi = -charge."""
    bare, pull = step.SPECIES[species]
    for u in (.9, 1., 1.0144):
        m, charge = _mass(species, u, -.04)
        assert np.sqrt(bare + pull * u) == pytest.approx(m, rel=1e-15)
        assert -.04 * pull * u / m**2 == pytest.approx(charge, rel=1e-15)
    P, _ = step.round_packets(96, np.array([3.]))
    s = setting((replace(D, bare=bare, pull=pull),), beta=-.4)
    here = lambda e: step.packets_in(s, np.full(96, .3 + e), np.array([[3., 0., 0.]]))[0].columns()[1][0]
    assert (here(1e-5) - here(-1e-5)) / 2e-5 / here(0.) == pytest.approx(-_mass(species, np.exp(.24), -.4)[1], rel=1e-8)


# ---------- one Hamiltonian
def test_what_one_side_gets_the_other_gives(met):
    """Freeze a stage's geometry. Then all of phi's rates and phi's part of the force on a packet are the slopes of one energy: the fields', phi's and the packets'."""
    s = setting(beta=-.4)
    x = begin(s)
    g, f, n = solved(s, x), s.field, s.field.n
    k, p, r = g.base.field, g.base.packets, x.y[:, 0]
    c, bare, pull, L2 = s.columns()

    def energy(phi, pi, a):
        t = Action(12., k.shell_N, 1 / k.shell_X, 1 / k.shell_X, np.ones(n), k.b, f.beta)
        t.B = t.B + t.r * packets_only.packet_shift(k.shell_N, k.shell_X, r, c * x.y[:, 1] * r)(t.r)
        t.u = s.medium(t.P @ phi)
        A, G = t.P @ t.solve(pi), t.G @ phi
        own = (t.w * (t.N * (A * A + (k.shell_X[t.i] * G)**2) / 2 + t.B * A * G)).sum()
        m2 = bare + pull * s.medium(step.round_packets(n, a)[0] @ phi)
        E = np.sqrt(m2 + p["X"]**2 * (x.y[:, 1]**2 + L2 / r**2))
        return f.unit * t.evaluate(x.q, x.p)["H"].sum() + own + 4 * np.pi * (c * p["N"] * E).sum()
    rng, h = np.random.default_rng(7), shells(n)
    for _ in range(3):
        a, b = (sum(rng.normal() * np.cos(j * np.pi * h / 12) for j in range(6)) for _ in range(2))
        w = Action(12., *(np.ones(n),) * 4, np.zeros(f.m), f.beta).M @ b
        slope = (energy(x.phi + 1e-4 * a, x.pi + 1e-4 * w, r) - energy(x.phi - 1e-4 * a, x.pi - 1e-4 * w, r)) / 2e-4
        assert g.scalar["dphi"] @ w - g.scalar["dpi"] @ a == pytest.approx(slope, rel=1e-6)
    P2 = x.y[:, 1]**2 + L2 / r**2
    rest = -p["N_r"] * p["E"] - p["N"] * (p["X"] * p["X_r"] * P2 - p["X"]**2 * L2 / r**3) / p["E"] + (p["f"] + 1.5 * p["N"] * p["A"]) * x.y[:, 1]
    for i in range(2):
        e = 1e-4 * (np.arange(2) == i)
        push = -(energy(x.phi, x.pi, r + e) - energy(x.phi, x.pi, r - e)) / 2e-4 / (4 * np.pi * c[i])
        assert p["dp"][i] - rest[i] == pytest.approx(push, rel=1e-6)
    # and the books: what phi gives away is what the fields and the packets take
    for t in met[3]:
        for g in t.stages:
            z = g.scalar
            assert z["gives"] == pytest.approx(z["to_fields"] + z["to_packets"].sum(), rel=1e-12) and z["gives"] != 0


# ---------- exact solutions
def test_phi_alone_is_a_wave_in_flat_space():
    """phi feeling nothing and too small to bend anything: r phi = the two halves of the start, one going out and one coming in."""
    s = setting((), m=16, n=128, dt=1 / 16, beta=0.)
    start = lambda r: 1e-5 * bump(r, 4., 3.)
    x, _ = go(s, begin(s, fields=sea, phi=lambda n: (start(shells(n)), np.zeros(n)), packets=()), 24)
    r, t = shells(128), 1.5
    exact = ((r + t) * start(r + t) + (r - t) * start(np.abs(r - t))) / (2 * r)
    assert np.abs(x.phi - exact).max() < 5e-4 * 1e-5 and np.abs(x.phi - start(r)).max() > 5e-6


def test_a_light_packet_goes_as_the_exact_wave_pushes_it():
    """Packets that count for nothing, so they neither weigh nor push, in a wave known exactly: dr/dt = p/E, dp/dt = beta pull u phi' / E, E^2 = bare + pull u + p^2."""
    beta, amp = -500., 2e-6
    s = setting((replace(D, count=0.), replace(S, count=0.)), m=16, n=192, dt=1 / 32, beta=beta, unit=1e-12)
    f = lambda r: amp * bump(r, 4.5, 3.)
    g = lambda z: z * f(np.abs(z)) / 2                      # odd in z, so it's smooth through the centre
    phi = lambda r, t: (g(r + t) + g(r - t)) / r
    slope = lambda r, t: (phi(r + 1e-4, t) - phi(r - 1e-4, t)) / 2e-4
    x, _ = go(s, begin(s, fields=sea, phi=lambda n: (f(shells(n)), np.zeros(n)), packets=((3.6, .5), (5.2, -.3))), 32)
    for i, k in enumerate(s.roster):
        def law(t, z):
            u = np.exp(-2 * beta * phi(z[0], t))
            E = np.sqrt(k.bare + k.pull * u + z[1]**2)
            return [z[1] / E, beta * k.pull * u * slope(z[0], t) / E, np.sqrt(k.bare + k.pull * u) / E]
        start = ((3.6, .5), (5.2, -.3))[i]
        end = solve_ivp(law, (0, 1.), [*start, 0.], rtol=1e-11, atol=1e-13, method="DOP853").y[:, -1]
        free = start[0] + start[1] / np.sqrt(k.bare + k.pull + start[1]**2)
        assert abs(end[1] - start[1]) > 3e-4 and abs(end[0] - free) > 1e-4
        assert np.abs(x.y[i] - end).max() < 2e-7, (x.y[i], end)


@pytest.mark.parametrize("name, field, square, share, v", (("a D ring", 1, 2., 1., 1e-4), ("a D ring", 1, 2., 1., -1e-4), ("an S ring in the sea", 0, 4., .75, 1e-4)))
def test_over_a_cycle_a_ring_pulls_as_particles_would(name, field, square, share, v):
    """A small uniform ring, over whole periods: its mean push on phi is beta x share x its energy density, what particles with that charge give (model_constants: f = 1 for D,
    3u / (1 + 3u) for S in the sea). phi moving up or down only turns the sign of the power."""
    beta, amp = -.04, .01
    s = setting((), m=8, n=32, dt=float(2 * np.pi / np.sqrt(square) / 32), beta=beta, unit=1e-6)
    q, _ = sea(32)
    q[:, field] += amp
    q[:, 1] -= (field == 0) * 9 * np.sqrt(2) / 28 * amp**2  # where S's own ring keeps D, so that D has no ring of its own
    x = step.initialize(s, q, 0 * q, np.zeros(32), np.full(32, v), enabled=True)
    before = x.pi.sum()
    x, out = go(s, x, 32)
    rho, volume, time = 1e-6 * square * amp**2 / 2, 4 / 3 * np.pi * 12**3, 32 * s.field.dt
    assert (x.pi.sum() - before) / time / volume == pytest.approx(beta * share * rho, rel=2e-2)
    assert np.sign(np.mean([t.stages[0].scalar["to_fields"] for t in out])) == np.sign(-beta * v)


def test_a_coasting_packets_next_jumps_are_the_exact_ones():
    """Flat space, no wave, a shell at constant speed v: r phi is one wave out and one wave in, so phi'' jumps by (4 v^2 - 2) / (1 - v^2) and the flow's slope by -2 v^3 / (1 - v^2), times
    the jump in phi' over r_a."""
    s, y, none = setting((D,), beta=-.4), np.array([[3.1, .7, 0.]]), np.zeros(1)
    E = np.sqrt(2 + .49)
    flat = dict(X=none + 1, N=none + 1, E=none + E, **{k: none for k in ("X_r", "N_r", "A", "jump_X", "jump_N", "jump_A")})
    J, F = step.kinks_of(s, y, none + 1, none + 1)
    bend, flow_bend, slopes = step.next_kinks(s, y, none + 1, 0., flat, none, none, none, none)
    v = .7 / E
    assert F == pytest.approx(-v * J, rel=1e-14)
    assert bend == pytest.approx((4 * v * v - 2) / (1 - v * v) * J / 3.1, rel=1e-12) and flow_bend == pytest.approx(-2 * v**3 / (1 - v * v) * J / 3.1, rel=1e-12)
    assert np.abs(slopes).max() < 1e-20                    # with nothing on either side the products of the two jumps are the same on both


def test_a_packet_carries_the_kink_its_charge_makes():
    """phi' jumps by -c beta pull u X E / (r_a^2 m^2) at a packet (L = 0): read from phi on the shells, nine to sixteen on each side, clear of the bump.
    And phi'' as the step says."""
    s = setting((D,), m=16, n=384, dt=1 / 48)
    x, _ = go(s, begin(s, fields=sea, phi=lambda n: (np.zeros(n), np.zeros(n)), packets=((3.7, .5),)), 44)
    g, r, a = solved(s, x), shells(384), x.y[0, 0]
    i, k, u = int(np.searchsorted(r, a)), g.base.packets, g.scalar["u"][0]
    side = lambda k: np.polyfit(r[k] - a, x.phi[k], 3)[1:3]
    curve, slope = side(slice(i + 9, i + 17)) - side(slice(i - 17, i - 9))
    want = D.count * .04 * D.pull * u * k["X"][0] * k["E"][0] / (a**2 * (D.bare + D.pull * u))
    assert a > 3.95 and slope == pytest.approx(want, rel=5e-3) and g.scalar["jumps"][0, 0] == pytest.approx(want, rel=1e-12)
    assert 2 * curve == pytest.approx(g.scalar["jumps"][2, 0], rel=5e-2)


# ---------- refinement and the second code
def test_fourth_order_in_time_across_a_meeting():
    """Everything moving, the step halved twice, a meeting inside. The packets read 24 coarse rows here, and that is what is left of their error: no more than twice it is without phi."""
    run = lambda h, **kw: (lambda s: go(s, begin(s, **({} if not kw else dict(phi=lambda n: (np.zeros(n), np.zeros(n))))), round(.25 / h))[0])(setting(dt=h, **kw))
    ends, silent = [run(h) for h in (1 / 16, 1 / 32, 1 / 64)], [run(h, beta=0.) for h in (1 / 32, 1 / 64)]
    gap = lambda a, b: (np.abs(a.phi - b.phi).max(), np.abs(a.q - b.q).max(), np.abs(a.y - b.y).max())
    coarse, fine, own = gap(ends[0], ends[1]), gap(ends[1], ends[2]), gap(*silent)
    order = np.log2(np.array(coarse[:2]) / fine[:2])
    assert (order > 3.5).all() and fine[2] < 2 * own[2], (order, fine, own)


def reference():
    sys.path.insert(0, str(ROOT / "research/sd_p4_phi"))
    try:
        import compare
        import reference
    finally:
        sys.path.pop(0)
    return compare, reference


def test_against_a_second_code():
    """Half a unit of time with everything moving and a meeting in it, ten times the usual coupling, one packet going round as well: research/sd_p4_phi/reference.py shares nothing
    with the engine."""
    compare, second = reference()
    s = setting((D, replace(S, L2=2.)), m=32, n=384, dt=1 / 48, beta=-.4)
    pulses = lambda r: np.array([-.045 * bump(r, 3.6, 2.4), np.sqrt(2) + .035 * bump(r, 3.6, 2.4), .02 * bump(r, 4.5, 2.2)])
    flows = lambda r: np.array([.025 * bump(r, 3.6, 2.4), -.02 * bump(r, 3.6, 2.4), .02 * bump(r, 4.5, 2.2)])
    one, r = np.ones(384), shells(384)
    momentum = np.asarray(Action(12., one, one, one, one, np.zeros(32), -.4).M @ flows(r)[:2].T)
    x = compare.start(step, s, pulses(r)[:2].T.copy(), momentum, pulses(r)[2], flows(r)[2], NEAR)
    packets = [[3.74, .9, 1 / 128, 0., 2., 0.], [3.88, -.6, 1 / 256, 1., 3., 2.]]
    # the jumps in phi'' and in the slope of phi's momentum density at the start: this step's formula, and one worked out from the other code's equations
    g, (curve, tilt) = solved(s, x), second.run(600, 96, UNIT, -.4, .5, pulses, flows, packets, None)[0]
    k, (_, F, bend, flow_bend, flow) = g.base.packets, g.scalar["jumps"]
    assert bend == pytest.approx(curve, rel=2e-3)
    assert (flow_bend - 3 * (k["X_r"] * F + flow * k["jump_X"]) / k["X"]) / k["X"]**3 == pytest.approx(tilt, rel=1e-2)
    x, out = go(s, x, 24)
    g = solved(s, x)
    T, met_, _ = second.run(600, 96, UNIT, -.4, .5, pulses, flows, packets)
    zero, end = basis(384, 12., np.array([0.]))[0], T[-1]
    off = dict(X=abs(1 + x.x_w - end[1]), K=abs(g.base.field.K - end[3]), S=abs((zero @ x.q)[0, 0] - end[4]), D=abs((zero @ x.q)[0, 1] - np.sqrt(2) - end[5]), phi=abs((zero @ x.phi)[0] - end[6]),
               N=abs((9 * g.base.field.N1[0] - g.base.field.N1[1]) / 8 - end[7]), packets=np.abs(np.column_stack([x.y, x.y[:, 0] / g.base.packets["X"], g.scalar["u"]]).ravel() - end[8:]).max(),
               meeting=abs([e for t in out for e in t.meetings][0]["t"] - met_[0, 0]))
    moved = np.abs(T[-1] - T[0])
    assert moved[8] > .2 and moved[9] > 2e-3 and max(off.values()) < 6e-6 and off["phi"] < 1e-7, off


def constraints(m, **kw):
    s = setting(m=m, n=12 * m, dt=1 / (2 * m), **kw)
    x = begin(s, packets=((2.9, .9), (4.1, -.6)))
    g = solved(s, x)
    c = step.readback(s, g, x.q, x.p, x.phi, x.pi, x.x_w, x.y)
    top = lambda k, w: np.abs(c[k][w]).max()
    a, w = c["clear"], ~c["passed"]
    return dict(H=top("rows_H", w), M=top("rows_M", w), engine_H=top("H", a), Hdot=top("Hdot", a), Mdot=top("Mdot", a), rows_Hdot=top("rows_Hdot", w), rows_Mdot=top("rows_Mdot", w))


def test_the_constraints_and_their_rates_are_read_back():
    coarse, fine = constraints(32), constraints(64)
    assert fine["H"] < 1e-14 and fine["M"] < 1e-16 and fine["engine_H"] < 2e-9
    assert all(fine[k] < coarse[k] / 6 for k in ("Hdot", "Mdot", "rows_Hdot", "rows_Mdot")) and fine["rows_Hdot"] < 5e-6, (coarse, fine)


# ---------- planted faults
def test_planted_kink_left_off_the_rows(monkeypatch):
    """The jumps of phi's stress at the packets kept from the rows, one of which stands next to a packet here: a sawtooth in H' on the rows inside."""
    right = constraints(64)

    class Blunt(step.OnRows):
        def __call__(self, flow, X, K, here):
            flow = self.P @ flow
            return step.stress(flow, self.slope, X), (np.zeros((4, self.k)), np.zeros((3, self.k))), (self.slope, flow, np.zeros((5, self.k)))
    monkeypatch.setattr(step, "OnRows", Blunt)
    assert constraints(64)["rows_Hdot"] > 5 * right["rows_Hdot"]


def test_planted_blur_left_on_the_rows(monkeypatch):
    """The same with the jumps handed over, but a row in a bump left with what the shells hold there. Ten times the usual coupling, so that it shows."""
    right = constraints(64, beta=-.4)

    class Blurred(step.OnRows):
        def __init__(self, *a):
            super().__init__(*a)
            self.phi, self.flow = 0 * self.phi, 0 * self.flow
    monkeypatch.setattr(step, "OnRows", Blurred)
    assert constraints(64, beta=-.4)["rows_Hdot"] > 5 * right["rows_Hdot"]


def test_planted_one_sided_exchange(monkeypatch):
    """The packets feel phi but don't push it: the one-Hamiltonian test sees it."""
    real = step.packets_in
    def deaf(s, phi, y):
        here, u, slope, P = real(s, phi, y)
        return here, u, slope, 0 * P
    monkeypatch.setattr(step, "packets_in", deaf)
    s = setting(beta=-.4)
    with pytest.raises(AssertionError):
        test_what_one_side_gets_the_other_gives((s, None, None, ()))


# ---------- gates, refusals, restart
def test_off_by_default_made_up_only_and_called_by_nothing():
    s = setting()
    with pytest.raises(step.Refused, match="off by default"):
        step.initialize(s, *matter(96), *wave(96), NEAR)
    x = begin(s)
    with pytest.raises(step.Refused, match="off by default"):
        step.trial(s, x)
    with pytest.raises(step.Refused, match="made-up scopes only"):
        begin(setting(scope="F20"))
    assert [p.name for p in (ROOT / "engine").rglob("*.py") if "sd_p4_scalar_step" in p.read_text() and p.name != "sd_p4_scalar_step.py"] == []


def test_the_other_wall_carries_phi_too(met):
    """Settings.wall = "degree 5", which nothing is qualified for: phi, two packets and their meeting go through it, the books close, a restart gives the same bytes, and a checkpoint of
    one wall is refused by the other."""
    old, _, default, _ = met
    s = setting(wall="degree 5")
    end, out = go(s, begin(s), 4)
    assert sum(len(t.meetings) for t in out) == 1 and s.identity() != old.identity() and end.q.tobytes() != default.q.tobytes()
    for g in (g for t in out for g in t.stages):
        assert g.scalar["gives"] == pytest.approx(g.scalar["to_fields"] + g.scalar["to_packets"].sum(), rel=1e-12)
    raw, front = step.encode(s, out[1].after), step.frontier(out[1].after)
    assert go(s, step.resume(s, raw, expected=front), 2)[0].sha() == end.sha()
    with pytest.raises(step.Refused, match="another setting"):
        step.resume(old, raw, expected=front)
    c = step.readback(s, solved(s, end), end.q, end.p, end.phi, end.pi, end.x_w, end.y)
    assert np.abs(c["rows_H"]).max() < 1e-13 and np.abs(c["rows_M"]).max() < 1e-14


def test_refusals(met):
    s, x, _, _ = met
    for bad, why in ((dict(packets=((3., .9),)), "every packet"), (dict(packets=((3., .9), (3., -.6))), "one radius"), (dict(packets=((1., .9), (4., -.6))), "too near")):
        with pytest.raises(step.Refused, match=why):
            begin(s, **bad)
    for bad in (replace(D, bare=0., pull=0.), replace(D, pull=-1.), replace(D, count=1)):
        with pytest.raises(step.Refused):
            begin(setting((bad, S)))
    for other in (setting(beta=-.05), setting((D, replace(S, pull=2.)))):
        with pytest.raises(step.Refused, match="another setting"):
            step.trial(other, x, enabled=True)
    with pytest.raises(step.Refused, match="stable reach"):
        fast = setting(dt=1 / 4)
        step.trial(fast, begin(fast), enabled=True)


def test_a_direct_stage_solve_refuses_another_wall_and_another_scope(met, monkeypatch):
    """solve_stage can be called straight. A wall that phi wasn't tried on is refused there, whatever the field-only step has under that name, and so is a scope that isn't made up:
    before anything is read or solved."""
    s, x, _, _ = met
    monkeypatch.setattr(field_only, "WALLS", MappingProxyType({**field_only.WALLS, "solved wall": None, "one more": None}))
    monkeypatch.setattr(step, "packets_in", lambda *_: pytest.fail("it went on"))
    for change, why in ((dict(wall="solved wall"), "tried on these walls only"), (dict(wall="one more"), "tried on these walls only"), (dict(scope="F20"), "made-up scopes only")):
        for roster in (s.roster, ()):
            bad = replace(s, field=replace(s.field, **change), roster=roster)
            with pytest.raises(step.Refused, match=why):
                step.solve_stage(bad, x.q, x.p, x.phi, x.pi, x.x_w, x.y[:len(roster)], x.order[:len(roster)], x.warm, "straight")
            with pytest.raises(step.Refused, match=why):
                step.initialize(bad, x.q, 0 * x.q, x.phi, x.phi, NEAR[:len(roster)], enabled=True)


def test_the_stage_check_sees_every_stage_and_changes_nothing(met):
    s, x, _, out = met
    seen = []

    def look(tag, tau, q, p, phi, pi, x_w, y, g):
        seen.append(g.sha())
        assert all(a.flags.writeable is False or a.base is not None for a in (q, p, phi, pi, y))
        return True
    for t in out:
        assert step.trial(s, x, enabled=True, check=look).after.sha() == t.after.sha()
        assert {g.sha() for g in t.stages} <= set(seen)
        x = t.after
    with pytest.raises(step.Refused, match="stage check refused"):
        step.trial(s, x, enabled=True, check=lambda tag, *_: tag != "k3")


_RESTART = """
import sys
sys.path[:0] = [sys.argv[1], sys.argv[1] + "/tests"]
import test_sd_p4_scalar_step as t
s = t.setting()
raw = open(sys.argv[2], "rb").read()
x = t.step.resume(s, raw, expected=t.step.Frontier(*(int(a) if i == 1 else a for i, a in enumerate(sys.argv[3:7]))))
for _ in range(3):
    x = t.step.trial(s, x, enabled=True).after
print(x.sha())
"""


def test_a_restart_through_a_meeting_is_byte_identical(met, tmp_path):
    s, _, end, out = met
    x = out[0].after
    front = step.frontier(x)
    (tmp_path / "c.json").write_bytes(step.encode(s, x))
    run = subprocess.run([sys.executable, "-B", "-c", _RESTART, str(ROOT), str(tmp_path / "c.json"), front.identity, str(front.index), front.state_sha, front.head], capture_output=True, text=True,
                         env={**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, (str(ROOT), os.environ.get("PYTHONPATH"))))})
    assert run.returncode == 0, run.stderr[-1500:]
    assert run.stdout.split() == [end.sha()] and sum(len(t.meetings) for t in out[1:]) == 1


def test_a_checkpoint_without_phi_or_with_another_is_refused(met):
    s, x, _, out = met
    raw, front = step.encode(s, out[0].after), step.frontier(out[0].after)
    assert step.resume(s, raw, expected=front).sha() == front.state_sha
    for name in ("phi", "pi"):
        d = json.loads(raw)["data"]
        kept = d.pop(name)
        for data in (d, {**d, name: "00" * 8 + kept[16:]}, {**d, name: kept[:-16]}):
            forged = step._canon(dict(data=data, sha256=step._sha(step._canon(data))))
            with pytest.raises(step.Refused):
                step.resume(s, forged, expected=front)
    with pytest.raises(step.Refused, match="stale"):
        step.resume(s, step.encode(s, x), expected=front)


def test_late_veto_and_failed_write_change_nothing(met, tmp_path, monkeypatch):
    s, x, _, out = met
    path = tmp_path / "c.json"
    front = step.seal_initial(s, path, x, enabled=True)
    raw = path.read_bytes()
    with pytest.raises(step.Refused, match="late veto"):
        step.accept(s, path, out[0], expected=front, veto=lambda t: False, enabled=True)
    with monkeypatch.context() as m:
        m.setattr(atomic_io, "atomic_write_text", lambda *a: (_ for _ in ()).throw(OSError("full")))
        with pytest.raises(OSError):
            step.accept(s, path, out[0], expected=front, enabled=True)
    with pytest.raises(step.Refused, match="does not follow"):
        step.accept(s, path, out[1], expected=front, enabled=True)
    assert path.read_bytes() == raw
    assert step.accept(s, path, out[0], expected=front, veto=lambda t: True, enabled=True) == step.frontier(out[0].after)
    assert step.resume(s, path.read_bytes(), expected=step.frontier(out[0].after)).sha() == out[0].after.sha()
