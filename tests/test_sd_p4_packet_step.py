"""Packets on the F23 constrained step, on made-up matter only. No N1, archived or live state is stepped here.

What decides is outside this file's subject: the engine's own projection for the weights, the field-only step for the bits, the exact thin-shell law for one packet,
the exact crossing law for two, and saved numbers of an independent second code (research/sd_p4_f20/packet.py) for packets with a field."""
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

from engine import atomic_io, lattice_wall, production_kernel as native, sd_p4_constrained_step as field_only, sd_p4_packet_step as step
from engine.model_constants import KAPPA
from engine.sd_p4_weak_shift.action import Action, basis
from engine.sd_p4_zero_step import Stream, _mass, prepare_bound_wall_source

ROOT = Path(__file__).resolve().parents[1]
UNIT = 8 * np.pi * .001
D, S = step.Packet("D", 1 / 64, 2**.5, 0.), step.Packet("S", 1 / 128, 2., 0.)
NEAR = ((3.74, .9), (3.88, -.6))                            # they meet 0.17 in, near r = 3.84, in the third step of 1/16


def setting(roster=(D, S), m=24, n=None, dt=1 / 16, scope="made up"):
    return step.Settings(field_only.Settings(m, n or 4 * m, dt, UNIT, 1., -.04, scope), roster)


def pulse(n):
    """Compact, on r = 1.2 to 6: nothing at the wall."""
    r = (np.arange(n) + .5) * 12 / n
    b = np.maximum(0, 1 - ((r - 3.6) / 2.4)**2)**4
    return np.column_stack([-.045 * b, np.sqrt(2) + .035 * b]), np.column_stack([.025 * b, -.02 * b])


def vacuum(n):
    return np.column_stack([np.zeros(n), np.full(n, np.sqrt(2))]), np.zeros((n, 2))


def run(s, matter, packets, steps):
    x, out = step.initialize(s, *matter(s.field.n), packets, enabled=True), []
    for _ in range(steps):
        out.append(step.trial(s, x, enabled=True))
        x = out[-1].after
    return x, out


@pytest.fixture(scope="module")
def met():
    """Four steps with a field. The two packets meet in the third."""
    s = setting()
    return (s, *run(s, pulse, NEAR, 4))


def stage(s, matter, packets, tag="one"):
    """One solved slice at X_w = 1."""
    x = step.initialize(s, *matter(s.field.n), packets, enabled=True)
    return x, step.solve_stage(s, x.q, x.p, x.x_w, x.y, x.order, x.warm, tag)


# ---------- the two checks Finch asked for first
@pytest.mark.parametrize("packet, species, p, L2", ((D, "d", 1., 0.), (S, "free_s", -.75, 0.), (S, "free_s", .4, 2.)))
def test_a_count_weighs_what_the_engine_makes_of_it(packet, species, p, L2):
    """One made-up packet through the engine's own projection, at the metric it stands in here. The row equations across that cell give the jumps this step uses:
    4 X [X'] = 2 Int rho, [A] = Int j, X^2 [N'] = (N / 2) Int (rho + p_r + 2 p_t), sources times 8 pi G. A count is per unit solid angle (sd_p4_stage_source)."""
    assert packet.mass == pytest.approx(_mass(species, 1., -.04)[0], rel=1e-15)
    s = setting((replace(packet, L2=L2),), m=32)
    grid = lattice_wall.lattice_wall_grid(24, 12., clock="i")
    i = 7
    r, dr, one, zero = float(grid.centers[i]), .5, np.ones(24), np.zeros(24)
    _, g = stage(s, pulse, ((r, p),))
    k = {a: float(b[0]) for a, b in g.packets.items()}
    X, N = k["X"], k["N"]
    q = SimpleNamespace(a=one.copy(), b=one.copy(), X=X * one, alpha=N * one, beta=zero.copy(), Aa=zero.copy(), K=zero.copy(), Lambda=zero.copy(), B=zero.copy())
    fields = native.ScalarFields(*(zero.copy() for _ in range(6)))
    matter = native.V55MatterState(*(native.ConservedSpecies(zero.copy(), zero.copy(), zero.copy()) for _ in range(3)))
    bound = lattice_wall.bind(grid, q)
    number = packet.count / (r**2 / X**3 * dr)              # spread through one cell
    source, _ = prepare_bound_wall_source(bound, q, fields, matter, (Stream(i, "x", species, number, p, L2),), enabled=True)
    rho, j, pr, pt = (KAPPA * float(source.stress(bound, q, fields, matter)[a][i]) * dr for a in ("rho", "j", "pr", "pt"))
    assert k["jump_X"] == pytest.approx(rho / (2 * X), rel=1e-13)
    assert k["jump_A"] == pytest.approx(j, rel=1e-13)
    assert k["jump_N"] == pytest.approx(N * (rho + pr + 2 * pt) / (2 * X**2), rel=1e-13)


def same(a, b):
    return all(getattr(a, k).tobytes() == getattr(b, k).tobytes() for k in ("q", "p", "warm")) and (a.x_w.hex(), a.tau.hex(), a.index) == (b.x_w.hex(), b.tau.hex(), b.index)


@pytest.mark.parametrize("roster, packets", (((), ()), ((replace(D, count=0.), replace(S, count=0.)), ((3., 1.), (5., -.75)))))
def test_without_packets_it_is_the_field_only_step_bit_for_bit(roster, packets):
    """An empty roster is handed to the field-only step. Packets with no count go through every line of the packet arithmetic, and still leave its bits."""
    s = setting(roster)
    a, b = field_only.initialize(s.field, *pulse(s.field.n), enabled=True), step.initialize(s, *pulse(s.field.n), packets, enabled=True)
    assert same(a, b)
    for _ in range(3):
        t, u = field_only.trial(s.field, a, enabled=True), step.trial(s, b, enabled=True)
        a, b = t.after, u.after
        assert same(a, b) and [g.sha() for g in t.stages] == [g.field.sha() for g in u.stages]
        kept = ~np.isin(np.arange(s.field.m), json.loads(u.row).get("rows_passed", []))
        assert all(t.drift[k] == u.drift[k] for k in ("K", "wall")) and all(np.array_equal(t.drift[k][kept], u.drift[k][kept]) for k in ("X", "A"))


# ---------- one packet
def shell(s, g, y, i=0):
    """Areal radius, own speed and rest mass (G = 1) of packet i on a stage."""
    k = {a: float(b[i]) for a, b in g.packets.items()}
    rad = float(y[i, 0]) / k["X"]
    U, G = -rad * (g.field.K / 3 - k["A"] / 2), 1 - rad * k["X_r"]
    return rad, (U * k["E"] + G * k["X"] * float(y[i, 1])) / s.roster[i].mass, s.roster[i].count * s.roster[i].mass / 2


def junction(rad, V, mu):
    return mu * np.sqrt(1 + V * V) - mu**2 / (2 * rad)


def off_the_law(s, p0, steps):
    """One packet and no field: the most it strays from the exact path (dR/ds)^2 = (M / mu + mu / 2R)^2 - 1 by its own clock, in radius and speed, and the wall's mass from the shell's."""
    x = step.initialize(s, *vacuum(s.field.n), ((3., p0),), enabled=True)
    seen = []
    for _ in range(steps):
        t = step.trial(s, x, enabled=True)
        seen.append((x.y[0, 2], *shell(s, t.stages[0], x.y), t.stages[0].field.wall["mass"]))
        x = t.after
    clock, rad, V, mu, wall = np.array(seen).T
    mu, M = mu[0], junction(rad[0], V[0], mu[0])
    pull = lambda R: -(M / mu + mu / (2 * R)) * mu / (2 * R * R)
    R = solve_ivp(lambda _, z: [z[1], pull(z[0])], (0, clock[-1]), [rad[0], V[0]], t_eval=clock, rtol=1e-12, atol=1e-13, method="DOP853").y
    return np.abs(rad - R[0]).max(), np.abs(V - R[1]).max(), np.abs(wall - M).max(), abs(rad[-1] - rad[0])


@pytest.mark.parametrize("p0", (1., -.75))
def test_one_packet_goes_by_the_exact_thin_shell_law(p0):
    r, v, w, way = off_the_law(setting((D,), m=32), p0, 10)
    assert way > .2 and r < 5e-9 and v < 2e-9 and w < 2e-7, (r, v, w, way)


def test_the_rows_still_converge_at_fourth_order_round_a_packet():
    """The wall's mass against the shell's own, on one slice, rows alone. A kink on the rows would leave first or second order."""
    miss = []
    for m in (32, 64, 128):
        s = setting((D,), m=m)
        x, g = stage(s, vacuum, ((3 - 2**-12, 1.),))
        miss.append(abs(g.field.wall["mass"] - junction(*shell(s, g, x.y))))
    assert miss[0] / miss[1] > 12 and miss[1] / miss[2] > 12, miss


@pytest.mark.parametrize("fault", ("force from the outside only", "kink left on the rows"))
def test_planted_faults_break_the_law(monkeypatch, fault):
    real = step.Kinks.__init__

    def wrong(self, *a):
        real(self, *a)
        if fault.startswith("force"):
            self.here = {**self.here, "N_r": self.here["N_r"] + self.here["jump_N"] / 2, "X_r": self.here["X_r"] + self.here["jump_X"] / 2}
        else:
            self.k, self.dx, self.ddx, self.dn, self.ddn = 0 * self.k, 0 * self.dx, 0 * self.ddx, 0 * self.dn, 0 * self.ddn
    monkeypatch.setattr(step.Kinks, "__init__", wrong)
    r, v, w, _ = off_the_law(setting((D,), m=32), 1., 4)
    assert max(r, v, w) > 1e-5, (r, v, w)


# ---------- two packets
def test_a_meeting_keeps_the_exact_law_and_the_order_in_time(met):
    s, x, ts = met
    (e,) = [e for t in ts for e in t.meetings]
    assert (e["inner_before"], e["outer_before"]) == (0, 1) and x.order == (1, 0) and x.y[1, 0] < x.y[0, 0]
    assert max(v for k, v in e.items() if k.startswith("miss_")) < 1e-13
    (V1, V2), (W1, W2), R = e["V_before"], e["V_after"], e["areal"]
    assert W1 < V1 and W2 < V2                              # the outer one now feels the inner one's mass, and the other no longer does
    M = [R * (1 - f) / 2 for f in e["f_between"]]
    assert abs(M[0] - M[1]) > 1e-3 and abs(e["f_outside"][0] - e["f_outside"][1]) < 1e-14


def test_every_stage_is_solved_from_its_own_matter(met):
    """Field, wall number and packets alike: four stages and an end, twice in a step with a meeting."""
    s, x0, ts = met
    h, u = s.field.dt, ts[2].meetings[0]["t"] - ts[1].after.tau
    first = step.initialize(s, *pulse(s.field.n), NEAR, enabled=True)
    for x, piece, h, exact in ((first, ts[0].stages, h, True), (ts[1].after, ts[2].stages[:5], u, False), (None, ts[2].stages[5:], h - u, False)):
        now = now if x is None else (x.q, x.p, x.x_w, x.y)
        rate = [(g.field.dq, g.field.dp, g.field.dx_w, np.column_stack([g.packets[k] for k in ("dr", "dp", "dclock")])) for g in piece]
        at = [now] + [tuple(a + c * b for a, b in zip(now, k)) for c, k in ((h / 2, rate[0]), (h / 2, rate[1]), (h, rate[2]))]
        now = tuple(a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(now, *rate[:4]))
        for g, (q, p, w, y) in zip(piece, (*at, now)):
            assert not exact or g.field.inputs_sha == field_only.inputs_sha(q, p, w)
            assert np.abs(np.column_stack([g.packets["r"], g.packets["p"]]) - y[:, :2]).max() <= (0. if exact else 1e-13)
            assert all(g.field.residual[k] <= v for k, v in step.LIMITS.items())
    assert [g.order for g in ts[2].stages] == [(0, 1)] * 5 + [(1, 0)] * 5 and np.abs(now[0] - ts[2].after.q).max() < 1e-13


def changes(times=(1, 2, 4)):
    """How far the end moves as the step is halved, a field and a meeting inside: the field's q, and the packets."""
    out = []
    for k in times:
        x, _ = run(setting(m=12, n=72, dt=.05 / k), pulse, ((4.3, .9), (4.4, -.6)), 3 * k)
        assert x.order == (1, 0)
        out.append(x)
    return [[np.abs(getattr(a, k) - getattr(b, k)).max() for a, b in zip(out, out[1:])] for k in ("q", "y")]


def test_fourth_order_in_time_across_a_meeting():
    for a, b in changes():
        assert 3.4 < np.log2(a / b) < 4.6, (a, b)


def test_planted_step_straight_across_a_meeting():
    """The force on each jumps there. Here the same four stages go straight across it, and the packets change places only at the end of that step: four orders of magnitude worse."""
    s = setting(m=12, n=72, dt=.05)
    x = step.initialize(s, *pulse(72), ((4.3, .9), (4.4, -.6)), enabled=True)
    good = x
    for _ in range(3):
        good = step.trial(s, good, enabled=True).after
    z, order, warm = (x.q, x.p, x.x_w, x.y), x.order, x.warm
    for _ in range(3):
        k, h = [], s.field.dt
        for c in (None, h / 2, h / 2, h):
            at = z if c is None else tuple(a + c * b for a, b in zip(z, k[-1]))
            g = step.solve_stage(s, *at, order, warm, "straight")
            warm = g.field.warm
            k.append((g.field.dq, g.field.dp, g.field.dx_w, np.column_stack([g.packets[i] for i in ("dr", "dp", "dclock")])))
        z = tuple(a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(z, *k))
        order = tuple(int(i) for i in np.argsort(z[3][:, 0], kind="stable"))
    assert order == good.order == (1, 0) and np.abs(z[3] - good.y).max() > 1e-5


def test_a_meeting_that_breaks_the_law_is_refused(monkeypatch):
    """Planted: the two never change places."""
    real = step.solve_stage
    monkeypatch.setattr(step, "solve_stage", lambda s, q, p, w, y, order, *a: real(s, q, p, w, y, tuple(sorted(order)), *a))
    with pytest.raises(step.Refused, match="off the exact law"):
        run(setting(), vacuum, NEAR, 3)


@pytest.fixture(scope="module")
def just_apart():
    """Two packets that end one step apart by a hair more than the touch, and by how much."""
    s = setting()

    def step_from(a):
        x = step.initialize(s, *vacuum(96), ((a, .9), (3.88, -.6)), enabled=True)
        t = step.trial(s, x, enabled=True)
        return t, float(t.after.y[1, 0] - t.after.y[0, 0])
    a = 3.827
    for _ in range(9):
        t, gap = step_from(a)
        if not t.meetings and gap < 5e-12:
            return step_from, a, gap
        a += gap - 2e-12
    raise AssertionError("no such start found")


@pytest.mark.parametrize("end, meets", ((0., True), (-5e-13, True), (5e-13, False)))
def test_contact_at_the_end_of_a_step_belongs_to_that_step(just_apart, end, meets):
    """Finch's case, Dec 23 2026. Radii that agree at the end of a step, or have just passed each other: that step records the meeting, checks the law and publishes the new order.
    Radii still apart: none of it, and the next step has the meeting at its start."""
    s, (step_from, a, gap) = setting(), just_apart
    t, _ = step_from(a + gap - end)
    y, order = t.after.y, t.after.order
    assert len(t.meetings) == meets and order == ((1, 0) if meets else (0, 1))
    x = step.resume(s, step.encode(s, t.after), expected=step.frontier(t.after))  # touching, through a checkpoint
    u = step.trial(s, x, enabled=True)
    assert u.row == step.trial(s, t.after, enabled=True).row and len(u.meetings) == (not meets) and u.after.order == (1, 0)
    assert abs((t if meets else u).meetings[0]["t"] - s.field.dt) < 1e-11 and u.after.y[0, 0] - u.after.y[1, 0] > .04
    assert abs(y[1, 0] - y[0, 0] - end) < 3e-13 or meets and abs(y[1, 0] - y[0, 0]) < 2e-12
    if end == 0.:
        with pytest.raises(step.Refused, match="out of order"):                  # the old order on touching packets
            step.trial(s, replace(t.after, order=(0, 1)), enabled=True)


def test_each_shell_balances_near_a_meeting_too(met):
    """sqrt(f + V^2) drops by m / R across a shell, at every stage, touching ones included. A jump planted one part in a thousand too large shows."""
    s, _, ts = met
    stages = [g for t in ts for g in t.stages]
    assert min(float(abs(np.diff(g.packets["r"]))[0]) for g in stages) < 1e-13
    assert max(np.abs(step.junctions(s, g)).max() for g in stages) < 1e-12
    g = stages[-1]
    bad = replace(g, packets=MappingProxyType({**g.packets, "jump_X": 1.001 * g.packets["jump_X"]}))
    assert (step.junctions(s, bad) > 9e-4).all()


# ---------- packets and a field: a second code
SECOND = dict(  # research/sd_p4_f20/packet.py, 1200 points, 512 steps a unit: this start (canonical momenta, X = 1 at the wall) at t = 0.25
    x_w=-.001289002229143, wall=.02304313470828, K=-.0154333925458, N0=-.003742941495623, meet=(.1715157665615, 3.847042435941),
    y=((3.873145716417, .8996957735777, .2103997152452), (3.809168589375, -.6006269735724, .2386752240141)),
    q=((-.0120602241473, -.0289746906878, -.0307422008095, -.0154614537303), (1.4242032289849, 1.4383690384025, 1.4398720086377, 1.4271003270353)))
WEIGHTLESS = -.0305957                                      # S at r = 3.8 in the same code when the packets weigh nothing


def test_packets_and_a_field_against_a_second_code():
    """Integral form, its own grid and no code shared. Good to about 1e-9 here by its own refinement."""
    miss = []
    for m in (24, 48):
        s = setting(m=m, dt=1 / 32)
        n = s.field.n
        q, P = pulse(n)
        one = np.ones(n)
        p = np.asarray(Action(12., one, one, one, one, np.zeros(m), -.04, order=16).lift(q, P))                  # canonical: no geometry in it
        x = step.initialize(s, q, 0 * q, NEAR, enabled=True)
        x = replace(x, p=step._fix(p, (n, 2), "p"), warm=step.solve_stage(s, q, p, 0., x.y, x.order, x.warm, "again").field.warm)
        meet = ()
        while x.tau < .25:
            t = step.trial(s, x, enabled=True)
            x, meet = t.after, meet + t.meetings
        g = t.stages[-1].field
        here = np.asarray(basis(n, 12., np.array([2.4, 3.2, 3.8, 4.6]))[0] @ x.q).T
        miss.append(dict(x_w=abs(x.x_w - SECOND["x_w"]), wall=abs(g.wall["mass"] - SECOND["wall"]), K=abs(g.K - SECOND["K"]), N0=abs((9 * g.N1[0] - g.N1[1]) / 8 - SECOND["N0"]),
                         meet=max(abs(meet[0]["t"] - SECOND["meet"][0]), abs(meet[0]["areal"] - SECOND["meet"][1])), y=np.abs(x.y - SECOND["y"]).max(), q=np.abs(here - SECOND["q"]).max()))
    a, b = miss
    assert max(b.values()) < 2e-6 and all(a[k] / b[k] > 3 for k in a if a[k] > 1e-7), miss
    assert abs(SECOND["q"][0][2] - WEIGHTLESS) > 50 * b["q"]                     # what the packets do to the field is far above the miss


# ---------- reading the slice back
def test_the_constraints_and_their_rates_are_read_back():
    """H, M, H', M' two ways: by the engine's own reader on the rows no packet cuts, and by the solve's rows with their kinks on all the others too."""
    top = {}
    for m in (32, 64):
        s = setting(m=m, n=6 * m, dt=1 / 64)
        x, g = stage(s, pulse, ((3.1, .9), (6.3, -.6)))
        b, r = step.readback(s, g, x.q, x.p, x.x_w, x.y), (np.arange(m) + .5) * 12 / m
        c, w = np.abs(r[:, None] - x.y[:, 0]).min(1) > 1.2, ~b["passed"]        # the same stretch of r on both grids
        assert b["clear"][c].all() and w.sum() >= m - 2
        top[m] = {**{k: np.abs(b[k][c]).max() for k in ("H", "M", "Hdot", "Mdot")}, **{k: np.abs(b[k][w]).max() for k in ("rows_H", "rows_M", "rows_Hdot", "rows_Mdot")}}
        assert np.abs(b["H"][~b["clear"]]).max() > 1e-3                          # and this is what that reader makes of a kink
    assert top[64]["rows_H"] < 1e-12 and top[64]["rows_M"] < 1e-13
    assert all(top[32][k] / top[64][k] > 4 for k in ("Hdot", "Mdot", "rows_Hdot", "rows_Mdot")), top


def test_a_row_a_packet_goes_over_spoils_its_neighbours_rates():
    """Found while sizing F16, Dec 23 2026. A packet 2^-12 from a row passes it within the probe. That row and every row whose stencil holds it are named, and the rates on the rest are the ones a
    packet in the clear gives. Naming that row alone, as before, left rates ten thousand times too large among its neighbours."""
    s, r = setting(m=64, n=384, dt=1 / 64), (np.arange(64) + .5) * 12 / 64
    size = {}
    for name, a in (("beside", r[16] + 2.**-12), ("clear", r[16] + 6 / 64)):
        x, g = stage(s, pulse, ((a, .9), (6.3, -.6)))
        b = step.readback(s, g, x.q, x.p, x.x_w, x.y)
        size[name] = np.abs(b["rows_Hdot"][~b["passed"]]).max()
        near = np.abs(r - a) <= 4 * 2.**-10
        assert b["passed"].sum() == (5 if name == "beside" else 0) and (b["passed"] >= near).all()
        if name == "beside":
            assert np.abs(b["rows_Hdot"][b["passed"] & ~near]).max() > 1e4 * size[name]
    assert size["beside"] < 10 * size["clear"], size


def test_a_fast_packet_spoils_the_rows_it_is_moved_over():
    """Finch, Dec 23 2026: the reader moves a packet by its own dr/dt, and nothing holds that below 2. The mask only: one solved stage, with other speeds written into it."""
    s, r, probe = setting(m=64, n=384, dt=1 / 64), (np.arange(64) + .5) * 12 / 64, 2.**-10
    x, g = stage(s, pulse, ((r[16] + 5 * probe, .9), (6.3, -.6)))
    passed = lambda *speeds: np.flatnonzero(step.readback(s, replace(g, packets=MappingProxyType({**g.packets, "dr": np.array(speeds)})), x.q, x.p, x.x_w, x.y, probe=probe)["passed"])
    assert not len(passed(.5, -.4)) and not len(passed(2.4, -.4))
    for fast in (2.6, -2.6):
        assert list(passed(fast, -.4)) == [14, 15, 16, 17, 18]


def test_the_jumps_are_on_the_rows_and_a_planted_one_shows():
    """Six rows on each side of a packet and nothing from the packet. A momentum one part in a thousand off shows, with its sign and size."""
    s = setting(m=96)
    x, g = stage(s, pulse, ((3.1, .9), (6.3, -.6)))
    own = np.column_stack([g.packets[k] for k in ("jump_X", "jump_N", "jump_A")])
    assert (np.abs(step.seams(s, g) / own - 1).max(0) < (2e-4, 2e-4, 2e-5)).all(), step.seams(s, g) / own - 1
    for i, by in ((0, 1.001), (1, .999)):
        z = np.array(x.y)
        z[i, 1] *= by
        h = step.solve_stage(s, x.q, x.p, x.x_w, z, x.order, x.warm, "planted")
        assert (step.seams(s, h) / own - 1)[i, 2] == pytest.approx(by - 1, abs=3e-5)
    _, g = stage(s, pulse, ((4.0, .9), (4.6, -.6)))
    assert np.isnan(step.seams(s, g)).all()                                      # too near each other to be read so


def test_the_solved_geometry_follows_its_own_rate(met):
    """Rates the solve never uses. A row that a packet goes over is named and left out."""
    s, _, ts = met
    assert all(np.abs(t.drift[k]).max() < 2e-6 for t in ts for k in ("X", "A", "K", "wall")), [{k: float(np.abs(v).max()) for k, v in t.drift.items()} for t in ts]
    r = (np.arange(24) + .5) / 2
    track = np.array([t.stages[0].packets["r"] for t in ts] + [ts[-1].after.y[:, 0]])
    over = {int(i) for a in range(2) for i in np.flatnonzero((r > track[:, a].min()) & (r < track[:, a].max()))}
    assert over and over == {i for t in ts for i in json.loads(t.row)["rows_passed"]}


# ---------- off by default, refusals
def test_off_by_default_and_called_by_nothing():
    s = setting()
    with pytest.raises(step.Refused, match="off by default"):
        step.initialize(s, *pulse(96), NEAR)
    x = step.initialize(s, *pulse(96), NEAR, enabled=True)
    with pytest.raises(step.Refused, match="off by default"):
        step.trial(s, x)
    users = {p.name for p in (ROOT / "engine").rglob("*.py") if "sd_p4_packet_step" in p.read_text()} - {"sd_p4_packet_step.py"}
    assert users <= {"sd_p4_scalar_step.py"}                # the same step with phi moving, itself off and called by nothing


def test_refusals(met):
    s, x, _ = met
    q, v = pulse(96)
    for packets, match in ((((1.9, .9), (4.4, -.6)), "too near"), (((2.6, .9), (9.1, -.6)), "too near"), (((3., .9), (3., -.6)), "one radius"), (((3., .9),), "every packet")):
        with pytest.raises(step.Refused, match=match):
            step.initialize(s, q, v, packets, enabled=True)
    for roster, match in (((D, replace(S, name="D")), "one name"), ((replace(D, count=-1.),), "count"), ((replace(D, mass=0.),), "mass"), ((replace(D, L2=1),), "floats"), ([D], "tuple")):
        with pytest.raises(step.Refused, match=match):
            setting(roster).check()
    for other in (setting(dt=1 / 32), setting((D, replace(S, count=1 / 129))), setting((S, D)), setting(scope="another")):
        with pytest.raises(step.Refused, match="another setting"):
            step.trial(other, x, enabled=True)
    with pytest.raises(step.Refused, match="unqualified"):
        step.initialize(setting(scope="F20"), q, v, NEAR, enabled=True)
    fast = setting(dt=.2)
    with pytest.raises(step.Refused, match="reach"):
        step.trial(fast, step.initialize(fast, q, v, NEAR, enabled=True), enabled=True)


def test_what_does_not_settle_is_refused(met, monkeypatch):
    s, x, _ = met
    ask = lambda: step.solve_stage(s, x.q, x.p, x.x_w, x.y, x.order, x.warm, "strict")
    with monkeypatch.context() as k:                                             # judged on the returned stage
        k.setattr(step, "LIMITS", {**step.LIMITS, "H": 0.})
        with pytest.raises(step.Refused, match="over its limit in H"):
            ask()
    with monkeypatch.context() as k:
        k.setattr(step.np, "sqrt", lambda v, real=np.sqrt, n=[0]: real(v) * (1 + 1e-6 * (n.append(0) or len(n) % 2)))
        with pytest.raises(step.Refused, match="jumps at the packets do not settle"):
            step.Kinks(s, x.warm, x.y, x.order, np.zeros((4, 24)))
    with monkeypatch.context() as k:                                             # speeds that never come out the same twice
        real, n = step.solve_stage, [0]

        def shaky(*a):
            g = real(*a)
            n[0] += 1
            return replace(g, packets=MappingProxyType({**g.packets, "dr": g.packets["dr"] * (1 + 1e-6 * (-1)**(n[0] // 3))}))
        k.setattr(step, "solve_stage", shaky)
        with pytest.raises(step.Refused, match="meeting is not located"):
            step.trial(s, met[2][1].after, enabled=True)


# ---------- the stage check, restart and late veto, on the path that carries packets
def test_the_stage_check_sees_every_stage_and_changes_nothing(met):
    s, seen, x = met[0], [], met[2][1].after                # one step before they meet

    def check(tag, tau, q, p, x_w, y, g):
        assert g.field.tag.split(":", 1)[1] == tag and g.field.inputs_sha == field_only.inputs_sha(q, p, x_w) and np.array_equal(g.packets["r"], y[:, 0])
        assert not any(a.flags.writeable for a in (q, p, y, g.field.dq, g.packets["dp"]))
        seen.append((tag, tau))
        return True
    t, u = met[2][2], step.trial(s, x, enabled=True, check=check)
    assert len(t.meetings) == 1 and t.row == u.row and step.encode(s, t.after) == step.encode(s, u.after)
    tags, times = [a for a, _ in seen], [a / s.field.dt for _, a in seen]
    assert tags[:4] == ["k1", "k2", "k3", "k4"] and tags[4:7] == ["meet-k2", "meet-k3", "meet-k4"] and tags[-6:] == ["end", "2:k1", "2:k2", "2:k3", "2:k4", "2:end"]
    assert times[:4] == [2., 2.5, 2.5, 3.] and times[-1] == 3. and 2 < times[-6] == times[-5] < 3
    for stop in ("k3", "meet-k2", "end", "2:k1", "2:end"):
        with pytest.raises(step.Refused, match=f"stage check refused at 2:{stop}"):
            step.trial(s, x, enabled=True, check=lambda tag, *_: tag != stop)
    with pytest.raises(step.Refused, match="stage check raised"):
        step.trial(s, x, enabled=True, check=lambda *a: a[5].setflags(write=True) or True)


CHILD = """
import sys
from pathlib import Path
from engine import sd_p4_packet_step as step
import tests.test_sd_p4_packet_step as T
path, index, state_sha, head = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
s = T.setting()
f = step.Frontier(s.identity(), index, state_sha, head)
x = step.resume(s, path.read_bytes(), expected=f)
for _ in range(2):
    t = step.trial(s, x, enabled=True)
    f = step.accept(s, path, t, expected=f, enabled=True)
    x = t.after
print(f.index, f.state_sha, f.head, x.order)
"""


def test_a_restart_through_a_meeting_is_byte_identical(tmp_path):
    s = setting()

    def walk(path, steps):
        x = step.initialize(s, *pulse(96), NEAR, enabled=True)
        f = step.seal_initial(s, path, x, enabled=True)
        for _ in range(steps):
            t = step.trial(s, x, enabled=True)
            f = step.accept(s, path, t, expected=f, enabled=True)
            x = t.after
        return x, f
    x, whole = walk(tmp_path / "whole.json", 4)
    y, half = walk(tmp_path / "half.json", 2)
    assert (y.order, x.order) == ((0, 1), (1, 0))                                # the meeting is in the second half
    out = subprocess.run([sys.executable, "-B", "-c", CHILD, str(tmp_path / "half.json"), str(half.index), half.state_sha, half.head],
                         cwd=ROOT, env={**os.environ, "PYTHONPATH": str(ROOT)}, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert out.stdout.split()[:3] == [str(whole.index), whole.state_sha, whole.head]
    assert (tmp_path / "half.json").read_bytes() == (tmp_path / "whole.json").read_bytes()


def test_stale_other_and_damaged_checkpoints_late_veto_and_failed_write(met, tmp_path, monkeypatch):
    s, path = setting(), tmp_path / "c.json"
    x = step.initialize(s, *pulse(96), NEAR, enabled=True)
    f = step.seal_initial(s, path, x, enabled=True)
    t, raw, sha = step.trial(s, x, enabled=True), path.read_bytes(), x.sha()
    with pytest.raises(step.Refused, match="already there"):
        step.seal_initial(s, path, x, enabled=True)
    with pytest.raises(step.Refused, match="late veto"):
        step.accept(s, path, t, expected=f, veto=lambda y: False, enabled=True)
    with monkeypatch.context() as k:
        k.setattr(atomic_io.os, "replace", lambda *a: (_ for _ in ()).throw(OSError("disk")))
        with pytest.raises(OSError):
            step.accept(s, path, t, expected=f, enabled=True)
    assert path.read_bytes() == raw and x.sha() == sha and [p.name for p in tmp_path.iterdir()] == ["c.json"]
    g = step.accept(s, path, t, expected=f, veto=lambda y: y is t, enabled=True)
    new = path.read_bytes()
    env = json.loads(new)
    env["data"]["order"] = [1, 0]                                                # who is inside is part of the state
    env["sha256"] = step._sha(step._canon(env["data"]))
    for bad, match in ((lambda: step.resume(s, new, expected=f), "frontier"), (lambda: step.resume(setting((S, D)), new, expected=g), "another setting"),
                       (lambda: step.resume(s, new[:-9] + new[-8:], expected=g), None), (lambda: step.resume(s, step._canon(env), expected=g), None),
                       (lambda: step.accept(s, path, t, expected=f, enabled=True), "frontier"), (lambda: step.accept(s, path, t, expected=g, enabled=True), "does not follow")):
        with pytest.raises(step.Refused, match=match):
            bad()
        assert path.read_bytes() == new
    assert step.resume(s, new, expected=g).sha() == t.after.sha()


def test_the_stage_digest_binds_the_packets(met):
    g = met[2][0].stages[1]
    changed = [replace(g, packets=MappingProxyType({**g.packets, k: v * (1 + 1e-15)})) for k, v in g.packets.items() if np.any(v * (1 + 1e-15) != v)]
    assert len(changed) > 10 and len({g.sha(), replace(g, order=(1, 0)).sha(), *(c.sha() for c in changed)}) == len(changed) + 2


def test_a_named_wall_reaches_every_row_the_packets_use(monkeypatch):
    """The field's choice of wall rows is the packets' too. An empty roster is still the field-only step, bit for bit."""
    base = setting()
    s = replace(base, field=replace(base.field, wall="degree 5"))
    asked, grid = set(), field_only._grid
    monkeypatch.setattr(field_only, "_grid", lambda m, n, wall: asked.add(wall) or grid(m, n, wall))
    x, out = run(s, pulse, NEAR, 4)
    assert sum(len(t.meetings) for t in out) == 1
    step.readback(s, out[-1].stages[-1], x.q, x.p, x.x_w, x.y)
    step.seams(s, out[-1].stages[-1])
    assert asked == {"degree 5"} and s.identity() != base.identity()
    bare = replace(s, roster=())
    a, t = run(bare, pulse, (), 1)
    b = field_only.initialize(s.field, *pulse(s.field.n), enabled=True)
    assert [g.field.sha() for g in t[0].stages] == [g.sha() for g in field_only.trial(s.field, b, enabled=True).stages]


def test_no_packets_on_the_solved_wall_yet():
    s = setting()
    for roster in (s.roster, ()):
        with pytest.raises(step.Refused, match="solved wall"):
            replace(s, field=replace(s.field, wall=field_only.SOLVED), roster=roster).check()
