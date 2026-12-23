"""The F23 constrained step on made-up matter, and the old CB2 numbers through the installed operator. No N1, archived or live state is stepped here."""
from dataclasses import replace
from fractions import Fraction as F
import hashlib
from math import prod
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
from scipy.optimize import brentq

from engine import atomic_io, sd_p4_constrained_step as step
from engine.sd_p4_weak_shift import action, geometry_solver, wall_ops5, wall_solved
from engine.sd_p4_weak_shift.action import Action
from engine.sd_p4_weak_shift.wall_ops import closed

ROOT = Path(__file__).resolve().parents[1]
CB2 = ROOT / "research/sd_p4_f23/cb2_64_1024.npz"
UNIT = 8 * np.pi * .001


def bump(n, width=1.):
    """At the centre, and nothing at the wall."""
    r = (np.arange(n) + .5) * 12 / n
    g = lambda w: np.exp(-(r / (w * width))**2)
    return np.column_stack([.05 * g(3.2), np.sqrt(2) + .04 * g(2.9)]), np.column_stack([.06 * g(3.), -.03 * g(3.2)])


def narrow(n):
    return bump(n, .7)


def full(n):
    """Matter that touches the wall, with zero slope there."""
    r = (np.arange(n) + .5) * 12 / n
    c = lambda k: np.cos(k * np.pi * r / 12)
    return np.column_stack([.05 + .02 * c(1) + .01 * c(2), np.sqrt(2) + .03 * c(1) - .01 * c(3)]), np.column_stack([.03 - .02 * c(1) + .01 * c(2), .02 + .02 * c(2)])


def setting(m=16, n=128, dt=1 / 32, scope="made up"):
    return step.Settings(m, n, dt, UNIT, 1., -.04, scope)


def run(s, matter=bump, steps=4):
    x, out = step.initialize(s, *matter(s.n), enabled=True), []
    for _ in range(steps):
        t = step.trial(s, x, enabled=True)
        out.append(t)
        x = t.after
    return x, out


@pytest.fixture(scope="module")
def two():
    s = setting()
    x = step.initialize(s, *bump(s.n), enabled=True)
    return s, x, step.trial(s, x, enabled=True)


# ---------- the operator is CB2's
def test_operator_files_are_the_ones_cb2_judged():
    got = step.operator_sha()
    assert {k: got[k] for k in step.PINS} == dict(step.PINS)


@pytest.mark.parametrize("slot", (0, 320))
def test_old_cb2_regression(slot):
    """The saved CB2 input through the installed solver gives the saved CB2 packet. Bit for bit on the pinned runtime, 1e-13 elsewhere."""
    with np.load(CB2) as z:
        d = {k: z[k] for k in z.files}
    g = geometry_solver.solve(d[f"q{slot}"], d[f"v{slot}"], d["background"], closed(64), unit=float(d["unit"]), medium=float(d["medium"]), beta=float(d["beta"]),
                              ladder=(1.,), iterations=6, stop=dict(H=1e-12, M=1e-13, Xface=1e-14, cmc=1e-12, Nface=1e-14, step=1e-10))
    want = {"X": "X", "A": "A_plus", "N": "N_coarse", "K": "K", "Kdot": "Kdot", "b": "b_unsigned", "shell_N": "N", "shell_L": "L"}
    gap = {k: float(np.abs(np.asarray(g[k]) - d[f"{w}{slot}"]).max()) for k, w in want.items()}
    if os.environ.get("F23_PINNED_RUNTIME"):
        assert not {"OPENBLAS_L2_SIZE", "OPENBLAS_CORETYPE"} & set(os.environ) and os.environ.get("OPENBLAS_NUM_THREADS") == "1", "not the pinned settings"
        assert not any(gap.values()), gap
    assert max(gap.values()) <= 1e-13, gap


@pytest.mark.parametrize("slot", (0, 320))
def test_new_stage_gives_cb2_geometry_from_momentum(slot):
    """The new route (from p, from a cold start) on CB2's matter and background, against the saved packet."""
    with np.load(CB2) as z:
        d = {k: z[k] for k in z.files}
    n = 1024
    mu = np.full(n, float(d["medium"]))
    p = Action(12., d[f"N{slot}"], d[f"L{slot}"], d[f"T{slot}"], mu, d[f"b_unsigned{slot}"], float(d["beta"]), order=16).lift(d[f"q{slot}"], d[f"v{slot}"])
    s = step.Settings(64, n, 1 / 256, float(d["unit"]), float(d["medium"]), float(d["beta"]), "CB2 comparison, static")
    warm = np.zeros(3 * 64 + 2)
    warm[128] = -.017
    g = step.solve_stage(s, d[f"q{slot}"], np.asarray(p), 0., warm, "static", background=d["background"])
    gap = dict(X=np.abs(1 + g.x - d[f"X{slot}"]).max(), N=np.abs(1 + g.N1 - d[f"N_coarse{slot}"]).max(), A=np.abs(g.A - d[f"A_plus{slot}"]).max(), K=abs(g.K - d[f"K{slot}"]),
               Kdot=abs(g.Kdot - d[f"Kdot{slot}"]), b=np.abs(g.b - d[f"b_unsigned{slot}"]).max(), v=np.abs(g.dq - d[f"v{slot}"]).max())
    assert max(gap.values()) <= 1e-13, gap


# ---------- the new stage and step
def test_off_by_default_and_not_called_by_anything_else():
    s = setting()
    with pytest.raises(step.Refused):
        step.initialize(s, *bump(s.n))
    users = {p.name for p in (ROOT / "engine").rglob("*.py") if "sd_p4_constrained_step" in p.read_text()} - {"sd_p4_constrained_step.py"}
    assert users <= {"__init__.py", "sd_p4_packet_step.py", "sd_p4_scalar_step.py"}      # the operator package's own docstring, and the packet and phi steps, off and called by nothing else
    blob = lambda p: hashlib.sha1(b"blob %d\0" % len(p.read_bytes()) + p.read_bytes()).hexdigest()
    assert blob(ROOT / "engine/sd_p4_coupled_step.py").startswith("58600f50")    # F21 untouched


def test_every_stage_is_solved_from_its_own_matter(two):
    s, x, t = two
    h, (k1, k2, k3, k4, end) = s.dt, t.stages
    assert k1.inputs_sha == step.inputs_sha(x.q, x.p, x.x_w)
    assert k2.inputs_sha == step.inputs_sha(x.q + h / 2 * k1.dq, x.p + h / 2 * k1.dp, x.x_w + h / 2 * k1.dx_w)
    assert k4.inputs_sha == step.inputs_sha(x.q + h * k3.dq, x.p + h * k3.dp, x.x_w + h * k3.dx_w)
    assert end.inputs_sha == step.inputs_sha(t.after.q, t.after.p, t.after.x_w)
    assert all(g.residual[k] <= v for g in t.stages for k, v in step.LIMITS.items())


def orders(monkeypatch=None, stale=False, matter=bump):
    ends = []
    for k in (1, 2, 4):
        s = setting(m=12, n=72, dt=.05 / k)
        if stale:
            real, held = getattr(step.solve_stage, "real", step.solve_stage), []

            def old(*a, **b):
                g = real(*a, **b)
                held.append(g)
                if len(held) < 2 or not g.tag[0].isdigit():
                    return g
                o = held[-2]                                                     # rates made with the previous stage's lapse, metric and shift
                e = Action(12., o.shell_N, 1 / o.shell_X, 1 / o.shell_X, np.full(s.n, s.medium), o.b, s.beta, order=16).evaluate(a[1], a[2])
                return replace(g, dq=e["dq"], dp=e["dp"])
            old.real = real
            monkeypatch.setattr(step, "solve_stage", old)
        x, _ = run(s, matter, steps=4 * k)
        ends.append(np.r_[x.q.ravel(), x.x_w])
    a, b = np.abs(ends[0] - ends[1]).max(), np.abs(ends[1] - ends[2]).max()
    return np.log2(a / b)


@pytest.mark.parametrize("matter", (bump, full))
def test_fourth_order_in_time(matter):
    assert 3.6 < orders(matter=matter) < 4.4


def test_planted_stale_geometry_loses_the_order(monkeypatch):
    assert orders(monkeypatch, stale=True) < 1.5


def drift(m, n, h, matter):
    _, ts = run(setting(m, n, h), matter, steps=round(.25 / h))
    return {k: float(np.abs(sum(t.drift[k] for t in ts)).max()) for k in ("X", "A", "K", "wall")}


def test_solved_geometry_follows_its_own_rate():
    """Nothing in the solve asks for this. X and A answer to the rows (fourth order). K and the wall balance answer to the shells (second order, the
    shell-wise constant metric F23 declares). One is refined at a time. Longer runs: research/sd_p4_f23/refine.py."""
    a, b = drift(16, 128, 1 / 32, bump), drift(32, 128, 1 / 32, bump)
    assert all(a[k] / b[k] > 8 for k in ("X", "A")), (a, b)
    a, b = drift(32, 128, 1 / 32, narrow), drift(32, 256, 1 / 64, narrow)
    assert all(3 < a[k] / b[k] < 5 for k in ("K", "wall")), (a, b)


def test_engine_reader_agrees():
    """H, M, H' and M' by native_geometry on every row."""
    got = {}
    for m, n in ((16, 128), (32, 256)):
        s = setting(m, n, 1 / 64)
        x, ts = run(s, bump, 1)
        r = step.readback(s, ts[0].stages[-1], x.q, x.p, x.x_w)
        got[m] = {k: float(np.abs(r[k]).max()) for k in r}
        assert np.allclose(r["Hdot"], r["Hdot2"], atol=1e-9) and np.allclose(r["Mdot"], r["Mdot2"], atol=1e-9)
    assert all(got[16][k] / got[32][k] > 4 for k in ("Hdot", "Mdot")), got


def test_wall_defect_is_read_and_expected(two):
    w = two[2].stages[-1].wall
    assert w["j"] == 0. and abs(w["slope_rate"]) < 1e-9
    assert set(w) >= {"R_M", "delta", "slope_rate_expected", "X_slope", "N_slope", "q_lean", "v_lean", "j_lean"}


def test_planted_wrong_wall_law_is_seen(monkeypatch):
    """Leave the shear out of the wall's own law: X no longer follows its rate, and more rows don't cure it."""
    good, real = drift(32, 128, 1 / 32, full)["X"], step.solve_stage

    def wrong(s, q, p, x_w, *a, **k):
        g = real(s, q, p, x_w, *a, **k)
        return replace(g, dx_w=(1 + x_w) * g.K / 3)
    monkeypatch.setattr(step, "solve_stage", wrong)
    a, b = drift(16, 128, 1 / 32, full)["X"], drift(32, 128, 1 / 32, full)["X"]
    assert b > 20 * good and a / b < 1.5, (good, a, b)


def receipt(q, v, slopes=((0., 0.),) * 4, **k):
    return step.SlopeReceipt(**{**dict(samples=step.samples_sha(q, v), chart=step.CHART, operator=step.operator_digest(), slopes=slopes, source="0" * 64,
                                       method="derivative of the cosines, by hand", made_by="test", checked_by="another"), **k})


def test_the_start_is_qualified_by_a_receipt_and_not_by_a_fit():
    s, (q, v) = setting(scope="field-only control"), full(128)
    with pytest.raises(step.Refused, match="unqualified"):                       # no receipt is not a pass
        step.initialize(s, q, v, enabled=True)
    x = step.initialize(s, q, v, receipt=receipt(q, v), enabled=True)
    assert x.receipt == receipt(q, v).sha() and step.trial(s, x, enabled=True).after.receipt == x.receipt
    with pytest.raises(step.Refused, match="unqualified"):
        step.trial(s, replace(x, receipt=""), enabled=True)
    other = np.array(q)
    other[7, 0] = np.nextafter(other[7, 0], 1.)
    for bad, match in ((receipt(other, v), "other samples"), (receipt(q, v, operator="1" * 64), "other samples"), (receipt(q, v, chart="areal"), "other samples"),
                       (receipt(q, v, checked_by="test"), "checked by another"), (receipt(q, v, ((2e-6, 2e-6),) + ((0., 0.),) * 3), "not flat"),
                       (receipt(q, v, ((9e-7, 2e-6),) + ((0., 0.),) * 3), "unresolved")):
        with pytest.raises(step.Refused, match=match):
            step.initialize(s, q, v, receipt=bad, enabled=True)
    assert step.initialize(setting(), q, v, enabled=True).receipt == ""          # made up: may run, and says it is unqualified


def test_a_fit_through_the_last_shells_is_fooled_both_ways():
    """Finch's two cases (Dec 22 2026). This is why the fits are recorded and never judged."""
    for n, seen in ((1024, 6.83e-5), (2048, 2.26e-6)):                           # flat at the wall, and the fit sees a slope
        r = (np.arange(n) + .5) * 12 / n
        assert abs(step.lean(.1 * np.cos(np.pi * (r - 12) / .25)[:, None])[0]) == pytest.approx(seen, rel=.01)
    n = 1024
    r, c = (np.arange(n) + .5) * 12 / n, (np.arange(n - 6, n) + .5) * 12 / n
    y = np.prod([(r - a) / (12 - a) for a in c], axis=0)
    y *= 2e-6 / sum(1 / (12 - a) for a in c)                                     # leans by 2e-6, and is zero on the last six shells
    assert step.lean(y[:, None])[0] == 0.


def test_the_stage_digest_binds_everything_it_was_judged_on(two):
    g = two[2].stages[1]
    changed = [replace(g, Xdot=g.Xdot * (1 + 1e-15)), replace(g, Adot=g.Adot * (1 + 1e-15)), replace(g, warm=g.warm * (1 + 1e-15)),
               replace(g, residual=type(g.residual)({**g.residual, "H": 0.})), replace(g, wall=type(g.wall)({**g.wall, "delta": 0.}))]
    assert len({g.sha(), *(c.sha() for c in changed)}) == 6


def test_current_is_judged_apart_from_the_sum():
    """Finch's case: with R_M = 0 these two cancel in the wall defect. The current still has to be refused."""
    assert abs(step.wall_defect(1.2, 2.5e-7, 0., 1e-6)) < 1e-20
    with pytest.raises(step.Refused, match="current at the wall"):
        step.no_current(2.5e-7)


# ---------- refusals
def test_refusals(two, monkeypatch):
    s, x, _ = two
    with pytest.raises(step.Refused, match="reach"):
        y = step.initialize(setting(dt=.2), *bump(s.n), enabled=True)
        step.trial(setting(dt=.2), y, enabled=True)
    for other in (setting(dt=s.dt / 2), setting(scope="something else"), replace(s, unit=2 * UNIT)):
        with pytest.raises(step.Refused, match="another setting"):
            step.trial(other, x, enabled=True)
    bad = np.array(x.q)
    bad[3, 0] = np.nan
    with pytest.raises(step.Refused):
        step.initialize(s, bad, np.zeros_like(bad), enabled=True)
    with monkeypatch.context() as k:                                             # the residual is judged on the returned stage
        k.setattr(step, "LIMITS", {**step.LIMITS, "H": 0.})
        with pytest.raises(step.Refused, match="over its limit in H"):
            step.solve_stage(s, x.q, x.p, x.x_w, x.warm, "strict")


# ---------- restart and late veto
CHILD = """
import sys
from pathlib import Path
from engine import sd_p4_constrained_step as step
import tests.test_sd_p4_constrained_step as T
path, index, state_sha, head = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
s = T.setting()
f = step.Frontier(s.identity(), index, state_sha, head)
x = step.resume(s, path.read_bytes(), expected=f)
for _ in range(2):
    t = step.trial(s, x, enabled=True)
    f = step.accept(s, path, t, expected=f, enabled=True)
    x = t.after
print(f.index, f.state_sha, f.head)
"""


def walk(s, path, steps):
    x = step.initialize(s, *bump(s.n), enabled=True)
    f = step.seal_initial(s, path, x, enabled=True)
    for _ in range(steps):
        t = step.trial(s, x, enabled=True)
        f = step.accept(s, path, t, expected=f, enabled=True)
        x = t.after
    return x, f


def test_fresh_process_restart_is_byte_identical(tmp_path):
    s = setting()
    _, whole = walk(s, tmp_path / "whole.json", 4)
    _, half = walk(s, tmp_path / "half.json", 2)
    out = subprocess.run([sys.executable, "-B", "-c", CHILD, str(tmp_path / "half.json"), str(half.index), half.state_sha, half.head],
                         cwd=ROOT, env={**os.environ, "PYTHONPATH": str(ROOT)}, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert out.stdout.split() == [str(whole.index), whole.state_sha, whole.head]
    assert (tmp_path / "half.json").read_bytes() == (tmp_path / "whole.json").read_bytes()


def test_stale_other_and_damaged_checkpoints_are_refused(tmp_path):
    s, path = setting(), tmp_path / "c.json"
    x0 = step.initialize(s, *bump(s.n), enabled=True)
    f0 = step.seal_initial(s, path, x0, enabled=True)
    t1 = step.trial(s, x0, enabled=True)
    with pytest.raises(step.Refused, match="already there"):
        step.seal_initial(s, path, x0, enabled=True)
    f1 = step.accept(s, path, t1, expected=f0, enabled=True)
    raw = path.read_bytes()
    for bad, match in ((lambda: step.resume(s, raw, expected=f0), "frontier"),                                 # stale
                       (lambda: step.resume(s, raw, expected=replace(f1, head="0" * 64)), "frontier"),         # another history
                       (lambda: step.resume(setting(scope="other arm"), raw, expected=f1), "another setting"),
                       (lambda: step.resume(s, raw[:-9] + raw[-8:], expected=f1), None),                        # damaged
                       (lambda: step.accept(s, path, t1, expected=f0, enabled=True), "frontier"),              # the same step twice
                       (lambda: step.accept(s, path, t1, expected=f1, enabled=True), "does not follow")):
        with pytest.raises(step.Refused, match=match):
            bad()
        assert path.read_bytes() == raw


def test_late_veto_and_failed_write_change_nothing(tmp_path, monkeypatch):
    s, path = setting(), tmp_path / "c.json"
    x = step.initialize(s, *bump(s.n), enabled=True)
    f = step.seal_initial(s, path, x, enabled=True)
    t, raw, sha = step.trial(s, x, enabled=True), path.read_bytes(), x.sha()
    seen = []
    with pytest.raises(step.Refused, match="late veto"):
        step.accept(s, path, t, expected=f, veto=lambda y: seen.append(y) or False, enabled=True)
    assert seen == [t] and path.read_bytes() == raw and x.sha() == sha
    with monkeypatch.context() as k:
        k.setattr(atomic_io.os, "replace", lambda *a: (_ for _ in ()).throw(OSError("disk")))
        with pytest.raises(OSError):
            step.accept(s, path, t, expected=f, enabled=True)
    assert path.read_bytes() == raw and [p.name for p in tmp_path.iterdir()] == ["c.json"]
    assert step.accept(s, path, t, expected=f, veto=lambda y: True, enabled=True) == step.frontier(t.after)


# ---------- optional pre-consumption stage check
def test_stage_check_same_inputs_tag_time_and_no_op_parity(two):
    s, x, unchecked = two
    seen = []

    def check(tag, tau, q, p, x_w, stage):
        assert stage.tag == f"0:{tag}"
        assert stage.inputs_sha == step.inputs_sha(q, p, x_w)
        assert stage.sha() == unchecked.stages[len(seen)].sha()
        assert not q.flags.writeable and not p.flags.writeable
        assert not stage.dq.flags.writeable
        seen.append((tag, tau, stage.inputs_sha))
        return True

    checked = step.trial(s, x, enabled=True, check=check)
    assert [(tag, tau) for tag, tau, _ in seen] == [
        ("k1", 0.), ("k2", s.dt / 2), ("k3", s.dt / 2),
        ("k4", s.dt), ("end", s.dt),
    ]
    assert seen[1][2] != seen[2][2] and seen[3][2] != seen[4][2]
    assert checked.row == unchecked.row
    assert step.encode(s, checked.after) == step.encode(s, unchecked.after)
    assert [g.sha() for g in checked.stages] == [g.sha() for g in unchecked.stages]


@pytest.mark.parametrize("verdict", (False, None, "unresolved", 1))
def test_bad_midpoint_is_not_used(two, tmp_path, monkeypatch, verdict):
    s, x, _ = two
    path = tmp_path / "c.json"
    frontier = step.seal_initial(s, path, x, enabled=True)
    raw = path.read_bytes()
    solved, checked = [], []
    solve = step.solve_stage

    def record(s, q, p, w, warm, tag):
        solved.append(tag)
        return solve(s, q, p, w, warm, tag)

    def check(tag, *_):
        checked.append(tag)
        return True if tag == "k1" else verdict

    monkeypatch.setattr(step, "solve_stage", record)
    with pytest.raises(step.Refused, match="stage check refused at 0:k2"):
        step.trial(s, x, enabled=True, check=check)
    assert solved == ["0:k1", "0:k2"]
    assert checked == ["k1", "k2"]
    assert path.read_bytes() == raw and step.frontier(x) == frontier
    assert step.frontier(step.resume(s, raw, expected=frontier)) == frontier


def test_endpoint_check_and_exceptions_refuse(two, tmp_path):
    s, x, _ = two
    path = tmp_path / "c.json"
    frontier = step.seal_initial(s, path, x, enabled=True)
    raw = path.read_bytes()
    with pytest.raises(step.Refused, match="stage check refused at 0:end"):
        step.trial(s, x, enabled=True, check=lambda tag, *_: tag != "end")

    for pick in (2, 3, 5):
        def mutate(*args):
            arg = args[pick]
            (arg.dq if pick == 5 else arg).setflags(write=True)
            return True
        with pytest.raises(step.Refused, match="stage check raised at 0:k1") as exc:
            step.trial(s, x, enabled=True, check=mutate)
        assert isinstance(exc.value.__cause__, ValueError)
    assert path.read_bytes() == raw and step.frontier(x) == frontier


def test_hook_is_still_off_by_default(two):
    s, x, _ = two
    seen = []
    with pytest.raises(step.Refused, match="off by default"):
        step.trial(s, x, check=lambda *args: seen.append(args) or True)
    assert not seen
    with pytest.raises(step.Refused, match="stage check must be callable"):
        step.trial(s, x, enabled=True, check=True)


# ---------- the other wall rows (wall_ops5, #696), by name only
def test_degree_five_wall_rows_are_exact_and_only_the_wall_moves():
    for z in (F(0), F(1, 2), F(3, 2)):
        w = wall_ops5.extension(z)
        assert all(sum(a * t**k for a, t in zip(w, wall_ops5.NODES)) == z**k for k in wall_ops5.POWERS)
        # the same weights by another route: Lagrange's polynomial for each node times 1 + s (z - node), s set by a zero slope at the wall
        for a, node in zip(w, wall_ops5.NODES):
            others = [t for t in wall_ops5.NODES if t != node]
            L = lambda x: prod(((x - t) / (node - t) for t in others), start=F(1))
            d = L(F(0)) * sum(-1 / t for t in others)
            assert a == L(z) * (1 - d / (L(F(0)) - node * d) * (z - node))
    for m in (8, 32, 128):
        new, old = wall_ops5.closed5(m), closed(m)
        assert all(a[:-2].tobytes() == b[:-2].tobytes() and a[-2:].tobytes() != b[-2:].tobytes() for a, b in zip(new[:3], old[:3]))
        assert not any(np.any(a[-2:, :m - 5]) for a in new[:3]) and not np.any(new[3][:-5])     # five rows deep: nearer the wall than a packet may come
    with pytest.raises(ValueError):
        wall_ops5.closed5(7)


def test_the_wall_is_the_old_one_unless_named_and_the_two_do_not_mix(two, tmp_path):
    s, x, t = two
    assert s.wall == "degree 4" and step.Settings(*(getattr(s, k) for k in s.__slots__[:7])) == s
    new = replace(s, wall="degree 5")
    y = step.initialize(new, *bump(s.n), enabled=True)
    u = step.trial(new, y, enabled=True)
    assert all(a.tobytes() == b.tobytes() for a, b in zip(step._grid(s.m, s.n, s.wall)["ops"], closed(s.m)))
    assert all(a.tobytes() == b.tobytes() for a, b in zip(step._grid(s.m, s.n, new.wall)["ops"], wall_ops5.closed5(s.m)))
    assert new.identity() != s.identity() and u.stages[-1].sha() != t.stages[-1].sha()
    assert [g.sha() for g in step.trial(s, x, enabled=True).stages] == [g.sha() for g in t.stages]     # after the other one has run
    path = tmp_path / "c.json"
    f = step.seal_initial(new, path, y, enabled=True)
    assert step.accept(new, path, u, expected=f, enabled=True) == step.frontier(u.after) == step.frontier(step.resume(new, path.read_bytes(), expected=step.frontier(u.after)))
    with pytest.raises(step.Refused):
        step.resume(s, path.read_bytes(), expected=step.frontier(u.after))
    with pytest.raises(step.Refused, match="another setting"):
        step.trial(s, y, enabled=True)
    for bad in ("", "degree 6", None, closed):
        with pytest.raises(step.Refused, match="by its name"):
            replace(s, wall=bad).check()


def test_degree_five_wall_gains_an_order_in_a_whole_stage():
    """Matter that touches the wall and keeps its conditions. The same q and p on every grid, one solved stage each. K and the wall mass against 128 rows of the new wall."""
    n = 512
    r = (np.arange(n) + .5) * 12 / n
    k = [brentq(lambda x: np.sin(x) - x * np.cos(x), np.pi * (i + .01), np.pi * (i + .4999)) / 12 for i in (1, 2, 3)]      # zero slope at 12, and what follows from it
    b = [np.sin(a * r) / (a * r) for a in k]
    q = np.column_stack([.05 + .1 * b[0] + .05 * b[1], np.sqrt(2) + .15 * b[0] - .05 * b[2]])
    v = np.column_stack([.03 - .1 * b[0] + .05 * b[1], .02 + .1 * b[1]])
    one, got = np.ones(n), {}
    p = np.asarray(Action(12., one, one, one, one, np.zeros(8), -.04, order=16).lift(q, v))
    for m, wall in ((16, "degree 4"), (32, "degree 4"), (16, "degree 5"), (32, "degree 5"), (128, "degree 5")):
        warm = np.zeros(3 * m + 2)
        warm[2 * m] = -.02
        g = step.solve_stage(replace(setting(m, n), wall=wall), q, p, 0., warm, "static")
        got[m, wall] = np.array([g.K, g.wall["mass"]])
    e = {i: np.abs(a - got[128, "degree 5"]) for i, a in got.items()}
    assert np.all(e[16, "degree 5"] > 20 * e[32, "degree 5"]), e        # fifth order would be 32, fourth 16
    assert np.all(e[32, "degree 5"] < e[32, "degree 4"]), e


def test_the_outside_reader_still_has_the_old_wall_rows():
    """readback() closes the wall its own way (lattice_wall, the degree-four ghosts). On a stage solved with the new rows its raw H and M show that difference, and nothing else."""
    s = replace(setting(32, 256), wall="degree 5")
    x = step.initialize(s, *full(s.n), enabled=True)
    g = step.solve_stage(s, x.q, x.p, x.x_w, x.warm, "reader")
    z = np.r_[g.x, g.A, g.K, g.N1, g.Kdot]
    gap = geometry_solver.equations(z, g.source, closed(32)) - geometry_solver.equations(z, g.source, wall_ops5.closed5(32))
    read = step.readback(s, g, x.q, x.p, x.x_w)
    for raw, d in ((read["H"], gap[:32]), (read["M"], gap[32:64])):
        assert np.abs(raw[-2:]).max() > 5 * np.abs((raw - d)[-2:]).max()
        assert not np.any(d[:-2])


# ---------- the solved wall (wall_solved), by name only
K_WALL = [brentq(lambda x: np.sin(x) - x * np.cos(x), np.pi * (i + .01), np.pi * (i + .4999)) / 12 for i in (1, 2, 3)]


def modes(n):
    """Matter at the wall made of the wave equation's own modes there: q' = 0 and q''' + 2 q''/R = 0."""
    b = [np.sinc(k * (np.arange(n) + .5) * 12 / n / np.pi) for k in K_WALL]
    return np.column_stack([.05 + .1 * b[0] + .05 * b[1], np.sqrt(2) + .15 * b[0] - .05 * b[2]]), np.column_stack([.03 - .1 * b[0] + .05 * b[1], .02 + .1 * b[1]])


def solved(m=16, n=128, dt=1 / 32, scope="made up"):
    return replace(setting(m, n, dt, scope), wall=step.SOLVED)


def own_rate_gap(s):
    """One stage moved both ways along its own motion and solved again: the rate of the solved K and wall mass, less what the equations on that stage say."""
    x = step.initialize(s, *modes(s.n), enabled=True)
    g, e, o = step.solve_stage(s, x.q, x.p, x.x_w, x.warm, "at"), 2.**-7, {}
    for i in (-2, -1, 1, 2):
        k = step.solve_stage(s, x.q + i * e * g.dq, x.p + i * e * g.dp, x.x_w + i * e * g.dx_w, g.warm, "moved")
        o[i] = np.array([k.K, k.wall["mass"]])
    return np.abs((8 * (o[1] - o[-1]) - (o[2] - o[-2])) / (12 * e) - np.array([g.Kdot, g.wall["power"]]))


def test_solved_wall_rows_are_exact():
    # another route to the same weights: with p(z) = w + z^2 g(z), g is the quartic through (x_i - w) / z_i^2
    last = wall_solved.NODES[1:]
    L = lambda a, z: prod(((z - t) / (a - t) for t in last if t != a), start=F(1))
    for z in (F(1, 2), F(3, 2)):
        want = [z**2 * L(a, z) / a**2 for a in last]
        assert wall_solved.ghost(z) == (1 - sum(want), *want)
    want = [2 * L(a, F(0)) / a**2 for a in last]
    assert wall_solved.bend() == (-sum(want), *want)
    for m in (8, 64):
        c, old = wall_solved.closure(m), closed(m)
        assert c["D1"][:-2].tobytes() == old[0][:-2].tobytes() and c["D2"][:-2].tobytes() == old[1][:-2].tobytes()
        assert not np.any(c["D1"][-2:, :m - 5]) and not np.any(c["bent"][:-5])
        z, stencil = np.arange(m) + .5 - m, np.array([-1, 16, -30, 16, -1]) / 12
        for k in wall_solved.POWERS[1:]:                                                          # the last row makes of z^k what the difference makes of it with the true ghosts
            assert abs(c["D2"][-1] @ z**k * (12 / m)**2 - stencil @ (z[-1] + np.arange(-2., 3.))**k) < 1e-9
            assert abs(c["bent"] @ z**k * (12 / m)**2 - 2 * (k == 2)) < 1e-9
    with pytest.raises(ValueError):
        wall_solved.closure(7)


def test_the_matter_basis_fits_a_round_wall_and_the_old_one_does_not():
    n, y = 32, np.random.default_rng(3).standard_normal(32)
    r = 12 - np.linspace(0., .15, 8)
    P, G = wall_solved.basis(n, 12., r)
    d = np.linalg.lstsq(np.vander(r - 12, 7, increasing=True), P @ y, rcond=None)[0]                                      # any shells: the end is one polynomial of sixth degree in r
    assert abs(d[1]) < 1e-9 and abs(6 * d[3] + 2 / 12 * 2 * d[2]) < 1e-6 * abs(d[2]) and abs((G @ y)[0]) < 1e-13
    err = {}
    for name, make in (("old", action.basis), ("new", wall_solved.basis)):
        for n in (128, 256):
            z, w = np.polynomial.legendre.leggauss(16)
            r, c = ((np.arange(2 * n)[:, None] + (1 + z) / 2) * 6 / n).ravel(), (np.arange(n) + .5) * 12 / n
            P, G = make(n, 12., r)
            w, u = np.tile(w, 2 * n) * r * r, np.sinc(K_WALL[0] * c / np.pi)
            err[name, n] = np.abs(np.linalg.solve((P.T.multiply(w) @ P).toarray(), -(G.T.multiply(w) @ (G @ u))) + K_WALL[0]**2 * u).max()
    assert err["old", 128] < 2.3 * err["old", 256] and err["new", 128] > 3.5 * err["new", 256] and err["new", 256] < 1e-2 * err["old", 256], err


def test_solved_wall_jacobian():
    m, rng = 16, np.random.default_rng(5)
    c, z = wall_solved.closure(m), 1e-2 * rng.standard_normal(3 * m + 2)
    src, at, load, v = rng.standard_normal((5, m)), rng.standard_normal(5), rng.standard_normal(m + 1), rng.standard_normal(3 * m + 2)
    want = wall_solved.equations(z + 1e-30j * v, src, at, load, c, .01).imag / 1e-30
    assert np.abs(wall_solved.jacobian(z, src, load, c, .01) @ v - want).max() < 1e-12 * np.abs(want).max()


def test_the_equations_hold_on_the_wall_and_the_balance_there_closes():
    s = solved(32, 256)
    x = step.initialize(s, *modes(s.n), enabled=True)
    g = step.solve_stage(s, x.q, x.p, x.x_w, x.warm, "wall")
    assert set(g.residual) == set(step.SOLVED_LIMITS) and all(g.residual[k] <= v for k, v in step.SOLVED_LIMITS.items())
    assert "M" not in g.residual                                                             # A against its integral is no reading of the momentum constraint
    assert 0 < abs(g.wall["H_raw"]) < 1e-6 and 0 < g.wall["M_raw"] < 1e-6                    # the witnesses don't share the solve's rows: small, and not nothing
    gap = {w: own_rate_gap(replace(s, wall=w)) for w in step.WALLS}
    assert all(np.all(5 * gap[step.SOLVED] < gap[w]) for w in ("degree 4", "degree 5")), gap
    assert np.all(own_rate_gap(solved(16, 256)) > 20 * gap[step.SOLVED])


@pytest.mark.parametrize("fault", ("old matter basis", "A by differences"))
def test_two_of_the_three_parts_are_not_enough(monkeypatch, fault):
    s = solved(64, 512)
    good = own_rate_gap(s)
    monkeypatch.setattr(step, "_grids", {})
    monkeypatch.setattr(wall_solved, "_nodes", {})
    if fault == "old matter basis":
        monkeypatch.setattr(wall_solved, "basis", action.basis)
    else:
        def fitted(self, q, p, m):
            """r^3 A / X^3 from the older walls' own rows for A: differences, and the face weights at the wall."""
            r, L = (np.arange(m) + .5) * 12 / m, self.L.reshape(self.n, -1)[:, 0]
            P, G = wall_solved.basis(self.n, 12., r)
            k = (2 * np.arange(m) + 1) * (self.n // m) // 2                                        # the rows lie between two shells
            j = -((P @ self.solve(p)) * (G @ q)).sum(1) * ((L[k - 1] + L[k]) / 2)**3
            _, _, DA, face = wall_ops5.closed5(m)
            A = np.linalg.solve(DA + np.diag(3 / r), j)
            return np.r_[r**3 * A, face @ (r**3 * A)]
        monkeypatch.setattr(wall_solved.WallAction, "moment", fitted)
    bad = own_rate_gap(s)
    assert bad[1] > 3 * good[1] and (fault != "old matter basis" or bad[0] > 3 * good[0]), (good, bad)              # A is in the wall mass only


def test_solved_wall_is_by_name_whole_and_separate(two, tmp_path):
    s, x, t = two
    new = solved()
    y = step.initialize(new, *bump(new.n), enabled=True)
    u = step.trial(new, y, enabled=True)
    assert s.wall == "degree 4" and [g.sha() for g in step.trial(s, x, enabled=True).stages] == [g.sha() for g in t.stages]
    path = tmp_path / "c.json"
    f = step.seal_initial(new, path, y, enabled=True)
    f = step.accept(new, path, u, expected=f, enabled=True)
    back = step.resume(new, path.read_bytes(), expected=f)
    assert step.trial(new, back, enabled=True).after.sha() == step.trial(new, u.after, enabled=True).after.sha()
    for other in ("degree 4", "degree 5"):
        with pytest.raises(step.Refused):
            step.resume(replace(new, wall=other), path.read_bytes(), expected=f)
    with pytest.raises(step.Refused, match="256 rows"):
        solved(128, 1024, scope="a real one").check()
    with pytest.raises(step.Refused, match="made-up scopes only"):                              # enough rows, and a slope receipt couldn't help
        step.initialize(solved(step.ROWS, 1024, scope="a real one"), *bump(1024), enabled=True)
    with pytest.raises(step.Refused, match="made-up scopes only"):
        step.trial(solved(step.ROWS, 1024, scope="a real one"), y, enabled=True)
    with pytest.raises(step.Refused, match="made-up scopes only"):
        step.solve_stage(solved(step.ROWS, 1024, scope="a real one"), y.q, y.p, 0., y.warm, "straight in")
    with pytest.raises(step.Refused, match="CB2"):
        step.solve_stage(new, x.q, x.p, 0., y.warm, "static", background=np.zeros((5, 1)))
    # a wall value that jumps must not throw the solve off the K < 0 branch
    far = step.solve_stage(new, y.q, y.p, 2e-3, y.warm, "jump")
    assert abs(far.K - step.solve_stage(new, y.q, y.p, 0., y.warm, "stay").K) < 1e-2 * abs(far.K)


def test_fourth_order_in_time_on_the_solved_wall():
    ends = []
    for k in (1, 2, 4):
        s = solved(12, 72, .05 / k)
        x, _ = run(s, modes, 4 * k)
        ends.append(np.r_[x.q.ravel(), x.p.ravel(), x.x_w])
    assert np.abs(ends[0] - ends[1]).max() > 12 * np.abs(ends[1] - ends[2]).max()


def test_a_wave_reaches_the_wall_as_a_separate_solver_says():
    """On coarse rows, up to the highest pressure. The full bounce at 256 rows is research/sd_p4_f23/bounce.py."""
    from research.sd_p4_f23 import bounce
    a = bounce.main(64, 256, 32, 4.25)
    assert a[0, 6] < 1e-6 and abs(a[-1, 6] - bounce.PRESSURE[1]) < 1e-7                      # of 8.6e-4
    assert np.abs(a[:, 4] - a[0, 4] - a[:, 5]).max() < 2.5e-4 and a[0, 4] - a[-1, 4] > 2.5e-3               # 1.8e-4 here, 5.7e-8 at 256 rows
