"""W1 G4 stepping check: every reading and hold point can discriminate (cases that must pass and must fail).

No engine state and no time step: the registry and the feeding wrap on a toy grid, the u-solve source edits,
and the scorer on the stored W1 records (which must reproduce DESIGN r2's stored as-coded numbers).
"""
import copy
import hashlib
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from research.w1_stepcheck import repair, score

ROOT = Path(__file__).resolve().parents[1]


class ToyGrid:
    n = 6

    def cell_derivative_fourth(self, values, *, parity):
        return np.asarray(values, float) * 2.0

    def cell_second_derivative_fourth(self, values, *, parity):
        return np.asarray(values, float) * 3.0

    def cell_derivative(self, values, *, parity):
        return np.asarray(values, float)


def alpha_and_u(scale=1e-9):
    u = np.array([5, 4, 3, 2, 1, 0], float) * scale
    return 1.0 + u, u


@pytest.fixture
def wrapped():
    reg = repair.Registry(feed=True, window=3)
    originals = repair.install(reg, (ToyGrid,))
    yield reg, ToyGrid()
    repair.uninstall(originals)


def test_feeding_uses_u_and_logs_caller(wrapped):
    reg, g = wrapped
    alpha, u = alpha_and_u()
    reg.register(alpha, u)
    assert np.array_equal(g.cell_derivative_fourth(alpha, parity=1), u * 2.0)
    assert np.array_equal(g.cell_second_derivative_fourth(alpha.copy(), parity=1), u * 3.0)
    s = reg.summary()
    assert s["hold_count"] == 0 and s["alpha_calls_total"] == 2
    assert all("test_feeding_uses_u_and_logs_caller" in k for k in s["alpha_calls_by_method_caller"])
    other = np.linspace(0.5, 0.9, 6)
    assert np.array_equal(g.cell_derivative_fourth(other, parity=1), other * 2.0)
    assert reg.summary()["alpha_calls_total"] == 2


def test_register_only_does_not_substitute():
    reg = repair.Registry(feed=False)
    originals = repair.install(reg, (ToyGrid,))
    try:
        alpha, _ = alpha_and_u()
        reg.register(alpha, alpha - 1.0)
        assert np.array_equal(ToyGrid().cell_derivative_fourth(alpha, parity=1), alpha * 2.0)
        assert reg.summary()["alpha_calls_total"] == 1
    finally:
        repair.uninstall(originals)


def test_older_solve_is_a_hold_newest_is_not(wrapped):
    reg, g = wrapped
    a1, u1 = alpha_and_u(1e-9)
    a2, u2 = alpha_and_u(2e-9)
    reg.register(a1, u1)
    reg.register(a2, u2)
    g.cell_derivative_fourth(a2, parity=1)
    assert reg.summary()["hold_count"] == 0
    g.cell_derivative_fourth(a1, parity=1)
    assert reg.summary()["holds"] == {"older_solve_not_newest": 1}


def test_unmatched_alpha_at_an_alpha_site_holds_and_window_evicts(wrapped):
    reg, g = wrapped

    def d(x):                                           # one caller, so one site
        return g.cell_derivative_fourth(x, parity=1)

    a1, u1 = alpha_and_u(1e-9)
    reg.register(a1, u1)
    for step in range(2):                               # the same call line each time, as in each engine step
        d(a1)                                           # 1st: matched, so an alpha site; 2nd: unmatched there
        for k in range(3 * (step == 0)):                # window 3: a1 falls out
            reg.register(*alpha_and_u(1e-8 * (k + 2)))
    s = reg.summary()
    assert s["holds"] == {"unmatched_alpha_like_at_alpha_site": 1}
    assert s["unmatched_alpha_like_elsewhere_total"] == 0


def a_like(e=2.0**-53, n=6):
    """An a-like array (AMENDMENT 2 s2): last cell exactly 1, the others a few units of 2^-53 away."""
    return 1.0 + 2 * e * np.round(np.linspace(-6, 0, n))


def test_a_like_input_at_a_non_alpha_site_is_logged_not_held(wrapped):
    reg, g = wrapped
    alpha, u = alpha_and_u()
    v = a_like()
    assert repair.alpha_like(v, 1)
    reg.register_metric(v, np.full(6, 1.0 + 2.0**-52))
    reg.register(alpha, u)
    g.cell_derivative_fourth(alpha, parity=1)           # an alpha site
    g.cell_derivative_fourth(v, parity=1)               # a, at another site
    s = reg.summary()
    assert s["hold_count"] == 0 and s["unmatched_alpha_like_elsewhere_total"] == 1
    assert list(s["unmatched_alpha_like_elsewhere"])[0].startswith("a | cell_derivative_fourth | ")
    assert s["unmatched_alpha_like_elsewhere_not_a_or_b"] == {}
    assert s["alpha_calls_total"] == 1                  # the a call is not in the alpha call list
    w = a_like() + 0.0
    w[0] += 2.0**-50                                    # alpha-like, but neither a nor b
    g.cell_derivative_fourth(w, parity=1)
    assert len(reg.summary()["unmatched_alpha_like_elsewhere_not_a_or_b"]) == 1
    assert reg.summary()["hold_count"] == 0             # a hold only at scoring


def test_both_solver_file_names_give_equal_call_lists():
    """The u-solve source keeps cmc_gauge.py's line numbers; both files are named cmc_gauge.py in the chain."""
    lists = []
    for fname in (f"<git {repair.GAUGE_REV}:engine/cmc_gauge.py, u-solve>", "/x/engine/cmc_gauge.py"):
        reg = repair.Registry(feed=False)
        originals = repair.install(reg, (ToyGrid,))
        try:
            ns = {"g": ToyGrid()}
            exec(compile("def project(a):\n    return g.cell_derivative_fourth(a, parity=1)\n", fname, "exec"), ns)
            alpha, u = alpha_and_u()
            reg.register(alpha, u)
            ns["project"](alpha)
        finally:
            repair.uninstall(originals)
        lists.append(reg.summary()["alpha_calls_by_method_caller"])
    assert lists[0] == lists[1] and all(" | cmc_gauge.py:project:2 < " in k for k in lists[0])


def test_alpha_like_definition():
    a, _ = alpha_and_u()
    assert repair.alpha_like(a, 1)
    assert not repair.alpha_like(a, -1)
    assert not repair.alpha_like(np.ones(6), 1)                   # every cell exactly 1 (a, b at t = 0)
    b = a.copy(); b[-1] = 1.0 + 1e-13
    assert not repair.alpha_like(b, 1)                             # last cell not exactly 1
    c = a.copy(); c[0] = 1.0 + 2e-6
    assert not repair.alpha_like(c, 1)                             # a cell beyond 1e-6


def test_collision_newest_wins_and_is_counted(wrapped):
    reg, g = wrapped
    alpha, u = alpha_and_u()
    u2 = u + np.array([1e-18, 0, 0, 0, 0, 0])                      # same 1 + u bytes, different u
    assert np.array_equal(1.0 + u2, alpha)
    reg.register(alpha, u)
    reg.register(alpha, u2)
    assert np.array_equal(g.cell_derivative_fourth(alpha, parity=1), u2 * 2.0)
    s = reg.summary()
    assert s["collisions"] == 1 and s["max_collision_u_difference"] == pytest.approx(1e-18)
    assert s["hold_count"] == 0


def test_alpha_into_an_unfed_method_is_a_hold(wrapped):
    reg, g = wrapped
    alpha, u = alpha_and_u()
    reg.register(alpha, u)
    g.cell_derivative(alpha, parity=1)
    assert reg.summary()["holds"] == {"alpha_to_unfed_method": 1}


def test_u_solve_source_is_three_lines_and_pinned():
    src = subprocess.check_output(["git", "show", f"{repair.GAUGE_REV}:engine/cmc_gauge.py"], cwd=ROOT, text=True)
    new = repair.u_source(ROOT)
    assert hashlib.sha256(new.encode()).hexdigest() == repair.U_SOURCE_SHA256
    changed = [(a, b) for a, b in zip(src.splitlines(), new.splitlines()) if a != b]
    assert len(src.splitlines()) == len(new.splitlines()) and len(changed) == 3
    assert changed[0][1].strip() == "bvec[i] = m[i] + rhs[i]"
    assert changed[1][1].strip() == "bvec[n - 1] = 0.0"
    for mf, line in repair.MUST_FAIL_LINES.items():
        v = repair.u_source(ROOT, mf)
        assert v.count(line) == 1 and v.index(line) < v.index("u = solve_banded")


def test_scorer_reproduces_stored_as_coded_numbers():
    st = {k: score.readings(v) for k, v in score.stored_records().items()}
    assert st["B1n"]["d"] + st["B2n"]["d"] == pytest.approx(-2.03e-13, abs=5e-16)
    assert st["B1n"]["late"] + st["B2n"]["late"] == pytest.approx(-1.22e-13, abs=5e-16)
    assert st["B1n"]["K_600"] - st["B1o"]["K_600"] == pytest.approx(3.08e-10, abs=5e-13)
    assert st["B2n"]["K_600"] - st["B2o"]["K_600"] == pytest.approx(6.08e-10, abs=5e-13)
    assert st["B2n"]["late_row_t"] == pytest.approx(0.429) and st["B1n"]["late_row_t"] == pytest.approx(0.429)
    # The stored as-coded rows read NOT REMOVED on all three, so the readings can fail.
    assert score.band("S", -2.03e-13) == "NOT REMOVED" and score.band("S_late", -1.22e-13) == "NOT REMOVED"
    as_coded = score.drift_reading({"1": st["B1n"]["K_600"], "2": st["B2n"]["K_600"]}, st)
    assert as_coded["verdict"] == "NOT REMOVED"
    old = score.drift_reading({"1": st["B1o"]["K_600"], "2": st["B2o"]["K_600"]}, st)
    assert old["verdict"] == "REMOVED"


def test_bands_edges():
    assert score.band("S", 1.0e-13) == "REMOVED" and score.band("S", 1.01e-13) == "UNEXPLAINED"
    assert score.band("S", -6e-14) == "REMOVED" and score.band("S", -9e-14) == "UNDECIDED"
    assert score.band("S", -1.2e-13) == "NOT REMOVED"
    assert score.band("S_late", 6e-14) == "REMOVED" and score.band("S_late", 7e-14) == "UNEXPLAINED"
    assert score.band("S_late", -4.5e-14) == "REMOVED" and score.band("S_late", -6e-14) == "UNDECIDED"
    assert score.band("S_late", -7.5e-14) == "NOT REMOVED"
    assert score.combine("REMOVED", "REMOVED", "REMOVED") == "REMOVED"
    assert score.combine("REMOVED", "UNEXPLAINED", "REMOVED") == "UNDECIDED"
    assert score.combine("NOT REMOVED", "NOT REMOVED", "NOT REMOVED") == "NOT REMOVED"


def test_control_matches_itself_and_catches_one_bit():
    st = score.stored_records()["B2n"]
    fresh = copy.deepcopy(st)
    fresh["per_step"] = fresh["per_step"][:2195]
    fresh["dense"] = [r for r in fresh["dense"] if r["step"] <= 2194]
    ok = score.control(fresh, st, score.W1_CPU)
    assert ok["bitwise"] and not ok["hold"] and ok["dense_rows_compared"] == 50 and ok["per_step_compared"] == 2195
    fresh["dense"][20]["K"][0] = float(np.nextafter(fresh["dense"][20]["K"][0], 1.0))
    bad = score.control(fresh, st, score.W1_CPU)
    assert bad["hold"] and bad["difference_count"] == 1
    other = score.control(fresh, st, "INTEL XEON PLATINUM 8573C")
    assert other["hold"] is (not other["d_B2n"] <= score.CONTROL_D_LIMIT)


def test_saved_clock_pin_matches_stored_record():
    rec = json.loads((ROOT / "results/research/w1_stepcheck_inputs/B2n-full.json").read_text())["saves"]["0.8235"]
    pinned = float(re.search(r"^SAVED_CLOCK_T = (\S+)", (ROOT / "research/w1_stepcheck/arms.py").read_text(), re.MULTILINE)[1])
    assert rec["step"] == 1098 and rec["t"] == pinned
