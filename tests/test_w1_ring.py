"""W1 ring convergence test and G4' lanes: every new reading and hold point can discriminate.

No engine state and no time step: the state-following alpha watch on a toy grid, the ring scorer on the stored
dr 0.05 arms (DESIGN r1 s5 hold 4) and on synthetic records, and the G4' scorer on the stored records, where it
must reproduce DRAFT r3 s6's must-fail numbers.
"""
import copy
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pytest

from research.w1_ring import score, watch
from research.w1_stepcheck import repair

ROOT = Path(__file__).resolve().parents[1]


class ToyGrid:
    n = 6

    def cell_derivative_fourth(self, values, *, parity):
        return np.asarray(values, float) * 2.0

    def cell_second_derivative_fourth(self, values, *, parity):
        return np.asarray(values, float) * 3.0

    def cell_derivative(self, values, *, parity):
        return np.asarray(values, float)


def ring_alpha(scale=1.1e-4):
    u = -np.array([5, 4, 3, 2, 1, 0], float) / 5 * scale
    return 1.0 + u, u


@pytest.fixture
def wrapped():
    reg = watch.Registry(feed=True, window=3)
    originals = repair.install(reg, (ToyGrid,))
    yield reg, ToyGrid()
    repair.uninstall(originals)


# ---------------------------------------------------------------- the alpha watch follows the state (hold 2)

def test_ring_sized_alpha_is_invisible_to_the_fixed_band_and_seen_by_the_new_one():
    a, u = ring_alpha()
    assert not repair.alpha_like(a, 1)                     # the stepping check's 1e-6 band misses the ring
    reg = watch.Registry(feed=True)
    assert reg.band is None and not reg.alpha_like(a, 1)   # before any solve: the old band
    reg.register(a, u)
    assert reg.band == pytest.approx(2 * 1.1e-4)
    assert reg.alpha_like(a, 1)
    far = a.copy(); far[0] = 1.0 - 3 * 1.1e-4               # beyond 2 max |u|
    assert not reg.alpha_like(far, 1)
    assert not reg.alpha_like(a, -1) and not reg.alpha_like(np.ones(6), 1)
    last = a.copy(); last[-1] = 1.0 + 1e-13
    assert not reg.alpha_like(last, 1)


def test_unmatched_ring_alpha_at_an_alpha_site_holds(wrapped):
    reg, g = wrapped

    def d(x):
        return g.cell_derivative_fourth(x, parity=1)

    a1, u1 = ring_alpha(1.1e-4)
    reg.register(a1, u1)
    stale = a1 + 1e-12                                     # an alpha the registry never saw, ring sized
    stale[-1] = 1.0
    got = [d(x) for x in (a1, stale)]                      # one call line, so one site
    assert np.array_equal(got[0], u1 * 2.0)                # fed: u, not alpha
    s = reg.summary()
    assert s["holds"] == {"unmatched_alpha_like_at_alpha_site": 1}
    assert s["alpha_like_band"]["max"] == pytest.approx(2.2e-4)


def test_ring_sized_a_elsewhere_is_logged_not_held(wrapped):
    reg, g = wrapped
    a1, u1 = ring_alpha()
    metric_a = a1 + 1e-9
    metric_a[-1] = 1.0
    reg.register_metric(metric_a, np.full(6, 2.0))
    reg.register(a1, u1)
    g.cell_derivative_fourth(a1, parity=1)
    g.cell_derivative_fourth(metric_a, parity=1)           # another site
    s = reg.summary()
    assert s["hold_count"] == 0 and list(s["unmatched_alpha_like_elsewhere"])[0].startswith("a | ")
    other = a1 + 2e-9
    other[-1] = 1.0
    g.cell_derivative_fourth(other, parity=1)
    assert len(reg.summary()["unmatched_alpha_like_elsewhere_not_a_or_b"]) == 1


def test_band_fixed_at_1e6_reproduces_the_stepping_check_registry():
    """With the band pinned to the old 1e-6, the new screen gives the stepping check's summary call for call."""
    sums = []
    for cls in (repair.Registry, watch.Registry):
        reg = cls(feed=True, window=3)
        if cls is watch.Registry:
            reg.factor = 0.0                       # band set below, after each registration
        originals = repair.install(reg, (ToyGrid,))
        try:
            g = ToyGrid()
            for k in range(5):
                u = np.array([5, 4, 3, 2, 1, 0], float) * 1e-9 * (k + 1)
                reg.register(1.0 + u, u)
                if cls is watch.Registry:
                    reg.band = repair.ALPHA_TOL
                g.cell_derivative_fourth(1.0 + u, parity=1)
                g.cell_second_derivative_fourth(1.0 + u, parity=1)
                if k == 3:
                    g.cell_derivative_fourth(1.0 + u * 1.5, parity=1)       # unmatched alpha-like
                    g.cell_derivative(1.0 + u, parity=1)                    # alpha to an unfed method
        finally:
            repair.uninstall(originals)
        s = reg.summary()
        s.pop("alpha_like_band", None)
        sums.append(s)
    assert sums[0] == sums[1]


# ---------------------------------------------------------------- ring scorer

def test_inputs_are_the_pinned_drive_copies():
    folder = ROOT / "results/research/w1_ring_inputs"
    sums = dict(reversed(line.split()) for line in (folder / "SHA256SUMS").read_text().splitlines())
    assert set(sums) == {"A1n-full.json", "A2n-full.json"}
    for n, h in sums.items():
        assert hashlib.sha256((folder / n).read_bytes()).hexdigest() == h


def test_scorer_check_on_the_dr005_arms():
    rep = score.self_check()
    assert rep["pass"]
    a = rep["dr_0.05_arms"]
    assert a["max_abs_E"] == pytest.approx(8.784e-8, rel=1e-4) and a["at_t"] == pytest.approx(1.941)
    assert a["R"] == pytest.approx(1.0, abs=1e-4) and a["verdict"] == "FAIL"
    assert a["window"][0] == pytest.approx(0.03) and a["window"][1] == pytest.approx(2.1)
    assert a["time_share"] < score.TIME_SHARE
    b = rep["dr_0.05_arms_divided_by_16"]
    assert b["R"] == pytest.approx(16.0, rel=1e-4) and b["verdict"] == "PASS"


@pytest.mark.parametrize("R,share,verdict", [
    (8.0, 0.0, "PASS (THIN)"), (10.0, 0.0, "PASS (THIN)"), (10.01, 0.0, "PASS"), (25.99, 0.0, "PASS"),
    (26.0, 0.0, "PASS (THIN)"), (32.0, 0.0, "PASS (THIN)"), (32.01, 0.0, "UNDECIDED"), (7.99, 0.0, "UNDECIDED"),
    (4.0, 0.0, "UNDECIDED"), (3.99, 0.0, "FAIL"), (1.0, 0.0, "FAIL"), (16.0, 0.25, "PASS"),
    (16.0, 0.2501, "UNDECIDED"), (1.0, 0.3, "UNDECIDED")])
def test_ring_verdict_edges(R, share, verdict):
    assert score.ring_verdict(score.BASELINE_E / R, R, share) == verdict


def test_absolute_line_alone_can_refuse_a_pass():
    assert score.ring_verdict(3.4e-8, 16.0, 0.0) == "UNDECIDED"


def synthetic_ring(E_peak=5.5e-9, t_peak=1.9, coarse_dt=7.5e-4, end=2.1, fine_stride=2):
    """Coarse and fine records whose extrapolation E has a known peak; the fine arm records every 2nd step."""
    n = round(end / coarse_dt)
    tc = np.arange(n + 1) * coarse_dt
    E = E_peak * np.exp(-((tc - t_peak) / 0.2) ** 2)
    Hf = E + 1e-10 * np.sin(tc)             # fine, at the common times
    Hc = 4 * Hf - 3 * E                     # so (4 Hf - Hc)/3 = E
    coarse = {"per_step": [{"step": k, "t": float(tc[k]), "H": [float(Hc[k])] * 6, "M": [0.0] * 6}
                           for k in range(n + 1)]}
    fine = {"per_step": [{"step": 2 * k, "t": float(tc[k]), "H": [float(Hf[k])] * 6, "M": [0.0] * 6}
                         for k in range(n + 1) if (2 * k) % fine_stride == 0]}
    return coarse, fine


def test_ring_reading_on_a_stride_two_fine_record():
    coarse, fine = synthetic_ring()
    rep = score.ring_reading(coarse, fine)
    assert rep["max_abs_E"] == pytest.approx(5.5e-9, rel=1e-6) and rep["R"] == pytest.approx(15.97, rel=1e-3)
    assert rep["verdict"] == "PASS" and rep["common_times"] == 2761
    bad = copy.deepcopy(fine)
    bad["per_step"][100]["t"] += 1e-11
    with pytest.raises(ValueError):
        score.ring_reading(coarse, bad)


def test_second_reading_extrapolates_and_takes_the_body_peak():
    r = (np.arange(100) + 0.5) * 0.025
    Mc = np.where((r > 0.5) & (r < 2), 4e-11, 0.0); Mc[0] = 9e-11
    Mf = np.where((r > 0.5) & (r < 2), 2e-11, 0.0); Mf[0] = 9e-11
    def rec(M):
        return {"saves": {"0.8235": {"t": 0.8235, "r": r.tolist(), "M_full": M.tolist()}}}
    rep = score.m_reading(rec(Mc), rec(Mf))
    assert rep["peak_abs_M_r_0.5_to_2"] == pytest.approx(4e-11 / 3) and 0.5 <= rep["at_r"] <= 2
    assert rep["centre_cells_0_5_extrapolated"][0] == pytest.approx(9e-11) and rep["scored"] is False


# ---------------------------------------------------------------- G4'

def _a6(name):
    return json.loads((ROOT / f"results/research/w1_fring_a6/arms/{name}.json").read_text())


def _stepcheck(name):
    return json.loads((ROOT / f"results/research/w1_stepcheck_inputs/{name}-full.json").read_text())


def test_g4p_reproduces_the_must_fail_table_of_r3():
    """r3 s6: old rows B1o 1.628e-11, B2o 1.706e-11 (D 7.76e-12); as coded B2n 4.996e-11. All FAIL."""
    b1o, b2o = _a6("B1"), _a6("B2")
    q1, q2 = score.g4p_Q(b1o), score.g4p_Q(b2o)
    assert q1["Q"] == pytest.approx(1.628e-11, rel=1e-3) and q1["steps"] == 549
    assert q2["Q"] == pytest.approx(1.706e-11, rel=1e-3) and q2["steps"] == 1097
    d = score.g4p_D(b1o, b2o)
    assert d["D"] == pytest.approx(7.76e-12, rel=1e-3) and d["steps"] == 549
    b2n = score.g4p_Q(_stepcheck("B2n"))
    assert b2n["Q"] == pytest.approx(4.996e-11, rel=1e-3)
    for v in (q1["Q"], q2["Q"], b2n["Q"]):
        assert score.band3(v, score.C) == "FAIL"
    assert score.band3(d["D"], score.C_D) == "FAIL"


def _flat(rec, scale):
    out = copy.deepcopy(rec)
    for r in out["per_step"]:
        r["H"] = [h * scale for h in r["H"]]
    return out


def test_g4p_verdicts():
    b1, b2 = _a6("B1"), _a6("B2")
    small = {"B1": _flat(b1, 1e-2), "B2": _flat(b2, 1e-2), "B1c": _flat(b1, 1e-2), "B2c": _flat(b2, 1e-2)}
    assert score.g4p(small)["verdict"] == "PASS"
    old = {"B1": b1, "B2": b2, "B1c": small["B1c"], "B2c": small["B2c"]}
    rep = score.g4p(old)
    assert rep["verdict"] == "FAIL" and rep["line_2_growth_between_step_sizes"]["D"] == pytest.approx(7.76e-12, rel=1e-3)
    no_ctrl = dict(old, B1c=b1)
    assert score.g4p(no_ctrl)["verdict"] == "INCONCLUSIVE"     # control fails: no FAIL, no PASS
    mid = {"B1": _flat(b1, 0.1), "B2": _flat(b2, 0.1), "B1c": small["B1c"], "B2c": small["B2c"]}
    assert score.g4p(mid)["line_1"]["B1"]["verdict"] == "PASS"   # 1.6e-12
    edge = {"B1": _flat(b1, 0.2), "B2": _flat(b2, 0.1), "B1c": small["B1c"], "B2c": small["B2c"]}
    assert score.g4p(edge)["line_1"]["B1"]["verdict"] == "INCONCLUSIVE"   # 3.3e-12
    assert score.g4p(edge)["verdict"] == "INCONCLUSIVE"


def test_band3_edges():
    assert score.band3(2.4e-12, score.C) == "PASS" and score.band3(2.41e-12, score.C) == "INCONCLUSIVE"
    assert score.band3(4.8e-12, score.C) == "INCONCLUSIVE" and score.band3(4.81e-12, score.C) == "FAIL"
    assert score.band3(6.78e-12, score.C_D) == "INCONCLUSIVE" and score.band3(6.79e-12, score.C_D) == "FAIL"


# ---------------------------------------------------------------- bit-for-bit comparisons

def test_same_numbers_catches_one_bit():
    rec = _a6("B2")
    a = {"per_step": rec["per_step"][:11], "dense": [], "saves": {}, "state_sha256": "x"}
    b = copy.deepcopy(a)
    assert score.same_numbers(a, b)["bitwise"]
    b["per_step"][7]["H"][3] = float(np.nextafter(b["per_step"][7]["H"][3], 1.0))
    bad = score.same_numbers(a, b)
    assert not bad["bitwise"] and bad["differences"] == ["per_step 7"]
    c = copy.deepcopy(a); c["state_sha256"] = "y"
    assert score.same_numbers(a, c)["differences"] == ["final state sha256"]
    assert score.same_numbers(a, c, with_state=False)["bitwise"]



# ---------------------------------------------------------------- AMENDMENT 2 (report-only lines, records only)

@pytest.mark.parametrize("E_peak", [8.784e-8, 8.784e-8 / 2, 8.784e-8 / 3.9, 8.784e-8 / 4.5, 8.784e-8 / 9,
                                    8.784e-8 / 16, 8.784e-8 / 27, 8.784e-8 / 40])
def test_report_only_lines_leave_the_verdict_alone(E_peak):
    coarse, fine = synthetic_ring(E_peak=E_peak)
    with_lines = score.ring_reading(coarse, fine)
    without = score.ring_reading(coarse, fine, report_only_lines=False)
    assert "dec6_bands_report_only" in with_lines and "dec6_bands_report_only" not in without
    assert with_lines["verdict"] == without["verdict"]
    assert {k: v for k, v in with_lines.items() if k not in ("fail_reading", "dec6_bands_report_only")} == without
    assert with_lines["dec6_bands_report_only"]["feeds_verdict"] is False


def test_scorer_check_verdicts_unchanged_with_the_report_only_lines():
    rep = score.self_check()
    a, b = rep["dr_0.05_arms"], rep["dr_0.05_arms_divided_by_16"]
    assert (a["verdict"], b["verdict"]) == ("FAIL", "PASS")
    assert a["fail_reading"].startswith("not ordinary fourth-order grid error")
    assert "centre and the Aa equation" in a["fail_reading"] and b["fail_reading"] is None
    assert a["dec6_bands_report_only"]["in_band"] == [] and b["dec6_bands_report_only"]["in_band"] == ["fourth_order"]


@pytest.mark.parametrize("R,bands,edge_first", [
    (1.6, ["edge_leak"], True), (2.6, ["edge_leak"], True), (2.61, [], False), (1.59, [], False),
    (3.2, ["second_order"], False), (5.0, ["second_order"], False), (12.0, ["fourth_order"], False),
    (20.0, ["fourth_order"], False), (16.0, ["fourth_order"], False)])
def test_dec6_bands_and_fail_text(R, bands, edge_first):
    assert score.dec6_report(R)["in_band"] == bands
    verdict = score.ring_verdict(score.BASELINE_E / R, R, 0.0)
    text = score.fail_reading(verdict, R)
    if verdict != "FAIL":
        assert text is None
    else:
        assert ("outer edge first" in text) == edge_first and ("Aa equation" in text) != edge_first


def test_last_cell_saves_are_ring_saves_only():
    from research.w1_ring import arms
    assert arms.LAST_CELL_SAVES["A"] == (0.8235, 1.6455, 2.1) and arms.LAST_CELL_SAVES["B"] == ()
    assert set(arms.LAST_CELL_SAVES["A"]) <= set(arms.SAVES["A"])
    for arm in arms.RING_ARMS:
        _, dr, _, div, end, steps, stride, _ = arms.ARMS[arm]
        dt = 0.03 * dr / div
        for t in arms.LAST_CELL_SAVES["A"]:
            k = round(t / dt)
            assert k <= steps and k % stride == 0 and abs(k * dt - t) < 1e-12

def test_driver_step_counts_match_the_arms_table():
    drv = (ROOT / "research/w1_ring/driver.py").read_text()
    arms = (ROOT / "research/w1_ring/arms.py").read_text()
    table = {name: (float(dr), int(div), float(end), int(steps)) for name, dr, div, end, steps in
             re.findall(r'"(\w+)": \("[AB]", ([\d.]+), "[fc]", (\d), ([\d.]+), (\d+), \d, \d+\)', arms)}
    assert set(table) == {"R1f", "R2f", "B1", "B2", "B1c", "B2c"}
    for arm, (dr, div, end, steps) in table.items():
        assert round(end / (0.03 * dr / div)) == steps
    assert "RING_STEPS = {\"R1f\": 2800, \"R2f\": 5600}" in drv
    assert "G4P_STEPS = {\"B1\": 1097, \"B2\": 2194, \"B1c\": 1097, \"B2c\": 2194}" in drv
    assert 0.03 * table["R1f"][0] == pytest.approx(7.5e-4) and 0.03 * table["R2f"][0] / 2 == pytest.approx(3.75e-4)


# ---------------------------------------------------------------- the driver's G4' lane (no subprocess)

class _Done:
    def __init__(self, code=0):
        self.code = code

    def wait(self):
        return self.code


def _lane(tmp_path, minutes_now, g4p_wall, fail=None):
    import importlib.util
    import types
    spec = importlib.util.spec_from_file_location("ring_driver", ROOT / "research/w1_ring/driver.py")
    drv = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(drv)
    job = drv.Job(types.SimpleNamespace(out=tmp_path, job_start=0.0))
    started = []
    clock = {"min": minutes_now}
    job.elapsed = lambda: clock["min"]

    def step(arm, phase, out):
        started.append(arm)
        if arm in drv.G4P_STEPS:
            clock["min"] += drv.G4P_STEPS[arm] * g4p_wall / 60
        return _Done(1 if arm == fail else 0)
    job.step = step
    codes = {}
    job.lane_r1f_then_g4p(codes, g4p_wall)
    return started, codes, drv


def test_g4p_arms_run_after_r1f_only_if_all_fit(tmp_path):
    started, codes, drv = _lane(tmp_path, 120.0, 1.12)          # 6582 x 1.12 s = 123 min; 243 <= 300
    assert started == ["R1f", "B2", "B2c", "B1", "B1c"] and not any(codes.values())
    started, _, _ = _lane(tmp_path, 180.0, 1.12)                 # 303 > 300: none starts
    assert started == ["R1f"]
    started, _, _ = _lane(tmp_path, 120.0, 1.12, fail="B2c")     # a failure stops the lane
    assert started == ["R1f", "B2", "B2c"]
    assert drv.G4P_ORDER == ("B2", "B2c", "B1", "B1c")
