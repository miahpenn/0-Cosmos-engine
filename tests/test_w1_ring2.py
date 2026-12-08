"""DESIGN r2 FINAL (FROZEN), ring test of the connection term: every new reading and hold point can discriminate.

No time step here: the scorer check (hold 6) on the stored A1n/A2n, the lines on synthetic records, the save times,
the lanes, the term wrap on a toy module, and the feeding rule for the term's named call sites.
"""
import math

import numpy as np
import pytest

from research.w1_ring2 import arms, driver, score, term


# ---------------------------------------------------------------- hold 6 and the lines

def test_scorer_self_check_passes_on_stored_a1n_a2n():
    out = score.self_check()
    assert out["pass"], out["checks"]
    assert abs(out["as_K"]["pair"]["max_abs_E_cell0"] - 8.784e-8) < 1e-10


def rec(steps, dt, h, c=None):
    """Synthetic record: H at cells 0-5 is h(t) (an array of 6) at every step 1..steps."""
    per = [{"step": k, "t": k*dt, "H": list(h(k*dt)), "M": [0.0]*6} for k in range(1, steps + 1)]
    saves = {s: {"C_full": list(c if c is not None else np.zeros(6))} for s in score.C_TIMES}
    return {"per_step": per, "saves": saves}


def toy_pair(amp_coarse, amp_fine, ratio=0.3, steps=700, dt=3e-3):
    shape = lambda t: np.array([1.0, ratio, ratio/2, 0.1, 0.05, 0.02])*math.sin(t)
    return (rec(steps, dt, lambda t: amp_coarse*shape(t)), rec(2*steps, dt/2, lambda t: amp_fine*shape(t)))


def test_pair_E_is_richardson_and_lines_read_both_ways():
    # E = (4 fine - coarse)/3; coarse a, fine b -> E amplitude (4b - a)/3
    c, f = toy_pair(1.0, 0.9)
    r = score.pair_reading(c, f, 0.1)
    assert r["max_abs_E_cell0"] == pytest.approx((4*0.9 - 1.0)/3, rel=1e-6)
    assert not r["time_share_undecided"]
    assert r["E1_over_E0_median_t_1.5_2.1"] == pytest.approx(0.3)
    assert score.control_line({**r, "max_abs_E_cell0": 8.784e-8})["reading"] == "met"
    assert score.control_line({**r, "max_abs_E_cell0": 9.5e-8})["reading"] == "VOID"
    for v, want in ((1e-8, "hit"), (2e-8, "passes G3, prediction miss, not adopted"), (4e-8, "killed")):
        assert score.g3_line({**r, "max_abs_E_cell0": v, "time_share_undecided": False})["reading"] == want
    k = {"E1_over_E0_median_t_1.5_2.1": 0.3}
    for v, want in ((1.0, "cusp gone"), (0.3, "hides it"), (0.5, "undecided"), (2.0, "cell 0 suppressed, not adopted")):
        assert score.e1e0_line(k, {"E1_over_E0_median_t_1.5_2.1": v})["T_reading"] == want
    assert score.e1e0_line({"E1_over_E0_median_t_1.5_2.1": 0.8}, {"E1_over_E0_median_t_1.5_2.1": 1.0})["reading"] == "not met"


def test_time_share_flags_a_pair_that_is_not_second_order():
    # H = H* + c dt^2: E = H*, E3 = H* + 4c'/7. A large error against a small limit puts E3 far from E.
    c, f = toy_pair(1.0, 0.3)
    r = score.pair_reading(c, f, 0.1)
    assert r["time_share"] == pytest.approx(((8*0.3 - 1)/7 - (4*0.3 - 1)/3)/((4*0.3 - 1)/3), rel=1e-6)
    assert r["time_share_undecided"]
    assert score.control_line({**r, "max_abs_E_cell0": 8.784e-8})["reading"] == "undecided (time share)"
    assert score.g3_line({**r, "max_abs_E_cell0": 1e-9})["reading"] == "undecided (time share)"


def test_ebar_and_c_lines():
    k, kx = {"max_abs_Ebar": 1.0}, {"max_abs_Ebar": 10.0}
    assert score.ebar_line(k, kx, {"max_abs_Ebar": 1.0}, {"max_abs_Ebar": 9.5})["reading"] == "met"
    assert score.ebar_line(k, kx, {"max_abs_Ebar": 1.0}, {"max_abs_Ebar": 5.0})["reading"] == "not met"
    assert score.ebar_line(k, {"max_abs_Ebar": 8.0}, k, kx)["reading"] == "VOID"
    assert score.ebar_cells(0.1) == 3 and score.ebar_cells(0.05) == 6
    small, big = np.full(6, 1e-9), np.full(6, 2e-9)
    recs = {n: rec(2, 1e-3, lambda t: np.zeros(6), c=(small if n.startswith("T") else big)) for n in ("K1", "K2", "T1", "T2")}
    assert score.c_line(recs)["reading"] == "met"
    recs["T2"] = rec(2, 1e-3, lambda t: np.zeros(6), c=np.full(6, 3e-9))
    assert score.c_line(recs)["reading"] == "not met"


def test_verdict_needs_every_line():
    met = {"control": {"reading": "met"}, "G3": {"reading": "hit"}, "E1_E0": {"reading": "met"},
           "Ebar_factor": {"reading": "met"}, "C": {"reading": "met"}, "time_share_undecided_pairs": []}
    assert score.verdict(met)["run_reading"] == "mechanism adopted (proposed)"
    for name, miss in (("G3", "killed"), ("C", "not met"), ("E1_E0", "not met")):
        out = {**met, name: {"reading": miss}}
        assert score.verdict(out)["run_reading"] == "mechanism not adopted"
    assert score.verdict({**met, "control": {"reading": "VOID"}})["run_reading"] == "VOID"
    assert score.verdict({**met, "time_share_undecided_pairs": ["T"]})["run_reading"] == "mechanism not adopted"


# ---------------------------------------------------------------- saves, arms and lanes

def test_saves_fall_on_steps_as_s5_says():
    for arm in arms.ARMS:
        dt = arms.arm_dt(arm)
        on = [s for s in arms.SAVES if arms.on_step(s, dt)]
        if arm == "K1x" or arm == "T1x":
            assert on == [0.015, 2.1], arm      # dt 3e-3: 0.8235 and 1.6455 are not on a step
        else:
            assert on == list(arms.SAVES), arm
        dr, div, _, steps = arms.ARMS[arm][:4]
        assert steps*dt == pytest.approx(arms.END)
    assert arms.far_cell(0.05) == 600 and arms.far_cell(0.1) == 300
    assert arms.EDGE_TOL == {0.05: 1.949e-7, 0.1: 1.943e-7}


def test_lanes_cover_every_arm_once_and_steps_agree():
    flat = [a for lane in driver.LANES for a in lane]
    assert sorted(flat) == sorted(arms.ARMS)
    assert driver.STEPS == {a: v[3] for a, v in arms.ARMS.items()}
    assert {a for a, v in arms.ARMS.items() if v[2]} == {"T1", "T2", "T1x", "T2x"}
    assert driver.HOLD_MIN == 300.0


# ---------------------------------------------------------------- the term wrap

class ToyState:
    def __init__(self, n=5):
        self.alpha = np.linspace(1.0, 1.1, n)
        self.X = np.linspace(0.9, 1.0, n)


class ToyGrid:
    centers = np.arange(1, 6)*0.1


class ToyVac:
    def __init__(self):
        self.constraint_calls = 0

    def primary_l2_rhs(self, grid, state):
        return {"Aa": np.ones(5), "K": np.full(5, 2.0)}

    def constraints(self, grid, state):
        self.constraint_calls += 1
        return {"connection": np.full(5, 1e-3)}


def test_term_wrap_on_off_and_uninstall():
    vac, g, s = ToyVac(), ToyGrid(), ToyState()
    original = vac.primary_l2_rhs
    t = term.install(vac, False)
    off = vac.primary_l2_rhs(g, s)
    assert np.array_equal(off["Aa"], np.ones(5)) and t.calls == 0 and vac.constraint_calls == 0
    with pytest.raises(RuntimeError):
        term.install(vac, True)                        # never twice
    t.on = True
    on = vac.primary_l2_rhs(g, s)
    want = 1.0 - s.alpha*(2.0*s.X**2*1e-3/g.centers)/3.0
    assert np.allclose(on["Aa"], want, rtol=0, atol=1e-15)
    assert np.array_equal(on["K"], off["K"])          # K unchanged
    assert t.calls == 1
    term.uninstall(vac, t)
    assert vac.primary_l2_rhs == original
    with pytest.raises(RuntimeError):
        term.uninstall(vac, t)


def test_term_tells_the_registry_while_it_computes_C():
    seen = []

    class Reg:
        term_active = False

    reg = Reg()

    class Vac(ToyVac):
        def constraints(self, grid, state):
            seen.append(reg.term_active)
            return super().constraints(grid, state)

    vac = Vac()
    t = term.install(vac, True, reg)
    vac.primary_l2_rhs(ToyGrid(), ToyState())
    assert seen == [True] and reg.term_active is False
    term.uninstall(vac, t)


# ---------------------------------------------------------------- feeding rule for the named sites

def fed(sites, term_on, calls):
    return {"term_on": term_on, "term_calls": calls,
            "feeding": {"hold_count": 0, "holds": {}, "unmatched_alpha_like_elsewhere_not_a_or_b": {},
                        "term_sites": sites}}


def test_feeding_rule_for_term_sites():
    named = sorted(arms.TERM_SITES)
    assert len(named) == 16 and all("term.py:connection:36" in s for s in named)
    assert score.feeding_problems("T1", fed({named[0]: 3}, True, 1), arms.TERM_SITES) == []
    assert score.feeding_problems("T1", fed({"cell_derivative_fourth | x.py:y:1": 1}, True, 1), arms.TERM_SITES)
    assert score.feeding_problems("T1", fed({}, True, 1), arms.TERM_SITES)             # on but nothing logged
    assert score.feeding_problems("T1", fed({named[0]: 1}, True, 0), arms.TERM_SITES)  # on but never called
    assert score.feeding_problems("K1", fed({}, False, 0), arms.TERM_SITES) == []
    assert score.feeding_problems("K1", fed({named[0]: 1}, False, 0), arms.TERM_SITES)
    bad = fed({}, False, 0)
    bad["feeding"]["hold_count"] = 1
    assert score.feeding_problems("K1", bad, arms.TERM_SITES)
