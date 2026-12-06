"""Every W1 lapse confirming-run gate can discriminate: cases that must pass and cases that must fail.

Pure functions only (research/w1_lapse_confirm/gates.py); no engine state, no time step. The must-fail numbers for
G2 and G3 are the stored #591 readings quoted in the design s6 and AMENDMENT-1 6.4.
"""
import numpy as np
import pytest

from research.w1_lapse_confirm import gates


def test_g4_option_b_bands_at_every_save():
    # PRERUN r7 R2 note: stored |H_old| at t 0.015 is 7.34e-14 (B1); F = 5e-12 decides the PASS bound there.
    v = gates.g4(0.015, 7.34e-14 + 4.9e-12, 7.34e-14)
    assert v["verdict"] == "PASS" and v["deciding_term"] == "F"
    v = gates.g4(0.015, 7.34e-14 + 6e-12, 7.34e-14)
    assert v["verdict"] == "INCONCLUSIVE" and v["fail_bound"] == pytest.approx(1e-11)
    assert gates.g4(0.015, 7.34e-14 + 1.1e-11, 7.34e-14)["verdict"] == "FAIL"
    # t 0.8235: 0.1|H_old| ~2.4e-12 < F, so F decides; 2F = 1e-11 > 10Y = 5.38e-12.
    assert gates.g4(0.8235, -2.46e-11 + 4.9e-12, -2.46e-11)["verdict"] == "PASS"
    assert gates.g4(0.8235, -2.46e-11 + 9e-12, -2.46e-11)["verdict"] == "INCONCLUSIVE"
    assert gates.g4(0.8235, -2.46e-11 + 1.2e-11, -2.46e-11)["verdict"] == "FAIL"
    # Later saves: F does not bind; bands as AMENDMENT-1 6.3 (2Y, 10Y).
    v = gates.g4(1.6455, -1.78e-11 + 4.9e-11, -1.78e-11)
    assert v["verdict"] == "PASS" and v["deciding_term"] == "2Y"
    assert gates.g4(1.6455, -1.78e-11 + 1e-10, -1.78e-11)["verdict"] == "INCONCLUSIVE"
    assert gates.g4(1.6455, -1.78e-11 + 2.5e-10, -1.78e-11)["verdict"] == "FAIL"
    assert gates.g4(3.291, -1.05e-10 + 4e-10, -1.05e-10)["verdict"] == "PASS"
    assert gates.g4(3.291, -1.05e-10 + 2.1e-9, -1.05e-10)["verdict"] == "FAIL"
    # 0.1|H_old| decides when H_old is large.
    v = gates.g4(3.291, 1e-6 + 9e-8, 1e-6)
    assert v["verdict"] == "PASS" and v["deciding_term"] == "0.1|H_old|"
    # R2: Y_f more than a factor 2 from Y is flagged, verdict unchanged.
    v = gates.g4(0.015, 7.34e-14, 7.34e-14, Y_f=1e-12)
    assert v["Y_f_vs_Y_factor_over_2"] and v["verdict"] == "PASS"


def test_g2_pass_fail_inconclusive():
    assert gates.g2([1e-10, 4e-10], [1e-10, 1e-10])["verdict"] == "PASS"
    assert gates.g2([1e-13, 5e-13], [1e-13, 4e-13])["verdict"] == "PASS"          # both at round-off
    assert gates.g2([1e-10, 4e-10], [1e-10, 3e-10])["verdict"] == "INCONCLUSIVE"
    # Must-fail on stored #591 A1/A2: D 1.605e-8 .. 6.631e-8, A2 identical (design s6).
    stored = [1.605e-8, 3.284e-8, 6.631e-8]
    assert gates.g2(stored, stored)["verdict"] == "FAIL"
    assert gates.g2([1e-10, 4e-10], [1e-10, 2e-9])["verdict"] == "FAIL"           # any ring row above 1e-9


def test_drift_definition():
    K_ref = np.r_[np.arange(8.0)*1e-3, 5.0]
    rows = np.array([K_ref, K_ref + 1.0, np.r_[K_ref[:8] + 2e-9, K_ref[8]]])
    D = gates.drift(rows, K_ref)
    assert D[0] == 0 and D[1] == pytest.approx(0, abs=1e-15) and D[2] == pytest.approx(2e-9)


def test_g3_must_fail_and_pass():
    t = np.linspace(0.015, 3.291, 50)
    passes = {"0.015": "pass", "0.8235": "pass", "1.6455": "pass", "3.291": "pass"}
    no_stop = {"A1n": {"stop": False}, "A2n": {"stop": False}}
    assert gates.g3(t, np.full(50, 1e-9), passes, no_stop)["verdict"] == "PASS"
    E_old = np.r_[np.zeros(49), 3.305e-7]                                         # stored #591 max |E|
    assert gates.g3(t, E_old, passes, no_stop)["verdict"] == "FAIL"
    assert gates.g3(t, np.full(50, 1e-9), {**passes, "1.6455": "fail"}, no_stop)["verdict"] == "FAIL"
    assert gates.g3(t, np.full(50, 1e-9), {**passes, "0.015": "unresolved"}, no_stop)["verdict"] == "INCONCLUSIVE"
    stop = {"A1n": {"stop": True}, "A2n": {"stop": False}}
    assert gates.g3(t, np.full(50, 1e-9), passes, stop)["verdict"].startswith("UNNAMED")


def test_richardson_common_times():
    tc = np.arange(0, 2195)*1.5e-3
    tf = np.arange(0, 4389)*7.5e-4
    t, E = gates.richardson(tc, np.ones_like(tc), tf, np.ones_like(tf))
    assert t[0] == pytest.approx(0.015) and t.size == 2185 and np.allclose(E, 1.0)


def test_g0_hold_and_g0_prime():
    assert not gates.g0_legacy(8.5030e-11 + 9e-12)["hold"]
    assert gates.g0_legacy(8.5030e-11 - 1.1e-11)["hold"]
    assert gates.g0_prime(8.5e-11 + 2.9e-11, 8.5e-11)["verdict"] == "PASS"
    assert gates.g0_prime(8.5e-11 + 3.1e-11, 8.5e-11)["verdict"] == "FAIL"


def test_p2_prime_bitwise():
    steps = [{"H": [1.0, 2.0], "M": [0.0, 1.0]}]*3
    state = {"a": np.ones(4)}
    assert gates.p2_prime({"per_step": steps, "state": state}, {"per_step": steps, "state": state})["pass"]
    other = [dict(s) for s in steps]
    other[2] = {"H": [1.0, np.nextafter(2.0, 3.0)], "M": [0.0, 1.0]}
    assert not gates.p2_prime({"per_step": steps, "state": state}, {"per_step": other, "state": state})["pass"]
    bent = {"a": np.r_[np.ones(3), np.nextafter(1.0, 2.0)]}
    assert not gates.p2_prime({"per_step": steps, "state": state}, {"per_step": steps, "state": bent})["pass"]
