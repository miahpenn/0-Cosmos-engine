"""Gates for the W1 lapse confirming run, copied unchanged from the design and its amendments.

Sources (later governs): DESIGN 1Zp1Yxa45Hz14Hd4I_hdQIzqXratvYuFtbHAvLfxcvOE, AMENDMENT-1
1Q3jWTNNdrGD8poke_aItoX5F3uKP8ymk3zswScHWRVs, AMENDMENT-2 1_q10EDERyf2UWcP0cknsifCSETMILd1hqHRQtqKbGRc,
AMENDMENT-3 1AOJV3SdgHDDdFlaSdbnlq9Vnhg6aP_mt75h2poA7Hac, AMENDMENT-4 1lyi3cdf0HC_1JAGuSqlk9D44pDJSmhNZSinCtf-Z7Qc,
PRERUN template r7 1cFT5vJdifJsT9TtgH2_KOxoypgESrSGz0deQXS_vpCk.

G4 early saves: option (b), the 5e-12 floor. Jeremiah's words: "G4: option (b), the 5e-12 floor."
(2026-12-06 17:22:39 UTC, project chat, relayed by the coordinator with his message copied by the server.)

Pure functions; synthetic.py runs each on cases that must pass and cases that must fail. Nothing here was set
from a number of this run. A6's 3(ii) and 3(iii) are reused unchanged from research/w1_fring_a6/gates.py.
"""
import math

import numpy as np

from research.w1_fring_a6 import gates as a6

SAVES = (0.015, 0.8235, 1.6455, 3.291)

# G0 legacy (AMENDMENT-2 s3, AMENDMENT-3 D2): hold point, not a gate.
G0_LEGACY_TARGET = 8.5030e-11
G0_LEGACY_HOLD = 1e-11            # absolute
# G0' (AMENDMENT-1 6.2, AMENDMENT-2 s3).
G0_PRIME_BOUND = 3e-11
# G2 (design s4).
G2_BOUND = 1e-9
G2_ROUNDOFF = 1e-12
G2_HALVING = 2.0
G2_CELLS = range(0, 8)
G2_FAR_CELL = 600
# G3 (AMENDMENT-1 6.4).
G3_BOUND = 3.3e-8
G3_SPAN = (0.015, 3.291)
# G4 (AMENDMENT-1 6.3, AMENDMENT-2 s3, AMENDMENT-4 s1 option (b)).
G4_Y = {0.015: 2.95e-13, 0.8235: 5.38e-13, 1.6455: 2.48e-11, 3.291: 2.03e-10}
G4_F = 5e-12
G4_REL = 0.1


def p2_prime(run1, run2):
    """P2': A1o's 10 steps twice. per_step H and M at cells 0-5 bit for bit at every step; full state at the
    t 0.015 save bit for bit. run1/run2: {"per_step": [...], "state": {name: array}}."""
    steps = [i for i, (x, y) in enumerate(zip(run1["per_step"], run2["per_step"]))
             if x["H"] != y["H"] or x["M"] != y["M"]]
    if len(run1["per_step"]) != len(run2["per_step"]):
        steps.append("length")
    keys = set(run1["state"]) | set(run2["state"])
    fields = sorted(k for k in keys if k not in run1["state"] or k not in run2["state"]
                    or not np.array_equal(run1["state"][k], run2["state"][k]))
    return {"pass": not steps and not fields, "differing_steps": steps, "differing_state_arrays": fields,
            "steps_compared": len(run1["per_step"]), "state_arrays_compared": len(keys)}


def g0_legacy(h9_a1o):
    """Diagnostic with a hold point: above 1e-11 absolute, report to Jeremiah; full arms wait for his word."""
    diff = abs(h9_a1o - G0_LEGACY_TARGET)
    return {"value": h9_a1o, "target": G0_LEGACY_TARGET, "abs_diff": diff, "relative": diff/G0_LEGACY_TARGET,
            "hold": bool(diff > G0_LEGACY_HOLD), "hold_point": G0_LEGACY_HOLD, "scored": False}


def g0_prime(h9_new, h9_old):
    """|H9(A1') - H9(A1o)| at cell 0, t 0.015 <= 3e-11. A blow-up guard (R1), not evidence the fix acts."""
    diff = abs(h9_new - h9_old)
    return {"new": h9_new, "old": h9_old, "abs_diff": diff, "bound": G0_PRIME_BOUND,
            "verdict": "PASS" if diff <= G0_PRIME_BOUND else "FAIL"}


def drift(K_rows, K_ref):
    """D(t) = max over cells 0-7 of |(K_i - K_600)(t) - (K_i - K_600)(0.015)|.
    K_rows: K at cells 0-7 and cell 600 per row, shape (rows, 9) with cell 600 last; K_ref: the same at t 0.015."""
    K_rows, K_ref = np.asarray(K_rows, float), np.asarray(K_ref, float)
    rel = K_rows[:, :8] - K_rows[:, 8:9]
    ref = K_ref[:8] - K_ref[8]
    return np.max(np.abs(rel - ref), axis=1)


def g2(D1, D2):
    """D1, D2: D at every dense row of A1' and A2' (last entry = t 3.291)."""
    D1, D2 = np.asarray(D1, float), np.asarray(D2, float)
    m1, m2 = float(D1.max()), float(D2.max())
    end1, end2 = float(D1[-1]), float(D2[-1])
    factor = end1/end2 if end2 > 0 else math.inf
    order = math.log2(factor) if factor > 0 and math.isfinite(factor) else None
    out = {"max_D_A1": m1, "max_D_A2": m2, "D_end_A1": end1, "D_end_A2": end2, "factor_end": factor,
           "observed_order": order, "bound": G2_BOUND}
    if m1 > G2_BOUND or m2 > G2_BOUND:
        out["verdict"] = "FAIL"
    elif end2 <= end1/G2_HALVING or (end1 <= G2_ROUNDOFF and end2 <= G2_ROUNDOFF):
        out["verdict"] = "PASS"
    elif end1 > G2_ROUNDOFF:
        out["verdict"] = "INCONCLUSIVE"
    else:
        # D(A1') <= 1e-12, no halving, D(A2') > 1e-12: the design names no verdict. Never PASS.
        out["verdict"] = "UNNAMED (D(A1') at round-off, D(A2') above it)"
    return out


def richardson(t_coarse, H_coarse, t_fine, H_fine):
    """E(t) = (4 H_fine - H_coarse)/3 at cell 0 at every time the two ring arms share (fine index 2k = coarse k),
    over t in [0.015, 3.291]."""
    t_coarse, H_coarse = np.asarray(t_coarse, float), np.asarray(H_coarse, float)
    t_fine, H_fine = np.asarray(t_fine, float), np.asarray(H_fine, float)
    k = np.arange(len(t_coarse))
    k = k[2*k < len(t_fine)]
    tc, tf = t_coarse[k], t_fine[2*k]
    if np.max(np.abs(tc - tf)) > 1e-12:
        raise ValueError("ring arms' common times do not line up")
    keep = (tc >= G3_SPAN[0] - 1e-12) & (tc <= G3_SPAN[1] + 1e-12)
    E = (4*H_fine[2*k] - H_coarse[k])/3
    return tc[keep], E[keep]


def g3(t, E, order_readings, stops):
    """order_readings: A6 3(ii) readings ("pass"/"fail"/"unresolved") at the four saves; stops: A6 3(iii) for A1', A2'."""
    E = np.asarray(E, float)
    i = int(np.argmax(np.abs(E)))
    e_ok = float(abs(E[i])) <= G3_BOUND
    resolved_fail = any(r == "fail" for r in order_readings.values())
    any_stop = any(s["stop"] for s in stops.values())
    all_pass = all(r == "pass" for r in order_readings.values())
    out = {"max_abs_E": float(abs(E[i])), "at_t": float(t[i]), "common_times": int(E.size), "bound": G3_BOUND,
           "3ii": order_readings, "3iii_stop": {k: s["stop"] for k, s in stops.items()}}
    if not e_ok or resolved_fail:
        out["verdict"] = "FAIL"
    elif all_pass and not any_stop:
        out["verdict"] = "PASS"
    elif any_stop:
        # E passes, no resolved 3(ii) FAIL, but a 3(iii) STOP: the design names no verdict for this case.
        # It is reported as such (never PASS) for Lumen², Duet and Jeremiah to read.
        out["verdict"] = "UNNAMED (3(iii) STOP with E passing)"
    else:
        out["verdict"] = "INCONCLUSIVE"
    return out


def g4(t, H_new, H_old, Y_f=None):
    """G4 with his option (b) floor. Delta = |H_new - H_old| at cell 0, production H, one control arm, one save.
    PASS: Delta <= max(0.1|H_old|, 2Y, F). INCONCLUSIVE: above that and <= max(10Y, 2F).
    FAIL: Delta > max(10Y, 2F) and > 0.1|H_old|. R2: the deciding term is named with both numbers."""
    Y = G4_Y[t]
    delta = abs(H_new - H_old)
    terms = {"0.1|H_old|": G4_REL*abs(H_old), "2Y": 2*Y, "F": G4_F}
    pass_bound = max(terms.values())
    upper = {"10Y": 10*Y, "2F": 2*G4_F}
    fail_bound = max(upper.values())
    if delta <= pass_bound:
        verdict, deciding = "PASS", max(terms, key=terms.get)
    elif delta <= fail_bound:
        verdict, deciding = "INCONCLUSIVE", max(upper, key=upper.get)
    elif delta > terms["0.1|H_old|"]:
        verdict, deciding = "FAIL", max(upper, key=upper.get)
    else:  # unreachable: pass_bound >= 0.1|H_old|; kept so every case is named
        verdict, deciding = "PASS", "0.1|H_old|"
    out = {"t": t, "Delta": delta, "H_new": H_new, "H_old": H_old, "Y": Y, **terms, **upper,
           "pass_bound": pass_bound, "fail_bound": fail_bound, "deciding_term": deciding, "verdict": verdict}
    if Y_f is not None:
        out["Y_f"] = Y_f
        out["Y_f_vs_Y_factor_over_2"] = bool(Y_f > 2*Y or Y_f < Y/2)
    return out


reading = a6.order_reading     # A6 3(ii), unchanged
growth = a6.growth             # A6 3(iii) fit, unchanged
instability = a6.instability   # A6 3(iii), unchanged
