"""Scorer for the W1 ring convergence test (DESIGN r1 s3, s4, s5 with AMENDMENT 1) and G4' (DRAFT r3 s2, s4, s5
with its Amendment 1). Wright, 2026-12-07. Reads records only; uses NumPy and the stdlib.

Ring (R1f coarse, R2f fine), DESIGN r1 s3 with AMENDMENT 1 s2:
  E(t)  = (4 H_fine - H_coarse)/3 at cell 0, at common times (fine step 2k = coarse step k), t 0.03 to 2.1
  R     = 8.784e-8 / max |E|
  E3    = (8 H_fine - H_coarse)/7; time share = |E3 - E| / |E| at the peak of |E|
  Verdict: time share > 25%: UNDECIDED. Else PASS if 8 <= R <= 32 and max |E| <= 3.3e-8 (PASS (THIN) if R is
  8-10 or 26-32); FAIL if R < 4; UNDECIDED otherwise (no adoption).
  Second reading (s4, interpretation only): peak |M| over r in [0.5, 2] at t 0.8235, extrapolated the same way
  ((4 M_fine - M_coarse)/3), against the baseline 8.3e-11; predicted about 5e-12, band 8 to 32 times down.
  Scorer check (s5 hold 4): the dr 0.05 arms (A1n, A2n of W1 run 47697577145) must read R = 1 and FAIL, and the
  same divided by 16 must read PASS.
G4' (no ring, r3 s2, s4, s5):
  Line 1: Q = rms of H over cells 0-5 and every accepted step with t in [0.8235, 1.6455], for B1 and B2.
          PASS Q <= C = 2.4e-12, INCONCLUSIVE C < Q <= 2C, FAIL Q > 2C.
  Line 2: D = rms of H_B1 - H_B2 over cells 0-5 at B1's steps in the window, matched to B2's step at the same t
          (within 1e-12). PASS D <= C_D = 3.39e-12, INCONCLUSIVE C_D < D <= 2 C_D, FAIL D > 2 C_D = 6.79e-12.
  Control: Q_ctrl(B1c) <= 2.4e-12 and Q_ctrl(B2c) <= 2.4e-12, else INCONCLUSIVE (no fallback).
  Verdict: INCONCLUSIVE if the control fails; else FAIL if any line FAILs, PASS if every line PASSes, else
  INCONCLUSIVE. Amendment 1: Line 2 is read and reported for growth between the step sizes before any FAIL.
AMENDMENT 2 (Drive 1NG5Q2LIpVL0MLmzKr3gdVwUTbCM0dXsd), no number or verdict line changed:
  s1  an R < 4 FAIL names no cause; the record says only what it rules out and where to look first.
  s2  R is also reported against the December 6 bands (1.6-2.6 edge leak, 3.2-5.0 second order, 12-20 fourth
      order). Report only: they feed no verdict (no no-ring arm at dr 0.025; feeding is new since then).
Window edges are taken with a 1e-9 tolerance on the clock (far below every dt), so the nominal end steps count.
"""
import json
import math
from pathlib import Path

import numpy as np

HARNESS_ROOT = Path(__file__).resolve().parents[2]
INPUTS = HARNESS_ROOT / "results/research/w1_ring_inputs"
EXIT_OK, EXIT_HOLD = 0, 5

# Ring (DESIGN r1 s3, AMENDMENT 1 s2)
BASELINE_E = 8.784e-8
ABS_LINE = 3.3e-8
WINDOW = (0.03, 2.1)
PASS_R = (8.0, 32.0)
THIN = ((8.0, 10.0), (26.0, 32.0))
FAIL_R = 4.0
TIME_SHARE = 0.25
M_T = "0.8235"
M_R = (0.5, 2.0)
M_BASELINE = 8.3e-11
M_PREDICTED = 5e-12
M_BAND = (8.0, 32.0)
CLOCK_TOL = 1e-9
MATCH_TOL = 1e-12
# G4' (r3 s3, s5)
C = 2.4e-12
C_D = 3.39e-12
G4P_WINDOW = (0.8235, 1.6455)
# AMENDMENT 2 s2: report only
DEC6_BANDS = {"edge_leak": (1.6, 2.6), "second_order": (3.2, 5.0), "fourth_order": (12.0, 20.0)}
G4P_CELLS = 6


def load(path):
    return json.loads(Path(path).read_text())


# ---------------------------------------------------------------- ring

def centre_series(rec, cell=0, key="H"):
    """{step: (t, value)} at the recorded steps (a record without step numbers has one entry per step)."""
    return {r.get("step", i): (float(r["t"]), float(r[key][cell])) for i, r in enumerate(rec["per_step"])}


def ring_E(coarse, fine, window=WINDOW):
    """t, E, E3 at the common times in the window: coarse step k against fine step 2k."""
    ts, E, E3 = [], [], []
    for k, (tc, hc) in sorted(coarse.items()):
        if 2*k not in fine:
            continue
        tf, hf = fine[2*k]
        if abs(tc - tf) > MATCH_TOL:
            raise ValueError(f"common times do not line up at coarse step {k}: {tc} {tf}")
        if not (window[0] - CLOCK_TOL <= tc <= window[1] + CLOCK_TOL):
            continue
        ts.append(tc)
        E.append((4*hf - hc)/3)
        E3.append((8*hf - hc)/7)
    return np.array(ts), np.array(E), np.array(E3)


def ring_verdict(max_E, R, share):
    if not share <= TIME_SHARE:
        return "UNDECIDED"
    if PASS_R[0] <= R <= PASS_R[1] and max_E <= ABS_LINE:
        thin = any(lo <= R <= hi for lo, hi in THIN)
        return "PASS (THIN)" if thin else "PASS"
    if R < FAIL_R:
        return "FAIL"
    return "UNDECIDED"


def fail_reading(verdict, R):
    """AMENDMENT 2 s1: text only, read after the verdict and never by it."""
    if verdict != "FAIL":
        return None
    first = ("R is in 1.6-2.6: look at the outer edge first" if DEC6_BANDS["edge_leak"][0] <= R <= DEC6_BANDS["edge_leak"][1]
             else "look at the centre and the Aa equation")
    return f"not ordinary fourth-order grid error; {first}"


def dec6_report(R):
    """AMENDMENT 2 s2: R against the December 6 bands, report only."""
    return {"R": R, "bands": {k: list(v) for k, v in DEC6_BANDS.items()},
            "in_band": [k for k, (lo, hi) in DEC6_BANDS.items() if lo <= R <= hi],
            "report_only": True, "feeds_verdict": False}


def ring_reading(coarse_rec, fine_rec, scale=1.0, report_only_lines=True):
    coarse = {k: (t, h*scale) for k, (t, h) in centre_series(coarse_rec).items()}
    fine = {k: (t, h*scale) for k, (t, h) in centre_series(fine_rec).items()}
    t, E, E3 = ring_E(coarse, fine)
    if E.size == 0:
        raise ValueError("no common times in the window")
    i = int(np.argmax(np.abs(E)))
    max_E = float(abs(E[i]))
    R = BASELINE_E/max_E if max_E > 0 else math.inf
    share = float(abs(E3[i] - E[i])/abs(E[i])) if E[i] != 0 else math.inf
    out = {"max_abs_E": max_E, "at_t": float(t[i]), "E_at_peak": float(E[i]), "E3_at_peak": float(E3[i]),
           "R": R, "time_share": share, "common_times": int(E.size), "window": [float(t[0]), float(t[-1])],
           "baseline": BASELINE_E, "abs_line": ABS_LINE, "verdict": ring_verdict(max_E, R, share),
           "thin_edges": [list(x) for x in THIN]}
    if report_only_lines:   # added after the verdict; nothing below reads them
        out["fail_reading"] = fail_reading(out["verdict"], R)
        out["dec6_bands_report_only"] = dec6_report(R)
    return out


def last_cell_report(rec):
    """AMENDMENT 2 s3, records only: kdot and K_t in the last cell at each save that holds them."""
    return {t: {k: v for k, v in s["amendment_2"].items() if k != "alpha_full"}
            for t, s in sorted(rec.get("saves", {}).items()) if "amendment_2" in s}


def m_reading(coarse_rec, fine_rec):
    """DESIGN r1 s4, interpretation only."""
    c, f = coarse_rec["saves"][M_T], fine_rec["saves"][M_T]
    r = np.asarray(c["r"], float)
    if f["r"] != c["r"] or abs(c["t"] - f["t"]) > MATCH_TOL:
        raise ValueError("the two arms' t 0.8235 saves do not share cells or time")
    Mc, Mf = np.asarray(c["M_full"], float), np.asarray(f["M_full"], float)
    M = (4*Mf - Mc)/3
    body = (r >= M_R[0]) & (r <= M_R[1])
    j = np.flatnonzero(body)[int(np.argmax(np.abs(M[body])))]
    peak = float(abs(M[j]))
    factor = M_BASELINE/peak if peak > 0 else math.inf
    return {"t": c["t"], "peak_abs_M_r_0.5_to_2": peak, "at_r": float(r[j]), "at_cell": int(j),
            "baseline": M_BASELINE, "factor_down": factor, "predicted": M_PREDICTED,
            "in_band_8_to_32_down": bool(M_BAND[0] <= factor <= M_BAND[1]),
            "centre_cells_0_5_extrapolated": M[:6].tolist(),
            "peak_abs_M_r_0.5_to_2_coarse": float(np.max(np.abs(Mc[body]))),
            "peak_abs_M_r_0.5_to_2_fine": float(np.max(np.abs(Mf[body]))),
            "scored": False}


def self_check():
    """DESIGN r1 s5 hold 4 on the dr 0.05 ring arms of W1 run 47697577145 (A1n coarse, A2n fine)."""
    a1, a2 = load(INPUTS / "A1n-full.json"), load(INPUTS / "A2n-full.json")
    as_is = ring_reading(a1, a2)
    sixteenth = ring_reading(a1, a2, scale=1/16)
    ok = (abs(as_is["R"] - 1.0) <= 1e-3 and as_is["verdict"] == "FAIL" and sixteenth["verdict"] == "PASS")
    return {"dr_0.05_arms": as_is, "dr_0.05_arms_divided_by_16": sixteenth, "pass": bool(ok),
            "rule": "R = 1 (to 1e-3) and FAIL as given; PASS divided by 16"}


# ---------------------------------------------------------------- G4'

def _window_rows(rec, window=G4P_WINDOW):
    return [r for r in rec["per_step"] if window[0] - CLOCK_TOL <= r["t"] <= window[1] + CLOCK_TOL]


def g4p_Q(rec):
    rows = _window_rows(rec)
    H = np.array([r["H"][:G4P_CELLS] for r in rows], float)
    return {"Q": float(np.sqrt(np.mean(H**2))), "steps": len(rows)}


def g4p_D(b1, b2):
    t2 = {}
    for r in b2["per_step"]:
        t2.setdefault(round(r["t"], 9), []).append(r)
    diffs, ts = [], []
    for r in _window_rows(b1):
        cands = [x for x in t2.get(round(r["t"], 9), []) if abs(x["t"] - r["t"]) <= MATCH_TOL]
        if len(cands) != 1:
            raise ValueError(f"B1 step at t {r['t']} has {len(cands)} B2 matches within {MATCH_TOL:g}")
        diffs.append(np.asarray(r["H"][:G4P_CELLS], float) - np.asarray(cands[0]["H"][:G4P_CELLS], float))
        ts.append(r["t"])
    d = np.array(diffs)
    half = len(d)//2
    return {"D": float(np.sqrt(np.mean(d**2))), "steps": len(d),
            "rms_first_half": float(np.sqrt(np.mean(d[:half]**2))) if half else None,
            "rms_second_half": float(np.sqrt(np.mean(d[half:]**2))) if half else None}


def band3(value, c):
    return "PASS" if value <= c else "INCONCLUSIVE" if value <= 2*c else "FAIL"


def g4p(recs):
    """recs: {"B1", "B2", "B1c", "B2c"} -> record."""
    q = {a: g4p_Q(recs[a]) for a in ("B1", "B2")}
    for a in q:
        q[a]["verdict"] = band3(q[a]["Q"], C)
    d = g4p_D(recs["B1"], recs["B2"])
    d["verdict"] = band3(d["D"], C_D)
    ctrl = {a: g4p_Q(recs[a]) for a in ("B1c", "B2c")}
    ctrl_ok = all(v["Q"] <= C for v in ctrl.values())
    lines = [q["B1"]["verdict"], q["B2"]["verdict"], d["verdict"]]
    if not ctrl_ok:
        verdict = "INCONCLUSIVE"
    elif "FAIL" in lines:
        verdict = "FAIL"
    elif all(v == "PASS" for v in lines):
        verdict = "PASS"
    else:
        verdict = "INCONCLUSIVE"
    ratio = q["B1"]["Q"]/q["B2"]["Q"] if q["B2"]["Q"] > 0 else None
    growth = {"D": d["D"], "D_band": d["verdict"], "Q_B1_over_Q_B2": ratio,
              "D_rms_first_half_of_window": d["rms_first_half"], "D_rms_second_half_of_window": d["rms_second_half"],
              "note": "Amendment 1: read before any G4' FAIL is called"}
    return {"line_1": q, "line_2": d, "control": {**ctrl, "pass": ctrl_ok, "ceiling": C},
            "C": C, "C_D": C_D, "verdict": verdict, "line_2_growth_between_step_sizes": growth}


# ---------------------------------------------------------------- pieces

def feeding_problems(name, rec):
    fe = rec.get("feeding") or {}
    out = []
    if fe.get("hold_count", 1):
        out.append(f"{name} feeding holds: {fe.get('holds')}")
    if fe.get("unmatched_alpha_like_elsewhere_not_a_or_b", {"missing": 1}):
        out.append(f"{name} unmatched alpha-like input that is not a or b: "
                   f"{fe.get('unmatched_alpha_like_elsewhere_not_a_or_b')}")
    return out


def same_numbers(a, b, with_state=True):
    """Bit-for-bit comparison of two records of the same arm and span: per-step t, H, M; the dense rows; the saves'
    rows; the final state's sha256."""
    diffs = []
    if len(a["per_step"]) != len(b["per_step"]):
        diffs.append("per_step length")
    for i, (x, y) in enumerate(zip(a["per_step"], b["per_step"])):
        if x["t"] != y["t"] or x["H"] != y["H"] or x["M"] != y["M"]:
            diffs.append(f"per_step {i}")
    if len(a["dense"]) != len(b["dense"]):
        diffs.append("dense length")
    keys = ("step", "t", "K", "alpha", "X", "a", "b", "Aa", "Lambda", "K_600")
    for x, y in zip(a["dense"], b["dense"]):
        for k in keys:
            if x[k] != y[k]:
                diffs.append(f"dense step {x['step']} {k}")
    for t in set(a.get("saves", {})) | set(b.get("saves", {})):
        if a["saves"].get(t, {}).get("row") != b["saves"].get(t, {}).get("row"):
            diffs.append(f"save {t}")
    if with_state and (a.get("state_sha256") is None or a.get("state_sha256") != b.get("state_sha256")):
        diffs.append("final state sha256")
    return {"bitwise": not diffs, "differences": diffs[:50], "difference_count": len(diffs),
            "per_step_compared": min(len(a["per_step"]), len(b["per_step"])), "dense_compared": len(a["dense"])}


def score_p10(out):
    """DESIGN r1 s5 hold 3: ten steps of each ring arm with the feeding log and zero holds."""
    rep, problems = {}, []
    for arm in ("R1f", "R2f"):
        try:
            rec = load(out / f"{arm}-p10.json")
        except (OSError, ValueError) as e:
            problems.append(f"{arm}-p10 record missing or unreadable ({e})")
            continue
        fe = rec.get("feeding") or {}
        rep[arm] = {"complete": rec.get("complete"), "steps": rec.get("steps"), "step_wall": rec.get("step_wall"),
                    "feeding": {k: fe.get(k) for k in ("solves_registered", "hold_count", "holds", "collisions",
                                                      "alpha_calls_total", "alpha_calls_by_method_caller",
                                                      "unmatched_alpha_like_elsewhere", "alpha_like_band")}}
        if rec.get("complete") is not True or rec.get("steps") != 10:
            problems.append(f"{arm}-p10 did not complete 10 steps")
        problems += feeding_problems(f"{arm}-p10", rec)
    rep["problems"] = problems
    rep["verdict"] = "PASS" if not problems else "HOLD"
    (out / "score-p10.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("ring score p10", rep["verdict"], problems, flush=True)
    return EXIT_OK if not problems else EXIT_HOLD


def score_flag(out, stepcheck_out):
    """G4' r3 s4 flag check: B2 with the flag present and off, against the stepping check's own B2f, 10 steps."""
    problems = []
    try:
        new, old = load(out / "B2-p10.json"), load(stepcheck_out / "B2f-p10.json")
    except (OSError, ValueError) as e:
        problems.append(f"flag check records missing or unreadable ({e})")
        rep = {}
    else:
        rep = {"compare": same_numbers(new, old, with_state=False),
               "alpha_calls_total": {"B2": new["feeding"]["alpha_calls_total"],
                                     "stepcheck_B2f": old["feeding"]["alpha_calls_total"]},
               "solves": {"B2": new["lapse_solves"], "stepcheck_B2f": old["lapse_solves"]},
               "step_wall": {"B2": new["step_wall"], "stepcheck_B2f": old["step_wall"]}}
        if not rep["compare"]["bitwise"]:
            problems.append(f"flag check: B2 differs from the stepping check's B2f {rep['compare']['differences']}")
        if rep["solves"]["B2"] != rep["solves"]["stepcheck_B2f"]:
            problems.append("flag check: lapse solve counts differ")
        problems += feeding_problems("B2-p10", new)
    rep["problems"] = problems
    rep["verdict"] = "PASS" if not problems else "HOLD"
    (out / "score-flag.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("flag check", rep["verdict"], problems, flush=True)
    return EXIT_OK if not problems else EXIT_HOLD


def score_onoff(off_dir, on_dir):
    """Duet's condition: the ring arms' 10 steps bit for bit with the G4' lanes off and on. Also reads the G4'
    pieces run alongside (complete, flag arms' alpha exactly 1 is checked in the arm itself)."""
    problems, rep = [], {}
    for arm in ("R1f", "R2f"):
        try:
            a, b = load(off_dir / f"{arm}-p10.json"), load(on_dir / f"{arm}-p10.json")
        except (OSError, ValueError) as e:
            problems.append(f"{arm}: on/off records missing or unreadable ({e})")
            continue
        rep[arm] = same_numbers(a, b)
        if not rep[arm]["bitwise"]:
            problems.append(f"{arm}: differs with the G4' lanes on {rep[arm]['differences']}")
    for arm in ("B1", "B2", "B1c", "B2c"):
        try:
            rec = load(on_dir / f"{arm}-p10.json")
        except (OSError, ValueError) as e:
            problems.append(f"{arm}-p10 missing or unreadable ({e})")
            continue
        rep[arm] = {"complete": rec.get("complete"), "step_wall": rec.get("step_wall"),
                    "alpha_one_flag": rec.get("alpha_one_flag")}
        if rec.get("complete") is not True:
            problems.append(f"{arm}-p10 did not complete")
        if rec.get("feeding") is not None:
            problems += feeding_problems(f"{arm}-p10", rec)
    rep["problems"] = problems
    rep["verdict"] = "PASS" if not problems else "HOLD"
    (on_dir / "score-onoff.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("on/off check", rep["verdict"], problems, flush=True)
    return EXIT_OK if not problems else EXIT_HOLD


def score_full(out):
    problems, rep = [], {}
    rep["scorer_check"] = self_check()
    if not rep["scorer_check"]["pass"]:
        problems.append("scorer check on the dr 0.05 arms did not read R = 1 FAIL and PASS at 1/16")
    recs = {}
    for arm in ("R1f", "R2f", "B1", "B2", "B1c", "B2c"):
        p = out / f"{arm}-full.json"
        if p.exists():
            recs[arm] = load(p)
    for arm in ("R1f", "R2f"):
        if recs.get(arm, {}).get("complete") is not True:
            problems.append(f"{arm} missing or incomplete")
        else:
            problems += feeding_problems(arm, recs[arm])
    if all(recs.get(a, {}).get("complete") is True for a in ("R1f", "R2f")):   # read even under a hold, reported
        rep["ring"] = ring_reading(recs["R1f"], recs["R2f"])
        rep["second_reading_M"] = m_reading(recs["R1f"], recs["R2f"])
        rep["last_cell_records_only"] = {a: last_cell_report(recs[a]) for a in ("R1f", "R2f")}
        rep["ring_arms"] = {a: {"step_wall": recs[a].get("step_wall"), "dt": recs[a]["dt"], "steps": recs[a]["steps"],
                                "feeding": {k: recs[a]["feeding"].get(k) for k in (
                                    "solves_registered", "hold_count", "collisions", "max_collision_u_difference",
                                    "alpha_calls_total", "unmatched_alpha_like_elsewhere", "alpha_like_band")},
                                "max_stage_residual_dense": max((x["stage_max_abs_K_t_minus_kdot"] or 0.0)
                                                                for x in recs[a]["dense"])}
                            for a in ("R1f", "R2f")}
    g4 = [a for a in ("B1", "B2", "B1c", "B2c") if recs.get(a, {}).get("complete") is True]
    if len(g4) == 4:
        rep["g4_prime"] = g4p({a: recs[a] for a in g4})
        for a in ("B1", "B2"):
            problems += feeding_problems(a, recs[a])
    else:
        rep["g4_prime"] = {"verdict": "NOT RUN", "complete_arms": g4,
                           "note": "G4' needs all four arms; none is scored on a part"}
    rep["problems"] = problems
    rep["status"] = "HOLD" if problems else "COMPLETE"
    (out / "score-full.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("score full", rep["status"], "ring", rep.get("ring", {}).get("verdict"), "G4'",
          rep["g4_prime"]["verdict"], problems, flush=True)
    return EXIT_HOLD if problems else EXIT_OK
