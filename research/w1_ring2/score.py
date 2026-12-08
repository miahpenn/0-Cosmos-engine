"""Scorer for DESIGN r2 FINAL (FROZEN), ring test of the connection term at dr 0.1 and 0.05 (Drive
1OiCh4pM3mT8Su9Gr327RgrehVZcxjm1l, sha256 b90a970d...). Wright, 2026-12-08. Reads records only; NumPy and the stdlib.

s2 Lines. E = (4 H_fine - H_coarse)/3 at common times (fine step 2k = coarse step k), t 0.03 to 2.1, per cell.
Ebar = shell-volume-weighted mean of E over r < 0.3 (cells 0-2 at dr 0.1, 0-5 at dr 0.05).
  Control  K at 0.05, max |E| at cell 0: within 5% of 8.784e-8, else VOID.
  G3       T at 0.05, max |E| at cell 0: < 1.5e-8 hit; 1.5e-8 to 3.3e-8 passes G3, prediction miss, not adopted;
           > 3.3e-8 killed.
  E1/E0    median over t 1.5 to 2.1 of E(cell 1)/E(cell 0), dr 0.05. T 0.6 to 1.5: cusp gone; at most 0.4: the
           term hides it; 0.4 to 0.6: undecided; above 1.5: cell 0 suppressed, not adopted. K at most 0.4 only checks
           that the cusp is there.
  Ebar     factor of max |Ebar|, dr 0.1 -> 0.05. K under 9: VOID. T at least 9. Not evidence for the term alone.
  C        max |C| over cells 0-5, dr 0.05 arms only (s5): T must not exceed K at t 0.8235, 1.6455 and 2.1, coarse
           against coarse and fine against fine.
  Time share  |E3 - E|/|E| at the cell-0 peak, E3 = (8 H_fine - H_coarse)/7: over 25%, that pair is undecided.
Mechanism adopted (proposed) only if every line is met; one miss and it is not adopted on this run.
Report only: the cell-0 factor (dr 0.1 -> 0.05); the factor of the volume-weighted rms of E; T above 3e-9 at
dr 0.05 ("the toy is missing something").
s3 hold 6, scorer check: A1n, A2n (W1 run 47697577145) as K: the control passes. As T: G3 killed, E1/E0 "hides it".
As T / 100: G3 hit, E1/E0 still "hides it", mechanism not adopted.
"""
import json
import math
from pathlib import Path

import numpy as np

HARNESS_ROOT = Path(__file__).resolve().parents[2]
INPUTS = HARNESS_ROOT / "results/research/w1_ring_inputs"
EXIT_OK, EXIT_HOLD = 0, 5

WINDOW = (0.03, 2.1)
CONTROL_E = 8.784e-8
CONTROL_TOL = 0.05
G3_HIT, G3_KILL = 1.5e-8, 3.3e-8
E1E0_WINDOW = (1.5, 2.1)
E1E0_GONE = (0.6, 1.5)
E1E0_HIDES = 0.4
EBAR_MIN = 9.0
EBAR_R = 0.3
C_TIMES = ("0.8235", "1.6455", "2.1")
C_CELLS = 6
TIME_SHARE = 0.25
T_TOY_FLAG = 3e-9
CLOCK_TOL = 1e-9
MATCH_TOL = 1e-12
PAIRS = {"K": ("K1", "K2"), "T": ("T1", "T2"), "Kx": ("K1x", "K2x"), "Tx": ("T1x", "T2x")}
ARMS = ("K1", "K2", "T1", "T2", "K1x", "K2x", "T1x", "T2x")


def load(path):
    return json.loads(Path(path).read_text())


# ---------------------------------------------------------------- E

def series(rec, key="H"):
    """{step: (t, values at cells 0-5)} at the recorded steps (a record without step numbers: one row per step)."""
    return {r.get("step", i): (float(r["t"]), np.asarray(r[key][:6], float)) for i, r in enumerate(rec["per_step"])}


def pair_E(coarse_rec, fine_rec, scale=1.0, window=WINDOW):
    """t, E, E3 (rows: common times; columns: cells 0-5)."""
    coarse, fine = series(coarse_rec), series(fine_rec)
    ts, E, E3 = [], [], []
    for k, (tc, hc) in sorted(coarse.items()):
        if 2*k not in fine:
            continue
        tf, hf = fine[2*k]
        if abs(tc - tf) > MATCH_TOL:
            raise ValueError(f"common times do not line up at coarse step {k}: {tc} {tf}")
        if not (window[0] - CLOCK_TOL <= tc <= window[1] + CLOCK_TOL):
            continue
        hc, hf = hc*scale, hf*scale
        ts.append(tc)
        E.append((4*hf - hc)/3)
        E3.append((8*hf - hc)/7)
    if not ts:
        raise ValueError("no common times in the window")
    return np.array(ts), np.array(E), np.array(E3)


def shell_weights(dr, cells):
    i = np.arange(cells, dtype=float)
    return ((i + 1)**3 - i**3)*dr**3


def ebar_cells(dr):
    return int(round(EBAR_R/dr))   # r < 0.3: 3 cells at dr 0.1, 6 at dr 0.05


def pair_reading(coarse_rec, fine_rec, dr, scale=1.0):
    t, E, E3 = pair_E(coarse_rec, fine_rec, scale)
    e0 = E[:, 0]
    i = int(np.argmax(np.abs(e0)))
    share = float(abs(E3[i, 0] - E[i, 0])/abs(E[i, 0])) if E[i, 0] != 0 else math.inf
    nb = ebar_cells(dr)
    w = shell_weights(dr, nb)
    ebar = E[:, :nb] @ w/w.sum()
    j = int(np.argmax(np.abs(ebar)))
    rms = np.sqrt((E[:, :nb]**2) @ w/w.sum())
    late = (t >= E1E0_WINDOW[0] - CLOCK_TOL) & (t <= E1E0_WINDOW[1] + CLOCK_TOL)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = E[late, 1]/E[late, 0]
    return {"dr": dr, "common_times": int(t.size), "window": [float(t[0]), float(t[-1])],
            "max_abs_E_cell0": float(abs(e0[i])), "at_t": float(t[i]), "E_cell0_at_peak": float(e0[i]),
            "E3_cell0_at_peak": float(E3[i, 0]), "time_share": share,
            "time_share_undecided": bool(not share <= TIME_SHARE),
            "ebar_cells": nb, "max_abs_Ebar": float(abs(ebar[j])), "Ebar_at_t": float(t[j]),
            "max_rms_E_r_lt_0.3": float(np.max(rms)),
            "E1_over_E0_median_t_1.5_2.1": float(np.median(ratio)) if ratio.size else None,
            "E1_over_E0_times": int(ratio.size),
            "max_abs_E_cells_0_5": np.max(np.abs(E), axis=0).tolist()}


def control_line(k):
    v = k["max_abs_E_cell0"]
    ok = abs(v - CONTROL_E) <= CONTROL_TOL*CONTROL_E and not k["time_share_undecided"]
    return {"max_abs_E_cell0": v, "prediction": CONTROL_E, "relative_gap": (v - CONTROL_E)/CONTROL_E,
            "reading": "met" if ok else ("undecided (time share)" if k["time_share_undecided"] else "VOID")}


def g3_line(tp):
    v = tp["max_abs_E_cell0"]
    if tp["time_share_undecided"]:
        reading = "undecided (time share)"
    elif v < G3_HIT:
        reading = "hit"
    elif v <= G3_KILL:
        reading = "passes G3, prediction miss, not adopted"
    else:
        reading = "killed"
    return {"max_abs_E_cell0": v, "hit_below": G3_HIT, "kill_above": G3_KILL, "reading": reading,
            "report_only_T_above_3e-9": bool(v > T_TOY_FLAG)}


def e1e0_line(k, tp):
    rt, rk = tp["E1_over_E0_median_t_1.5_2.1"], k["E1_over_E0_median_t_1.5_2.1"]
    if rt is None or not math.isfinite(rt):
        t_read = "unreadable"
    elif E1E0_GONE[0] <= rt <= E1E0_GONE[1]:
        t_read = "cusp gone"
    elif rt <= E1E0_HIDES:
        t_read = "hides it"
    elif rt < E1E0_GONE[0]:
        t_read = "undecided"
    else:
        t_read = "cell 0 suppressed, not adopted"
    k_ok = rk is not None and math.isfinite(rk) and rk <= E1E0_HIDES
    return {"T": rt, "K": rk, "T_reading": t_read, "K_cusp_present": bool(k_ok),
            "reading": "met" if t_read == "cusp gone" and k_ok else "not met"}


def ebar_line(k, kx, tp, tx):
    fk = kx["max_abs_Ebar"]/k["max_abs_Ebar"] if k["max_abs_Ebar"] > 0 else math.inf
    ft = tx["max_abs_Ebar"]/tp["max_abs_Ebar"] if tp["max_abs_Ebar"] > 0 else math.inf
    reading = "VOID" if fk < EBAR_MIN else ("met" if ft >= EBAR_MIN else "not met")
    return {"K_factor": fk, "T_factor": ft, "min": EBAR_MIN, "reading": reading,
            "note": "not evidence for the term by itself"}


def c_line(recs):
    rows, ok = {}, True
    for kname, tname in (("K1", "T1"), ("K2", "T2")):
        for t in C_TIMES:
            ck = float(np.max(np.abs(np.asarray(recs[kname]["saves"][t]["C_full"][:C_CELLS], float))))
            ct = float(np.max(np.abs(np.asarray(recs[tname]["saves"][t]["C_full"][:C_CELLS], float))))
            rows[f"{tname} vs {kname} t {t}"] = {"K": ck, "T": ct, "K_over_T": ck/ct if ct > 0 else math.inf,
                                                 "T_not_above_K": bool(ct <= ck)}
            ok = ok and ct <= ck
    return {"rows": rows, "reading": "met" if ok else "not met"}


def lines(recs, scale_t=1.0):
    """Every s2 line from the eight records. recs: {arm: record}."""
    k = pair_reading(recs["K1"], recs["K2"], 0.05)
    tp = pair_reading(recs["T1"], recs["T2"], 0.05, scale_t)
    kx = pair_reading(recs["K1x"], recs["K2x"], 0.1)
    tx = pair_reading(recs["T1x"], recs["T2x"], 0.1, scale_t)
    out = {"pairs": {"K": k, "T": tp, "Kx": kx, "Tx": tx},
           "control": control_line(k), "G3": g3_line(tp), "E1_E0": e1e0_line(k, tp),
           "Ebar_factor": ebar_line(k, kx, tp, tx), "C": c_line(recs)}
    undecided = [p for p, v in out["pairs"].items() if v["time_share_undecided"]]
    out["time_share_undecided_pairs"] = undecided
    out.update(verdict(out))
    out["report_only"] = {
        "cell0_factor": {"K": kx["max_abs_E_cell0"]/k["max_abs_E_cell0"] if k["max_abs_E_cell0"] else None,
                         "T": tx["max_abs_E_cell0"]/tp["max_abs_E_cell0"] if tp["max_abs_E_cell0"] else None},
        "rms_factor": {"K": kx["max_rms_E_r_lt_0.3"]/k["max_rms_E_r_lt_0.3"] if k["max_rms_E_r_lt_0.3"] else None,
                       "T": tx["max_rms_E_r_lt_0.3"]/tp["max_rms_E_r_lt_0.3"] if tp["max_rms_E_r_lt_0.3"] else None},
        "T_above_3e-9_at_dr_0.05": out["G3"]["report_only_T_above_3e-9"], "feeds_verdict": False}
    return out


def verdict(out):
    void = [n for n in ("control", "Ebar_factor") if out[n]["reading"] == "VOID"]
    met = {"control": out["control"]["reading"] == "met", "G3": out["G3"]["reading"] == "hit",
           "E1_E0": out["E1_E0"]["reading"] == "met", "Ebar_factor": out["Ebar_factor"]["reading"] == "met",
           "C": out["C"]["reading"] == "met", "time_share": not out["time_share_undecided_pairs"]}
    adopted = all(met.values()) and not void
    return {"lines_met": met, "void_lines": void, "mechanism_adopted_proposed": bool(adopted),
            "run_reading": "VOID" if void else ("mechanism adopted (proposed)" if adopted else "mechanism not adopted")}


# ---------------------------------------------------------------- hold 6: the scorer check

def self_check():
    a1, a2 = load(INPUTS / "A1n-full.json"), load(INPUTS / "A2n-full.json")
    as_k = pair_reading(a1, a2, 0.05)
    ctrl = control_line(as_k)
    as_t = pair_reading(a1, a2, 0.05)
    g3_t, e_t = g3_line(as_t), e1e0_line(as_k, as_t)
    t100 = pair_reading(a1, a2, 0.05, scale=1/100)
    g3_100, e_100 = g3_line(t100), e1e0_line(as_k, t100)
    adopted_100 = g3_100["reading"] == "hit" and e_100["reading"] == "met"
    checks = {"as_K_control_passes": ctrl["reading"] == "met",
              "as_T_G3_killed": g3_t["reading"] == "killed",
              "as_T_E1E0_hides_it": e_t["T_reading"] == "hides it",
              "as_T_over_100_G3_hit": g3_100["reading"] == "hit",
              "as_T_over_100_E1E0_hides_it": e_100["T_reading"] == "hides it",
              "as_T_over_100_not_adopted": not adopted_100}
    return {"as_K": {"pair": as_k, "control": ctrl}, "as_T": {"G3": g3_t, "E1_E0": e_t},
            "as_T_over_100": {"G3": g3_100, "E1_E0": e_100, "adopted": adopted_100},
            "checks": checks, "pass": all(checks.values())}


# ---------------------------------------------------------------- pieces

def feeding_problems(name, rec, term_sites):
    fe = rec.get("feeding") or {}
    out = []
    if fe.get("hold_count", 1):
        out.append(f"{name} feeding holds: {fe.get('holds')}")
    if fe.get("unmatched_alpha_like_elsewhere_not_a_or_b", {"missing": 1}):
        out.append(f"{name} unmatched alpha-like input that is not a or b: "
                   f"{fe.get('unmatched_alpha_like_elsewhere_not_a_or_b')}")
    sites = set(fe.get("term_sites", {"missing": 1}))
    if rec.get("term_on"):
        if not sites:
            out.append(f"{name}: term on but no derivative call inside it was logged")
        extra = sorted(sites - set(term_sites))
        if extra:
            out.append(f"{name}: term call sites not on the named list: {extra}")
        if not rec.get("term_calls"):
            out.append(f"{name}: term on but never called")
    elif sites or rec.get("term_calls"):
        out.append(f"{name}: term off but term calls were logged")
    return out


def same_numbers(a, b, with_state=True):
    """Bit-for-bit comparison of two records of the same arm and span: per-step t, H, M; dense rows; saves; state."""
    diffs = []
    if len(a["per_step"]) != len(b["per_step"]):
        diffs.append("per_step length")
    for i, (x, y) in enumerate(zip(a["per_step"], b["per_step"])):
        if x["t"] != y["t"] or x["H"] != y["H"] or x["M"] != y["M"]:
            diffs.append(f"per_step {i}")
    if len(a["dense"]) != len(b["dense"]):
        diffs.append("dense length")
    keys = ("step", "t", "K", "alpha", "X", "a", "b", "Aa", "Lambda", "K_far")
    for x, y in zip(a["dense"], b["dense"]):
        for k in keys:
            if x[k] != y[k]:
                diffs.append(f"dense step {x['step']} {k}")
    for t in set(a.get("saves", {})) | set(b.get("saves", {})):
        sa, sb = a["saves"].get(t, {}), b["saves"].get(t, {})
        if sa.get("row") != sb.get("row") or sa.get("C_full") != sb.get("C_full"):
            diffs.append(f"save {t}")
    if with_state and (a.get("state_sha256") is None or a.get("state_sha256") != b.get("state_sha256")):
        diffs.append("final state sha256")
    return {"bitwise": not diffs, "differences": diffs[:50], "difference_count": len(diffs),
            "per_step_compared": min(len(a["per_step"]), len(b["per_step"])), "dense_compared": len(a["dense"])}


def score_host(out):
    """s3 hold 1: ten as-coded A1n steps equal rows 1-10 of per_step in A1n-full.json, H and M at cells 0-5."""
    problems, rep = [], {}
    try:
        got, ref = load(out / "A1n-p10.json"), load(INPUTS / "A1n-full.json")
    except (OSError, ValueError) as e:
        problems.append(f"host check records missing or unreadable ({e})")
    else:
        rows = {r["step"]: r for r in got["per_step"]}
        diffs = []
        for s in range(1, 11):
            if s not in rows:
                diffs.append(f"step {s} missing")
                continue
            a, b = rows[s], ref["per_step"][s]
            for key in ("H", "M"):
                if a[key][:6] != b[key][:6]:
                    diffs.append(f"step {s} {key}")
            if a["t"] != b["t"]:
                diffs.append(f"step {s} t")
        first = rows.get(1)
        rep = {"complete": got.get("complete"), "steps": got.get("steps"), "differences": diffs,
               "step1_H0": None if first is None else [first["H"][0], ref["per_step"][1]["H"][0]],
               "rule": "rows 1-10, H and M at cells 0-5, bit for bit"}
        if got.get("complete") is not True or diffs:
            problems.append(f"host check: A1n ten steps do not equal A1n-full.json rows 1-10 {diffs[:12]}")
    rep["problems"] = problems
    rep["verdict"] = "PASS" if not problems else "HOLD"
    (out / "score-host.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("host check", rep["verdict"], problems, flush=True)
    return EXIT_OK if not problems else EXIT_HOLD


def score_p10(out, term_sites):
    """s3 holds 4 and 5: ten steps of every arm with the feeding log and zero holds; K1 with the wrap present but
    off equals K1 with no wrap, bit for bit."""
    rep, problems = {}, []
    recs = {}
    for arm in ARMS:
        try:
            recs[arm] = rec = load(out / f"{arm}-p10.json")
        except (OSError, ValueError) as e:
            problems.append(f"{arm}-p10 record missing or unreadable ({e})")
            continue
        fe = rec.get("feeding") or {}
        rep[arm] = {"complete": rec.get("complete"), "steps": rec.get("steps"), "step_wall": rec.get("step_wall"),
                    "term_on": rec.get("term_on"), "term_calls": rec.get("term_calls"),
                    "feeding": {k: fe.get(k) for k in ("solves_registered", "hold_count", "holds", "collisions",
                                                      "alpha_calls_total", "alpha_calls_by_method_caller",
                                                      "unmatched_alpha_like_elsewhere", "alpha_like_band",
                                                      "term_sites", "term_site_calls_total")}}
        if rec.get("complete") is not True or rec.get("steps") != 10:
            problems.append(f"{arm}-p10 did not complete 10 steps")
        problems += feeding_problems(f"{arm}-p10", rec, term_sites)
    try:
        nowrap = load(out / "K1-p10-nowrap.json")
    except (OSError, ValueError) as e:
        problems.append(f"hold 4: K1-p10-nowrap missing or unreadable ({e})")
    else:
        if "K1" in recs:
            rep["hold_4_K1_wrap_off_vs_no_wrap"] = same_numbers(recs["K1"], nowrap)
            if not rep["hold_4_K1_wrap_off_vs_no_wrap"]["bitwise"]:
                problems.append(f"hold 4: K1 with the wrap off differs from K1 with no wrap "
                                f"{rep['hold_4_K1_wrap_off_vs_no_wrap']['differences']}")
            if nowrap.get("term_wrap_present") is not False or recs["K1"].get("term_wrap_present") is not True:
                problems.append("hold 4: the two K1 pieces are not wrap-present-off and no-wrap")
    rep["term_sites_named"] = sorted(term_sites)
    rep["problems"] = problems
    rep["verdict"] = "PASS" if not problems else "HOLD"
    (out / "score-p10.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("ring r2 score p10", rep["verdict"], problems, flush=True)
    return EXIT_OK if not problems else EXIT_HOLD


def score_full(out, term_sites):
    problems, rep = [], {}
    rep["scorer_check"] = self_check()
    if not rep["scorer_check"]["pass"]:
        problems.append("scorer check (hold 6) did not read as written")
    recs = {}
    for arm in ARMS:
        p = out / f"{arm}-full.json"
        if p.exists():
            recs[arm] = load(p)
        if recs.get(arm, {}).get("complete") is not True:
            problems.append(f"{arm} missing or incomplete")
        else:
            problems += feeding_problems(arm, recs[arm], term_sites)
    if all(recs.get(a, {}).get("complete") is True for a in ARMS):
        rep["lines"] = lines(recs)
        rep["arms"] = {a: {"step_wall": recs[a].get("step_wall"), "dt": recs[a]["dt"], "steps": recs[a]["steps"],
                           "term_on": recs[a]["term_on"], "term_calls": recs[a]["term_calls"],
                           "feeding": {k: recs[a]["feeding"].get(k) for k in (
                               "solves_registered", "hold_count", "collisions", "max_collision_u_difference",
                               "alpha_calls_total", "unmatched_alpha_like_elsewhere", "alpha_like_band",
                               "term_site_calls_total")},
                           "max_stage_residual_dense": max((x["stage_max_abs_K_t_minus_kdot"] or 0.0)
                                                           for x in recs[a]["dense"])}
                       for a in ARMS}
    rep["problems"] = problems
    rep["status"] = "HOLD" if problems else "COMPLETE"
    (out / "score-full.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("score full", rep["status"], rep.get("lines", {}).get("run_reading"), problems, flush=True)
    return EXIT_HOLD if problems else EXIT_OK
