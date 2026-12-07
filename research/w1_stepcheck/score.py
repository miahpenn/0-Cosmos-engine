"""Scorer for the W1 G4 stepping check (DESIGN r2 s5 with AMENDMENT 1 s3). Wright, 2026-12-07. Reads records only.

p10   The 10-step F piece (AMENDMENT 1 s2). PASS only if both pieces completed with no feeding hold (no call on an
      older solve, no unmatched alpha-like call at an alpha site, no alpha into a method F does not feed, no odd
      parity), no unmatched alpha-like call elsewhere that is not a or b (AMENDMENT 2 s2), and B2f's alpha calls,
      by method and caller chain, equal B2n's register-only list call for call (solver files named alike,
      AMENDMENT 2 s1). The same a-or-b rule holds for the full F arms at scoring.
      Collisions are counted and reported, not a hold.
full  Control first: fresh B2n against the stored B2n (dense rows, per-step centre H and M, saves at 0.015,
      0.8235 and 1.6455), bit for bit. On an AMD EPYC 9V74 any mismatch is a HOLD; on another CPU class the
      mismatch is reported and the control reads d(B2n) <= -8e-14.
      Readings for each repair X in {u, f}, over B1X and B2X:
        d       = K[0] - mean K[1..5] from saves["1.6455"].K_centre
        late    = d - (the same at dense row 13, t 0.4290)
        S       = d(B1X) + d(B2X)            REMOVED -6e-14..+1.0e-13, NOT REMOVED <= -1.2e-13,
                                             UNEXPLAINED > +1.0e-13, otherwise UNDECIDED
        S_late  = late(B1X) + late(B2X)      REMOVED -4.5e-14..+6e-14, NOT REMOVED <= -7.5e-14,
                                             UNEXPLAINED > +6e-14, otherwise UNDECIDED
        drift   = K_600(BkX) - K_600(Bko stored) at t 1.6455, k = 1, 2: REMOVED if both |drift| <= 10% of the
                  stored as-coded drift (Bkn - Bko), NOT REMOVED if either >= 50%, otherwise UNDECIDED
      A repair is REMOVED only if all three readings say so; NOT REMOVED if all three say so; otherwise UNDECIDED
      with each reading reported (UNEXPLAINED in S or S_late means not REMOVED).
      F CLEAN: |d| <= 5e-15 in both F arms. Recommendation per r2 s5's table.
      Reported, not decisive (r2 s6): rms centre H over t 0.62 to 1.02 for every arm; the dense stage residual.
"""
import json
from pathlib import Path

import numpy as np

HARNESS_ROOT = Path(__file__).resolve().parents[2]
INPUTS = HARNESS_ROOT / "results/research/w1_stepcheck_inputs"
STORED = {  # W1 run 47697577145 attempt 1 (AMD EPYC 9V74) records; sha256 pinned in INPUTS/SHA256SUMS
    "B2n": "B2n-full.json", "B1n": "B1n-full.json", "B1o": "B1o-full.json", "B2o": "B2o-full.json"}
W1_CPU = "AMD EPYC 9V74 80-Core Processor"
CONTROL_D_LIMIT = -8e-14
SAVE = "1.6455"
LATE_ROW = 13
BANDS = {  # (removed_lo, removed_hi, not_removed_at_or_below)
    "S": (-6e-14, 1.0e-13, -1.2e-13),
    "S_late": (-4.5e-14, 6e-14, -7.5e-14)}
STORED_S, STORED_S_LATE = -2.03e-13, -1.22e-13
F_CLEAN = 5e-15
H_WINDOW = (0.62, 1.02)
EXIT_OK, EXIT_HOLD = 0, 5


def load(path):
    return json.loads(Path(path).read_text())


def d_of(k):
    k = np.asarray(k, float)
    return float(k[0] - np.mean(k[1:6]))


def readings(rec):
    """d, late part and K_600 at t 1.6455 of one arm record."""
    d = d_of(rec["saves"][SAVE]["K_centre"])
    row = rec["dense"][LATE_ROW]
    return {"d": d, "late": d - d_of(row["K"]), "late_row_t": row["t"], "late_row_step": row["step"],
            "K_600": float(rec["saves"][SAVE]["K_600"]), "t": rec["saves"][SAVE]["t"]}


def band(name, value):
    lo, hi, nr = BANDS[name]
    if lo <= value <= hi:
        return "REMOVED"
    if value <= nr:
        return "NOT REMOVED"
    if value > hi:
        return "UNEXPLAINED"
    return "UNDECIDED"


def drift_reading(arm_k600, stored):
    out, verdicts = {}, []
    for k in ("1", "2"):
        base = stored[f"B{k}n"]["K_600"] - stored[f"B{k}o"]["K_600"]
        drift = arm_k600[k] - stored[f"B{k}o"]["K_600"]
        frac = abs(drift)/abs(base)
        out[f"B{k}"] = {"drift": drift, "stored_as_coded_drift": base, "fraction_of_stored": frac}
        verdicts.append(frac)
    if all(f <= 0.10 for f in verdicts):
        v = "REMOVED"
    elif any(f >= 0.50 for f in verdicts):
        v = "NOT REMOVED"
    else:
        v = "UNDECIDED"
    out["verdict"] = v
    return out


def combine(s, s_late, drift):
    vs = (s, s_late, drift)
    if all(v == "REMOVED" for v in vs):
        return "REMOVED"
    if all(v == "NOT REMOVED" for v in vs):
        return "NOT REMOVED"
    return "UNDECIDED"


def recommend(u, f, f_clean):
    if u == "REMOVED" and f == "REMOVED":
        return ("recommend F, with U as the simpler fallback" if f_clean else
                "recommend U, because feeding did not earn its extra change")
    if f == "REMOVED":
        return "the readout noise matters; recommend F"
    if u == "REMOVED":
        return "feeding adds something unexpected; stop and find out why"
    return "neither repair REMOVED: no recommendation from this run"


def h_rms(rec):
    t = np.array([r["t"] for r in rec["per_step"]])
    h = np.array([r["H"][0] for r in rec["per_step"]])
    k = (t >= H_WINDOW[0]) & (t <= H_WINDOW[1])
    return float(np.sqrt(np.mean(h[k]**2))) if k.any() else None


def control(fresh, stored, cpu):
    """Fresh B2n against the stored B2n on everything both hold up to t 1.6455."""
    diffs = []
    s_dense = {r["step"]: r for r in stored["dense"]}
    shared = [r for r in fresh["dense"] if r["step"] in s_dense]
    for r in shared:
        for k in ("K", "alpha", "X", "a", "b", "Aa", "Lambda", "K_600"):
            if r[k] != s_dense[r["step"]][k]:
                diffs.append(f"dense step {r['step']} {k}")
    n = len(fresh["per_step"])
    for i in range(n):
        a, b = fresh["per_step"][i], stored["per_step"][i]
        if a["t"] != b["t"] or a["H"] != b["H"] or a["M"] != b["M"]:
            diffs.append(f"per_step {i}")
    for t in ("0.015", "0.8235", SAVE):
        for k in ("K_centre", "K_600", "row", "observe"):
            if fresh["saves"][t][k] != stored["saves"][t][k]:
                diffs.append(f"save {t} {k}")
    on_class = cpu == W1_CPU
    d = d_of(fresh["saves"][SAVE]["K_centre"])
    rec = {"cpu_model": cpu, "on_w1_cpu_class": on_class, "dense_rows_compared": len(shared),
           "per_step_compared": n, "bitwise": not diffs, "differences": diffs[:50], "difference_count": len(diffs),
           "d_B2n": d}
    if on_class:
        rec["hold"] = bool(diffs)
        rec["reading"] = "bit for bit with the stored B2n" if not diffs else "HOLD: mismatch on the W1 CPU class"
    else:
        rec["hold"] = not d <= CONTROL_D_LIMIT
        rec["reading"] = (f"other CPU class: control is d(B2n) <= {CONTROL_D_LIMIT:g}: "
                          + ("met" if d <= CONTROL_D_LIMIT else "NOT met (HOLD)"))
    return rec


def score_p10(out):
    rep, problems = {}, []
    for arm in ("B2f", "B2n"):
        try:
            rec = load(out / f"{arm}-p10.json")
        except (OSError, ValueError) as e:
            problems.append(f"{arm}-p10 record missing or unreadable ({e})")
            continue
        fe = rec.get("feeding") or {}
        rep[arm] = {"complete": rec.get("complete"), "steps": rec.get("steps"), "step_wall": rec.get("step_wall"),
                    "feeding": fe}
        if rec.get("complete") is not True or rec.get("steps") != 10:
            problems.append(f"{arm}-p10 did not complete 10 steps")
        if fe.get("hold_count", 1):
            problems.append(f"{arm}-p10 feeding holds: {fe.get('holds')}")
        if fe.get("feed") is not (arm == "B2f"):
            problems.append(f"{arm}-p10 feeding mode is not as planned")
        if fe.get("unmatched_alpha_like_elsewhere_not_a_or_b", {"missing": 1}):
            problems.append(f"{arm}-p10 unmatched alpha-like input that is not a or b: "
                            f"{fe.get('unmatched_alpha_like_elsewhere_not_a_or_b')}")
    if not problems:
        f_list = rep["B2f"]["feeding"]["alpha_calls_by_method_caller"]
        n_list = rep["B2n"]["feeding"]["alpha_calls_by_method_caller"]
        only_f = {k: v for k, v in f_list.items() if n_list.get(k) != v}
        only_n = {k: v for k, v in n_list.items() if f_list.get(k) != v}
        rep["call_list_equal"] = not only_f and not only_n
        rep["call_list_differences"] = {"B2f": only_f, "B2n": only_n}
        rep["callers"] = sorted({k.split(" | ", 1)[1] for k in f_list})
        if only_f or only_n:
            problems.append("B2f's alpha calls differ from B2n's as-coded list")
    rep["problems"] = problems
    rep["verdict"] = "PASS" if not problems else "HOLD"
    (out / "score-p10.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("score p10", rep["verdict"], problems, flush=True)
    return EXIT_OK if not problems else EXIT_HOLD


def stored_records():
    return {k: load(INPUTS / v) for k, v in STORED.items()}


def score_full(out):
    stored_recs = stored_records()
    stored = {k: readings(v) for k, v in stored_recs.items()}
    arms = {a: load(out / f"{a}-full.json") for a in ("B1u", "B2u", "B1f", "B2f", "B2n")}
    problems = [f"{a} incomplete" for a, r in arms.items() if r.get("complete") is not True]
    cpu = arms["B2n"]["preflight"]["profile"]["cpu_model"]
    rep = {"stored_as_coded": {"S": stored["B1n"]["d"] + stored["B2n"]["d"],
                               "S_late": stored["B1n"]["late"] + stored["B2n"]["late"],
                               "design_S": STORED_S, "design_S_late": STORED_S_LATE,
                               "drift_B1": stored["B1n"]["K_600"] - stored["B1o"]["K_600"],
                               "drift_B2": stored["B2n"]["K_600"] - stored["B2o"]["K_600"]},
           "control": control(arms["B2n"], stored_recs["B2n"], cpu)}
    per_arm = {a: readings(r) for a, r in arms.items()}
    rep["arms"] = {a: {**per_arm[a], "rms_centre_H_t_0.62_1.02": h_rms(r),
                       "max_stage_residual_dense": max((x["stage_max_abs_K_t_minus_kdot"] or 0.0)
                                                       for x in r["dense"]),
                       "feeding": None if r.get("feeding") is None else
                       {k: r["feeding"][k] for k in ("solves_registered", "collisions", "max_collision_u_difference",
                                                    "hold_count", "alpha_calls_total",
                                                    "unmatched_alpha_like_elsewhere")},
                       "step_wall": r.get("step_wall")} for a, r in arms.items()}
    rep["stored_rms_centre_H_t_0.62_1.02"] = {a: h_rms(r) for a, r in stored_recs.items()}
    verdicts = {}
    for x in ("u", "f"):
        b1, b2 = per_arm[f"B1{x}"], per_arm[f"B2{x}"]
        s, s_late = b1["d"] + b2["d"], b1["late"] + b2["late"]
        drift = drift_reading({"1": b1["K_600"], "2": b2["K_600"]}, stored)
        v = {"S": s, "S_reading": band("S", s), "S_late": s_late, "S_late_reading": band("S_late", s_late),
             "drift": drift}
        v["verdict"] = combine(v["S_reading"], v["S_late_reading"], drift["verdict"])
        v["unexplained"] = [k for k in ("S", "S_late") if v[f"{k}_reading"] == "UNEXPLAINED"]
        verdicts[x.upper()] = v
    f_clean = all(abs(per_arm[a]["d"]) <= F_CLEAN for a in ("B1f", "B2f"))
    verdicts["F"]["CLEAN"] = f_clean
    rep["repairs"] = verdicts
    rep["recommendation"] = recommend(verdicts["U"]["verdict"], verdicts["F"]["verdict"], f_clean)
    if rep["control"]["hold"]:
        problems.append("control: " + rep["control"]["reading"])
    for a in ("B1f", "B2f"):
        fe = arms[a].get("feeding") or {}
        if fe.get("hold_count", 1):
            problems.append(f"{a} feeding holds {fe.get('holds')}")
        # AMENDMENT 2 s2: unmatched alpha-like inputs away from alpha sites are listed; any not a or b is a hold.
        if fe.get("unmatched_alpha_like_elsewhere_not_a_or_b", {"missing": 1}):
            problems.append(f"{a} unmatched alpha-like input that is not a or b: "
                            f"{fe.get('unmatched_alpha_like_elsewhere_not_a_or_b')}")
    rep["problems"] = problems
    rep["status"] = "HOLD" if problems else "COMPLETE"
    (out / "score-full.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("score full", rep["status"], "U", verdicts["U"]["verdict"], "F", verdicts["F"]["verdict"],
          "F CLEAN" if f_clean else "F not CLEAN", problems, flush=True)
    return EXIT_HOLD if problems else EXIT_OK


def score(out, phase):
    return score_p10(out) if phase == "p10" else score_full(out)
