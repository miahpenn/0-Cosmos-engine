"""Scoring for the W1 lapse confirming run. Reads records only; takes no time step.

Order (AMENDMENT-2 s6, PRERUN r7 s3): p2 (P2' and the G0 legacy hold point), then p3 (G0'), then full (G2, G3, G4
and diagnostics). If a step fails, nothing after it is read (R1, design s5).
"""
import json
from pathlib import Path

import numpy as np

from engine.v55_pirk_adapter import vendor_modules
from research.w1_fring_a6 import gates as a6gates
from research.w1_fring_a6 import run as a6run
from research.w1_lapse_confirm import gates
from research.w1_lapse_confirm.run import DR

STORED_591 = Path("results/research/w1_fring_a6/arms")


def load(out, name):
    data = json.loads((out / f"{name}.json").read_text())
    if not data.get("complete"):
        raise SystemExit(f"{name} is not complete")
    return data


def state(out, name, t):
    with np.load(out / f"{name}-t{t:g}.npz") as z:
        return {k: np.array(z[k]) for k in z.files}


def h0(save, key):
    return save["observe"][key][0]


def score_p2(out):
    run1, run2 = load(out, "A1o-p2-run1"), load(out, "A1o-p2-run2")
    p2 = gates.p2_prime({"per_step": run1["per_step"], "state": state(out, "A1o-p2-run1", 0.015)},
                        {"per_step": run2["per_step"], "state": state(out, "A1o-p2-run2", 0.015)})
    report = {"P2_prime": p2}
    if p2["pass"]:
        report["G0_legacy"] = gates.g0_legacy(h0(run1["saves"]["0.015"], "H_metric_9"))
        stored = json.loads((STORED_591 / "A1.json").read_text())["saves"]["0.015"]
        report["G0_legacy"]["stored_591_exact_diagnostic"] = h0(stored, "H_metric_9")
    return report


def score_probe(out):
    """AMENDMENT-5 s4: A1o 10 steps with the probe on (P2' run1) and off, same harness commit and container life.
    PASS = full final state (geometry, scalars, matter, clock t/tau/e_folds) and every per-step H/M bit for bit."""
    on, off = load(out, "A1o-p2-run1"), load(out, "A1o-p2-probeoff")
    same = {"probe_on_off": (on.get("probe"), off.get("probe")) == ("on", "off"),
            "manifest": on["manifest"] == off["manifest"],
            "boot_id": on["preflight"]["profile"]["boot_id"] == off["preflight"]["profile"]["boot_id"]}
    check = gates.p2_prime({"per_step": on["per_step"], "state": state(out, "A1o-p2-run1", 0.015)},
                           {"per_step": off["per_step"], "state": state(out, "A1o-p2-probeoff", 0.015)})
    ok = all(same.values()) and check["pass"]
    return {"probe_on_off": {**check, "same_setup": same, "verdict": "PASS" if ok else "FAIL",
                             "on_fail": "stop: nothing else runs until the difference is examined"}}


def score_p3(out):
    new, old = load(out, "A1n-p3"), load(out, "A1o-p2-run1")
    return {"G0_prime": gates.g0_prime(h0(new["saves"]["0.015"], "H_metric_9"),
                                       h0(old["saves"]["0.015"], "H_metric_9"))}


def ring_drift(arm):
    ref = arm["saves"]["0.015"]
    K_ref = ref["K_centre"][:8] + [ref["K_600"]]
    rows = [r["K"][:8] + [r["K_600"]] for r in arm["dense"]]
    return [r["t"] for r in arm["dense"]], gates.drift(rows, K_ref)


def order_3ii(out, coarse, fine, arms):
    grid = vendor_modules()[0].SphericalCellGrid(round(60/DR), 60.)
    readings = {}
    for t in gates.SAVES:
        key = f"{t:g}"
        ledger = a6run.pair_ledger(grid, state(out, f"{coarse}-full", t), state(out, f"{fine}-full", t))[9]
        oc, of = arms[coarse]["saves"][key]["observe"], arms[fine]["saves"][key]["observe"]
        readings[key] = gates.reading(oc["H_metric_9"][0] - of["H_metric_9"][0], float(ledger["write"][0]),
                                      float(ledger["increment_arithmetic"][0]),
                                      float(ledger["closure_magnitude"][0]), of["H_metric_9"][0])
    return readings


def stop_3iii(arm, fail_end):
    steps = [p for p in arm["per_step"] if p["t"] >= 0.015 - 1e-12]
    hmax = [max(abs(h) for h in p["H"]) for p in steps]
    finite = all(p["finite"] for p in arm["per_step"])
    return gates.instability(finite, gates.growth([p["t"] for p in steps], hmax), fail_end)


def score_full(out):
    names = ("A1n", "A2n", "B1n", "B2n", "B1o", "B2o")
    arms = {n: load(out, f"{n}-full") for n in names}
    report = {}
    # G2: centre K drift, new ring arms.
    t1, D1 = ring_drift(arms["A1n"])
    t2, D2 = ring_drift(arms["A2n"])
    report["G2"] = {**gates.g2(D1, D2), "dense_rows": {"A1n": len(D1), "A2n": len(D2)},
                    "D_A1n": list(zip(t1, D1.tolist())), "D_A2n": list(zip(t2, D2.tolist()))}
    # G3: Richardson E at every common time, A6 3(ii) at the four saves, 3(iii) per ring arm.
    a1, a2 = arms["A1n"]["per_step"], arms["A2n"]["per_step"]
    t, E = gates.richardson([p["t"] for p in a1], [p["H"][0] for p in a1],
                            [p["t"] for p in a2], [p["H"][0] for p in a2])
    readings = order_3ii(out, "A1n", "A2n", arms)
    fail_end = readings[f"{gates.SAVES[-1]:g}"]["reading"] == "fail"
    stops = {n: stop_3iii(arms[n], fail_end) for n in ("A1n", "A2n")}
    report["G3"] = {**gates.g3(t, E, {k: r["reading"] for k, r in readings.items()}, stops),
                    "3ii_detail": readings, "3iii_detail": stops}
    # G4: control arms against the fresh old rows, option (b). R2: Y_f beside Y. R5 beside the early saves.
    g4 = {}
    for new, old in (("B1n", "B1o"), ("B2n", "B2o")):
        for tt in gates.SAVES:
            key = f"{tt:g}"
            y_f = abs(h0(arms["B1o"]["saves"][key], "H_production") - h0(arms["B2o"]["saves"][key], "H_production"))
            v = gates.g4(tt, h0(arms[new]["saves"][key], "H_production"),
                         h0(arms[old]["saves"][key], "H_production"), Y_f=y_f)
            if tt in (0.015, 0.8235):
                v["R5_cells_0_13"] = {a: arms[a]["saves"][key]["R5_cells_0_13"] for a in (new, old)}
            g4[f"{new} vs {old} t {key}"] = v
    report["G4"] = g4
    # Diagnostics (not gated): A6 3(i), stage-level lapse residual, #591 comparisons (R4).
    diag = {}
    for n, arm in arms.items():
        rows = {}
        for key, s in arm["saves"].items():
            o, c = s["observe"], s["row"]
            rows[key] = {"3i_H": a6gates.relative_size(o["H_production"][:6],
                                                       [o["R_production"][:6], o["H_source"][:6],
                                                        o["H_kinematic"][:6]]),
                         "3i_M": a6gates.relative_size(c["M"][:6], [c["M_Aa"][:6], c["M_K"][:6],
                                                                    c["M_other_geometry"][:6], c["M_source"][:6]])}
        stage = [r["stage_max_abs_K_t_minus_kdot"] for r in arm["dense"] if r["stage_max_abs_K_t_minus_kdot"]]
        diag[n] = {"3i": rows, "stage_max_abs_K_t_minus_kdot": max(stage) if stage else None,
                   "step_wall_s": arm["step_wall"]}
    for n, stored in (("B1o", "B1"), ("B2o", "B2")):
        s591 = json.loads((STORED_591 / f"{stored}.json").read_text())["saves"]
        diag[n]["vs_stored_591_H_production_cell0"] = {
            k: {"fresh": h0(arms[n]["saves"][k], "H_production"), "stored": h0(s591[k], "H_production")}
            for k in s591}
    report["diagnostics"] = diag
    return report


def score(out, phase):
    report = {"p2": score_p2, "probe": score_probe, "p3": score_p3, "full": score_full}[phase](out)
    (out / f"score-{phase}.json").write_text(json.dumps(report, indent=1, allow_nan=False) + "\n")
    print(json.dumps(report, indent=1, allow_nan=False)[:4000], flush=True)
