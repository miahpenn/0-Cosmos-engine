"""W1 lapse confirming run: phase 2 checks before any full arm (AMENDMENT-6 r3 sections 4 and 5; proposed, not
adopted). Reads records only; takes no time step. Wright, 2026-12-06.

  identity  A1o 10 steps and A1' 10 steps of this phase 2 job against phase 1's A1o run1 and A1' records: per-step
            H and M (cells 0-5) and the full state at t 0.015, bit for bit, with the harness's own P2' comparison
            (research/w1_lapse_confirm/gates.py p2_prime, imported unchanged from the harness tree). Exit 0 = equal,
            5 = different (stop and report; a result, nothing restarts).
  speed     the speed hold point: mean seconds per step over the two identity pieces, times 1.3 for four
            concurrent arms, projected on the section 4 schedule (the fourth CPU's 2194 x 3 = 6582 steps). Above
            300 min: exit 5 (stop before any full arm). Run with the gated interpreter and python -I.
"""
import argparse
import json
import sys
from pathlib import Path

PAIRS = (("A1o-p2-run1", "A1o-p2-idcheck"), ("A1n-p3", "A1n-p3-idcheck"))
FOURTH_CPU_STEPS = 3 * 2194          # A1', B1', B1o in turn
LONGEST_OTHER = 4388                 # A2', B2', B2o, one per CPU
CONCURRENCY_FACTOR, HOLD_MIN = 1.3, 300.0
STOP = 5


def record(d, name):
    data = json.loads((d / f"{name}.json").read_text())
    if not data.get("complete"):
        raise SystemExit(f"{d / name} is not complete")
    return data


def identity(harness, phase1, phase2, out):
    sys.path.insert(0, str(harness))
    import numpy as np
    from research.w1_lapse_confirm.gates import p2_prime

    def state(d, name):
        with np.load(d / f"{name}-t0.015.npz") as z:
            return {k: np.array(z[k]) for k in z.files}
    report = {}
    for ref, new in PAIRS:
        a, b = record(phase1, ref), record(phase2, new)
        report[f"{new} vs phase 1 {ref}"] = p2_prime({"per_step": a["per_step"], "state": state(phase1, ref)},
                                                     {"per_step": b["per_step"], "state": state(phase2, new)})
    ok = all(r["pass"] for r in report.values())
    report["verdict"] = "EQUAL" if ok else "DIFFERENT: stop and report; nothing restarts without his go"
    return report, 0 if ok else STOP


def speed(phase2, out):
    walls = {new: record(phase2, new)["step_wall"] for _, new in PAIRS}
    per_step = sum(walls.values()) / len(walls)
    minutes = {"fourth_cpu": FOURTH_CPU_STEPS * per_step * CONCURRENCY_FACTOR / 60,
               "longest_other": LONGEST_OTHER * per_step * CONCURRENCY_FACTOR / 60}
    projected = max(minutes.values())
    hold = projected > HOLD_MIN
    report = {"step_wall_s": walls, "mean_s_per_step": per_step, "factor": CONCURRENCY_FACTOR,
              "projected_min": minutes, "hold_point_min": HOLD_MIN,
              "verdict": "STOP before any full arm" if hold else "under the hold point"}
    return report, STOP if hold else 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("check", choices=("identity", "speed"))
    p.add_argument("--harness", type=Path)
    p.add_argument("--phase1", type=Path)
    p.add_argument("--phase2", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.check == "identity":
        report, code = identity(args.harness.resolve(), args.phase1, args.phase2, args.out)
    else:
        report, code = speed(args.phase2, args.out)
    args.out.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1), flush=True)
    sys.exit(code)


if __name__ == "__main__":
    main()
