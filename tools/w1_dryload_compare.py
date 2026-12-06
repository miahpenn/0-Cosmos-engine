"""W1 lapse confirming run: t = 0 bitwise check of a runner's dry load against the H1 records (Wright, 2026-12-06).

Compares every dryload-<arm>.json of a fresh zero-step dry load (research/w1_lapse_confirm/run.py dryload, harness
cb8dccb) with the H1 records in results/research/w1_lapse_confirm_h1_dryload_cb8dccb/ (H1 boot life 8b405c49,
2026-12-06 18:07 UTC). Takes no time step.

  numeric  t0_lapse, t0_vs_591_trace_C, R5_t0_cells_0_13: any difference is a hardware miss (exit 3), logged
           with every differing path and both values.
  identity trees, harness_sha256, import_closure_A, inputs_B, arm constants: any difference is a hard failure
           (exit 4).
  profile  the runner's refuse-to-start problems may name only HOST_ITEMS below (it is not H1); any other problem
           is a hard failure. The profile itself is logged, not compared.
Exit 0 = every arm bit for bit.
"""
import argparse
import json
import sys
from pathlib import Path

ARMS = ("A1n", "A2n", "B1n", "B2n", "A1o", "B1o", "B2o")
# t = 0 numbers (a difference here alone is a hardware miss). t0_setup_array_sha256 is compared once a harness
# commit records it (Big L's whole-t = 0-state item); the cb8dccb records do not hold it.
NUMERIC = ("t0_lapse", "t0_vs_591_trace_C", "R5_t0_cells_0_13", "t0_setup_array_sha256")
SKIP = ("profile", "refuse_to_start_problems", "clean")
# Profile items expected to differ on a host that is not H1. AMENDMENT-6 predeclares the final list.
HOST_ITEMS = ("hostname", "container_id", "boot_id", "cpu_model", "cpu_flags_sha256", "cpu_count", "os", "kernel",
              "numpy_avx512", "python_executable_sha256", "python_build")


def diff(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            diff(a.get(k), b.get(k), f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            diff(x, y, f"{path}[{i}]", out)
    elif a != b or type(a) is not type(b):
        out.append({"path": path, "h1": a, "runner": b})


def compare(h1_dir, run_dir):
    report = {"arms": {}, "hardware_miss": [], "hard_failure": []}
    for arm in ARMS:
        h1 = json.loads((h1_dir / f"dryload-{arm}.json").read_text())
        run = json.loads((run_dir / f"dryload-{arm}.json").read_text())
        numeric, identity = [], []
        for key in sorted(set(h1) | set(run)):
            if key in SKIP:
                continue
            diff(h1.get(key), run.get(key), f"/{key}", numeric if key in NUMERIC else identity)
        problems = [p for p in run.get("refuse_to_start_problems", [])
                    if p.split(":", 1)[0].strip() not in HOST_ITEMS]
        if h1.get("refuse_to_start_problems"):
            problems.append("the reference record itself has refuse-to-start problems")
        report["arms"][arm] = {"numeric_differences": numeric, "identity_differences": identity,
                               "non_host_problems": problems,
                               "host_problems": [p for p in run.get("refuse_to_start_problems", []) if p not in problems]}
        if numeric:
            report["hardware_miss"].append(f"{arm}: {len(numeric)} t = 0 values differ from H1")
        if identity or problems:
            report["hard_failure"].append(f"{arm}: {len(identity)} identity differences, {len(problems)} non-host problems")
    report["result"] = ("hard_failure" if report["hard_failure"] else
                        "hardware_miss" if report["hardware_miss"] else "bitwise_match")
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--h1", type=Path, required=True)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    report = compare(args.h1, args.run)
    args.out.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({"result": report["result"], "hardware_miss": report["hardware_miss"],
                      "hard_failure": report["hard_failure"]}, indent=1))
    for arm, r in report["arms"].items():
        for d in (r["numeric_differences"] + r["identity_differences"])[:20]:
            print(arm, d["path"], "H1", d["h1"], "runner", d["runner"])
    sys.exit({"bitwise_match": 0, "hardware_miss": 3, "hard_failure": 4}[report["result"]])


if __name__ == "__main__":
    main()
