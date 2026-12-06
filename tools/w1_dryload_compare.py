"""W1 lapse confirming run: check C, the t = 0 bitwise check of a runner's dry load against an H1 record (Wright,
2026-12-06; AMENDMENT-6 r4 s2a, proposed, not adopted).

Compares every dryload-<arm>.json of a fresh zero-step dry load (research/w1_lapse_confirm/run.py dryload, at the
harness commit the workflow names) with the H1 dry-load record of that same harness commit given as --h1 (the
workflow's CHECK_C_REF: r4 s6 step 4b, whose t = 0 numbers must first equal the 8b405c49 record bit for bit). An
H1 record of another harness commit fails on the identity items. Takes no time step.

  numeric  t0_lapse, t0_vs_591_trace_C, R5_t0_cells_0_13, t0_setup_array_sha256: any difference is a hardware
           miss (exit 3), logged with every differing path and both values.
  identity trees, harness_sha256, import_closure_A, inputs_B, arm constants: any difference is a hard failure
           (exit 4).
  profile  the runner's refuse-to-start problems may name only HOST_ITEMS below; any other problem is a hard
           failure. The profile itself is logged, not compared. A reference record with problems is refused.
  manifest the run's manifest.json must exist, name exactly the dry-load files compared (sha256) and be clean.
           Missing, unreadable or mismatched: hard failure. Not clean with every arm bit for bit: hard failure.
           Not clean beside a t = 0 number difference: left to the hardware miss.
Exit 0 = every arm bit for bit and a clean manifest; nothing here lets a failed manifest reach a time step.
"""
import argparse
import hashlib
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
    try:
        manifest = json.loads((run_dir / "manifest.json").read_text())
        named = manifest.get("dry_load_files", {})
        wrong = [a for a in ARMS
                 if named.get(a) != hashlib.sha256((run_dir / f"dryload-{a}.json").read_bytes()).hexdigest()]
        report["manifest"] = {"clean": manifest.get("clean"), "problems": manifest.get("problems"), "files_differ": wrong}
        if wrong:
            report["hard_failure"].append(f"manifest names other dry-load files for {wrong}")
        elif manifest.get("clean") is not True and not report["hardware_miss"]:
            report["hard_failure"].append(f"manifest not clean: {manifest.get('problems')}")
    except (OSError, ValueError, AttributeError) as e:
        report["manifest"] = None
        report["hard_failure"].append(f"manifest.json missing or unreadable ({e})")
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
