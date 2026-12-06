"""W1 lapse confirming run: runner guard for a GitHub-hosted attempt (Wright, 2026-12-06). Takes no time step.

Same method as tools/native_v1_runtime_preflight.py (its cpu_model and inspect_openblas are reused unchanged); a W1
profile is added here instead of editing that tool. Per Big L's review (via Duet, 18:41 UTC):
  stage cpu      before any install, stdlib only: the CPU flags behind NumPy's AVX512_SKX target.
  stage runtime  in the pinned env: NumPy AVX512_SKX enabled, OpenBLAS core SkylakeX in BOTH numpy's and scipy's
                 library, one thread, OpenBLAS 0.3.30, Python/NumPy/SciPy versions, the thread variables and the
                 H1 pip-freeze sha. H1's full NumPy target list is logged, not required: the t = 0 bitwise check
                 (tools/w1_dryload_compare.py) judges.
Writes a JSON report and prints it. Exit 0 = match, 3 = hardware miss (a new runner may pass), 4 = environment
failure (a new runner would not help).
"""
import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from native_v1_runtime_preflight import cpu_model, inspect_openblas  # noqa: E402

# W1 profile. H1 values from research/w1_lapse_confirm/h1_profile.json (sha256 6ab91616...).
SKX_FLAGS = {"avx512f", "avx512cd", "avx512bw", "avx512dq", "avx512vl"}  # NumPy's AVX512_SKX group
OPENBLAS_CORE, OPENBLAS_VERSION = "SkylakeX", "0.3.30"
VERSIONS = {"python": "3.13.5", "numpy": "2.3.5", "scipy": "1.17.0"}
THREAD_ENV = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
              "OPENBLAS_CORETYPE": None, "NPY_DISABLE_CPU_FEATURES": None}
H1_PIP_FREEZE = ("d9e06c79508bccd79138f191ed8025583a5924b9e302831e09650e5dca8ff495", 7)
H1_NUMPY_TARGETS = ["AVX", "AVX2", "AVX512CD", "AVX512F", "AVX512_CLX", "AVX512_CNL", "AVX512_ICL", "AVX512_SKX",
                    "AVX512_SPR", "F16C", "FMA3", "POPCNT", "SSE41", "SSE42", "SSSE3"]
HARDWARE, ENVIRONMENT = 3, 4


def cpu_flags():
    line = next(l for l in Path("/proc/cpuinfo").read_text().splitlines() if l.startswith("flags"))
    return sorted(line.split(":", 1)[1].split())


def stage_cpu(report):
    flags = cpu_flags()
    report["cpu_flags"] = flags
    report["cpu_flags_sha256"] = hashlib.sha256(" ".join(flags).encode()).hexdigest()
    missing = sorted(SKX_FLAGS - set(flags))
    if missing:
        report["hardware_miss"].append(f"CPU flags missing for AVX512_SKX: {missing}")


def stage_runtime(report):
    import numpy as np
    import scipy
    import scipy.linalg  # noqa: F401  (maps SciPy's OpenBLAS)
    from numpy._core._multiarray_umath import __cpu_dispatch__, __cpu_features__
    targets = sorted(t for t in __cpu_dispatch__ if __cpu_features__.get(t))
    report["numpy_targets"] = targets
    report["numpy_targets_vs_h1"] = {"missing": sorted(set(H1_NUMPY_TARGETS) - set(targets)),
                                     "extra": sorted(set(targets) - set(H1_NUMPY_TARGETS))}
    if "AVX512_SKX" not in targets:
        report["hardware_miss"].append("NumPy AVX512_SKX target not enabled")
    mappings = Path("/proc/self/maps").read_text().splitlines()
    report["openblas"] = {}
    for package, suffix in (("numpy", "64_"), ("scipy", "")):
        lib = inspect_openblas(package, suffix, mappings)
        report["openblas"][package] = {k: lib[k] for k in ("core", "threads", "version", "sha256")}
        if lib["core"] != OPENBLAS_CORE:
            report["hardware_miss"].append(f"{package} OpenBLAS core {lib['core']} (need {OPENBLAS_CORE})")
        if lib["threads"] != 1:
            report["environment_failure"].append(f"{package} OpenBLAS threads {lib['threads']}")
        if lib["version"] != OPENBLAS_VERSION:
            report["environment_failure"].append(f"{package} OpenBLAS {lib['version']}")
    found = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}
    report["versions"] = found
    report["environment_failure"] += [f"{k} {found[k]} (need {v})" for k, v in VERSIONS.items() if found[k] != v]
    env = {k: os.environ.get(k) for k in THREAD_ENV}
    report["thread_env"] = env
    report["environment_failure"] += [f"{k}={env[k]!r} (need {v!r})" for k, v in THREAD_ENV.items() if env[k] != v]
    freeze = sorted(f"{d.metadata['Name'].lower()}=={d.version}" for d in importlib.metadata.distributions())
    sha = hashlib.sha256("\n".join(freeze).encode()).hexdigest()
    report["pip_freeze"] = {"sha256": sha, "count": len(freeze), "packages": freeze}
    if (sha, len(freeze)) != H1_PIP_FREEZE:
        report["environment_failure"].append(f"pip freeze {sha[:8]} ({len(freeze)}) != H1 d9e06c79 (7)")
    if not sys.flags.isolated:
        report["environment_failure"].append("run with python -I")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("cpu", "runtime"))
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    report = {"stage": args.stage, "cpu_model": cpu_model(), "cpu_count": os.cpu_count(),
              "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
              "hardware_miss": [], "environment_failure": []}
    try:
        stage_cpu(report) if args.stage == "cpu" else stage_runtime(report)
    except Exception as exc:  # an inspection that cannot run is an environment failure, never a match
        report["environment_failure"].append(f"inspection failed: {type(exc).__name__}: {exc}")
    code = ENVIRONMENT if report["environment_failure"] else HARDWARE if report["hardware_miss"] else 0
    report["result"] = {0: "match", HARDWARE: "hardware_miss", ENVIRONMENT: "environment_failure"}[code]
    args.out.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k not in ("cpu_flags",)}, indent=1), flush=True)
    sys.exit(code)


if __name__ == "__main__":
    main()
