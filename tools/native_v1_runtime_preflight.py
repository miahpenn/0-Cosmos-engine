"""Inspect the Native V1 replay runtime in the same process as the replay.

Call require_profile() before importing the engine. This constructs a runtime
report and exits with status 2 if the selected profile is unavailable.
"""

import argparse
import ctypes
import hashlib
import json
import os
import platform
from pathlib import Path


PROFILES = {
    "historical": ("SkylakeX", {"AVX512F", "AVX512CD"}),
    "avx2-control": ("Haswell", set()),
}
EXPECTED_VERSIONS = {"python": "3.13.5", "numpy": "2.3.5", "scipy": "1.17.0"}


def cpu_model():
    for line in Path("/proc/cpuinfo").read_text().splitlines():
        key, _, value = line.partition(":")
        if key.strip() == "model name":
            return value.strip()
    return None


def inspect_openblas(package, suffix, mappings):
    paths = {
        Path(line.split(maxsplit=5)[-1])
        for line in mappings
        if f"/{package}.libs/libscipy_openblas" in line
    }
    if len(paths) != 1:
        raise RuntimeError(f"expected one mapped OpenBLAS library, found {len(paths)}")
    path = paths.pop()
    library = ctypes.CDLL(str(path), mode=os.RTLD_NOLOAD | os.RTLD_NOW)

    def query(name, result_type):
        routine = getattr(library, f"scipy_openblas_get_{name}{suffix}")
        routine.argtypes = []
        routine.restype = result_type
        return routine()

    config = query("config", ctypes.c_char_p).decode()
    return {
        "core": query("corename", ctypes.c_char_p).decode(),
        "threads": query("num_threads", ctypes.c_int),
        "config": config,
        "version": config.split()[1],
        "path": str(path),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }


def inspect_runtime(profile):
    expected_core, expected_targets = PROFILES[profile]
    report = {
        "profile": profile,
        "python": platform.python_version(),
        "python_build": platform.python_build(),
        "platform": platform.platform(),
        "openblas": {},
        "environment": {
            key: os.environ.get(key)
            for key in (
                "NPY_DISABLE_CPU_FEATURES",
                "OPENBLAS_CORETYPE",
                "OPENBLAS_NUM_THREADS",
                "OMP_NUM_THREADS",
            )
        },
        "cpu_model": None,
        "numpy_avx512": None,
        "numpy_avx2": None,
        "issues": [],
    }
    issues = report["issues"]
    try:
        report["cpu_model"] = cpu_model()
        if not report["cpu_model"]:
            issues.append("CPU model unavailable")
        import numpy as np
        import scipy.linalg  # Load SciPy's OpenBLAS before inspecting mappings.
        from numpy._core._multiarray_umath import __cpu_dispatch__, __cpu_features__

        report["numpy"] = np.__version__
        report["scipy"] = scipy.__version__
        targets = {
            target for target in __cpu_dispatch__
            if target.startswith("AVX512") and __cpu_features__.get(target, False)
        }
        report["numpy_avx512"] = sorted(targets)
        report["numpy_avx2"] = bool(__cpu_features__.get("AVX2"))
        if not report["numpy_avx2"]:
            issues.append("NumPy AVX2 unavailable")
        if targets != expected_targets:
            issues.append(f"NumPy AVX-512 targets expected {sorted(expected_targets)}")
        mappings = Path("/proc/self/maps").read_text().splitlines()
    except (ImportError, OSError, AttributeError) as exc:
        issues.append(f"runtime inspection failed: {exc}")
    else:
        for package, suffix in (("numpy", "64_"), ("scipy", "")):
            try:
                library = inspect_openblas(package, suffix, mappings)
                report["openblas"][package] = library
                if library["core"] != expected_core:
                    issues.append(f"{package} OpenBLAS core expected {expected_core}")
                if library["threads"] != 1:
                    issues.append(f"{package} OpenBLAS expected one thread")
                if library["version"] != "0.3.30":
                    issues.append(f"{package} OpenBLAS version expected 0.3.30")
            except (OSError, AttributeError, RuntimeError, IndexError) as exc:
                issues.append(f"{package} OpenBLAS inspection failed: {exc}")

    for name, expected in EXPECTED_VERSIONS.items():
        if report.get(name) != expected:
            issues.append(f"{name} version expected {expected}")
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        if report["environment"][key] != "1":
            issues.append(f"{key} expected 1")
    report["status"] = "unsupported-runtime" if issues else "profile-matched"
    return report


def require_profile(profile, report_path=None):
    report = inspect_runtime(profile)
    serialized = json.dumps(report, indent=2, sort_keys=True)
    if report_path is not None:
        Path(report_path).write_text(serialized + "\n")
    print(serialized, flush=True)
    if report["issues"]:
        raise SystemExit(2)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=tuple(PROFILES))
    require_profile(parser.parse_args().profile)
