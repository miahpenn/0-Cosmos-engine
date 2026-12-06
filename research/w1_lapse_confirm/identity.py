"""Run identity for the W1 lapse confirming run: host H1, trees, import closure, inputs, t = 0 state.

Checks from the design (Drive 1Zp1Yxa45Hz14Hd4I_hdQIzqXratvYuFtbHAvLfxcvOE) as amended:
  AMENDMENT-2 s1   one host, one profile, one container life (refuse on any profile change)
  AMENDMENT-3 A    import closure: every engine/ and vendor/ module imported equals its 05c2a09 blob (vendor
                   d6052d6), except engine/cmc_gauge.py in new arms (blob 0462a874); no Native V1 module
  AMENDMENT-3 B    input identity by file sha256, plus #591's SHA256SUMS
  AMENDMENT-3 C    t = 0 state vs #591 origin-trace row 0: every field but alpha bit for bit
  AMENDMENT-4 s2   R5 uniformity at cells 0-13 (report only)
  AMENDMENT-4 s3   harness commit shows nothing under engine/ or vendor/ against c7a6e2a8; harness file sha256
                   checked at each arm start against the dry load's manifest
Nothing here takes a time step. Engine modules are imported only by the caller (run.py), after the import root
is set up.
"""
import ctypes
import hashlib
import importlib.metadata
import json
import os
import platform
import socket
import subprocess
import sys
from pathlib import Path

import numpy as np

NEW_ROWS = "c7a6e2a8f0e54bbf2b2638a6be8e89eeee4596f3"   # PR #620 head the dry load named (engine/vendor)
OLD_ROWS = "2489152858d444a34a72fcb66b75821fc5b9e084"   # main
SRC591 = "05c2a09aae5fc1224f110c055c0c5b4b3acf8b21"
VENDOR = "d6052d605673ce9d82cdc99b0df79855fa2ea215"
VENDOR_DIR = "vendor/bb-palatini-unified-r0"
NEW_GAUGE_BLOB = "0462a874b058d89a39c1c1b1d4dd7a58d72edd49"
OLD_GAUGE_BLOB = "c56c077e1fe339bb0699b79d71d407f26dcb3475"
EXPECTED_INPUTS = {
    "results/research/w1_static_slice/native_static.npz":
        "339652a2a7e1379b19812893e43bafcf9ab0211422f2b8685c951107b863a295",
    "results/research/w1_c9_static/input_checks/report.json":
        "92361f0808a3a808523366c1126d1364f4f0696542e249cc5dc57bf84d2711ee",
    "results/research/w1_fring_origin_trace/A-0.05.json":
        "b5c79e32046c5184524f78bfcf724519b34b3eaab1f3a9819d382d0a8cf4548f",
    "results/research/w1_fring_origin_trace/B-0.05.json":
        "f8b623d3999edef9de1cb249b3417d043abcdbe41bd04c79fb569b72595360d8",
}
SUMS591 = "results/research/w1_fring_a6/SHA256SUMS"
THREAD_ENV = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
              "OPENBLAS_CORETYPE": None, "NPY_DISABLE_CPU_FEATURES": None}
H1_RECORD = Path(__file__).with_name("h1_profile.json")
RUNNER_RECORD = Path(__file__).with_name("runner_host_record.json")   # AMENDMENT-6 r3 s1 (proposed)
STAGE1_FLAGS = ("avx2", "avx512bw", "avx512cd", "avx512dq", "avx512f", "avx512vl", "fma")


def git(*args, cwd):
    return subprocess.check_output(["git", *args], cwd=cwd, text=True).strip()


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------- host profile (AMENDMENT-2 s1)

def _openblas(package, suffix, mappings):
    paths = {Path(line.split(maxsplit=5)[-1]) for line in mappings if f"/{package}.libs/libscipy_openblas" in line}
    if len(paths) != 1:
        raise RuntimeError(f"expected one mapped {package} OpenBLAS library, found {len(paths)}")
    path = paths.pop()
    lib = ctypes.CDLL(str(path), mode=os.RTLD_NOLOAD | os.RTLD_NOW)

    def query(name, restype):
        fn = getattr(lib, f"scipy_openblas_get_{name}{suffix}")
        fn.argtypes, fn.restype = [], restype
        return fn()
    config = query("config", ctypes.c_char_p).decode()
    return {"core": query("corename", ctypes.c_char_p).decode(), "threads": query("num_threads", ctypes.c_int),
            "version": config.split()[1], "sha256": sha(path)}


def host_profile():
    """Everything AMENDMENT-2 s1 asks to be recorded and held fixed for every arm."""
    import scipy
    import scipy.linalg  # noqa: F401  (maps SciPy's OpenBLAS)
    from numpy._core._multiarray_umath import __cpu_dispatch__, __cpu_features__
    cpuinfo = Path("/proc/cpuinfo").read_text().splitlines()
    flags = sorted(next(l for l in cpuinfo if l.startswith("flags")).split(":", 1)[1].split())
    model = next(l for l in cpuinfo if l.split(":")[0].strip() == "model name").split(":", 1)[1].strip()
    os_release = dict(l.split("=", 1) for l in Path("/etc/os-release").read_text().splitlines() if "=" in l)
    freeze = sorted(f"{d.metadata['Name'].lower()}=={d.version}" for d in importlib.metadata.distributions())
    mappings = Path("/proc/self/maps").read_text().splitlines()
    return {
        "hostname": socket.gethostname(),
        "container_id": os.environ.get("CLAUDE_CODE_CONTAINER_ID"),
        "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
        "boot_time": next((int(l.split()[1]) for l in Path("/proc/stat").read_text().splitlines()
                           if l.startswith("btime ")), None),
        "runner_name": os.environ.get("RUNNER_NAME"),
        "runner_image": " ".join(filter(None, (os.environ.get("ImageOS"), os.environ.get("ImageVersion")))) or None,
        "cpu_model": model,
        "cpu_flags_sha256": hashlib.sha256(" ".join(flags).encode()).hexdigest(),
        "cpu_flags_stage1": sorted(f for f in STAGE1_FLAGS if f in flags),
        "cpu_count": os.cpu_count(),
        "os": os_release.get("PRETTY_NAME", "").strip('"'),
        "kernel": platform.release(),
        "glibc": "-".join(platform.libc_ver()),
        "python": platform.python_version(),
        "python_build": list(platform.python_build()),
        "python_executable_sha256": sha(Path(sys.executable).resolve()),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "numpy_avx512": sorted(t for t in __cpu_dispatch__ if t.startswith("AVX512") and __cpu_features__.get(t)),
        "openblas": {"numpy": _openblas("numpy", "64_", mappings), "scipy": _openblas("scipy", "", mappings)},
        "thread_env": {k: os.environ.get(k) for k in THREAD_ENV},
        "pip_freeze_sha256": hashlib.sha256("\n".join(freeze).encode()).hexdigest(),
        "pip_freeze_count": len(freeze),
    }


def profile_problems(profile):
    """Refuse-to-start under the runner host record (AMENDMENT-6 r3 s1, r4 s1a; H1 passes the same gate).

    Every item of the committed H1 record that is not on the record's allowed-to-differ list must equal H1's value
    (the record's copy is checked against h1_profile.json first). Items on that list are recorded, not compared,
    except for the record's rules: the stage 1 CPU flags present, at least 4 logical CPUs, NumPy targets including
    AVX512F, AVX512CD and AVX512_SKX, and an Ubuntu 24.04 OS. Thread variables must be as set."""
    h1 = json.loads(H1_RECORD.read_text())["profile"]
    record = json.loads(RUNNER_RECORD.read_text())
    rules, allowed, compared = record["rules"], set(record["allowed_to_differ"]), record["compared"]
    problems = []
    if hashlib.sha256(H1_RECORD.read_bytes()).hexdigest() != record["h1_profile_sha256"]:
        problems.append("h1_profile.json is not the record the runner host record was copied from")
    problems += [f"runner host record: {k} not H1's value" for k, v in compared.items() if h1.get(k) != v]
    problems += [f"runner host record: H1 item {k} is neither compared nor allowed to differ"
                 for k in h1 if k not in compared and k not in allowed]
    problems += [f"{k}: {profile.get(k)!r} != recorded {v!r}" for k, v in compared.items() if profile.get(k) != v]
    flags = profile.get("cpu_flags_stage1") or []
    if sorted(flags) != sorted(rules["cpu_flags_stage1"]):
        problems.append(f"cpu_flags_stage1: {flags!r} lacks {sorted(set(rules['cpu_flags_stage1']) - set(flags))}")
    if not isinstance(profile.get("cpu_count"), int) or profile["cpu_count"] < rules["cpu_count_min"]:
        problems.append(f"cpu_count: {profile.get('cpu_count')!r} < {rules['cpu_count_min']}")
    missing = sorted(set(rules["numpy_avx512_required"]) - set(profile.get("numpy_avx512") or []))
    if missing:
        problems.append(f"numpy_avx512: lacks {missing}")
    if not str(profile.get("os", "")).startswith(rules["os_prefix"]):
        problems.append(f"os: {profile.get('os')!r} is not {rules['os_prefix']}")
    problems += [f"{k}: {profile['thread_env'].get(k)!r} != {v!r}" for k, v in THREAD_ENV.items()
                 if profile["thread_env"].get(k) != v]
    return problems


# ---------------------------------------------------------------- trees and import root

def tree_problems(rows, harness_root, engine_tree):
    """The harness tree is a clean checkout of one commit; engine/vendor come from the arm's rows revision."""
    harness_root, engine_tree = Path(harness_root), Path(engine_tree)
    p = []
    harness = git("rev-parse", "HEAD", cwd=harness_root)
    if git("status", "--porcelain", "--untracked-files=no", cwd=harness_root):
        p.append("harness tree has local changes")
    diff = git("diff", "--name-status", NEW_ROWS, harness, "--", "engine", "vendor", cwd=harness_root)
    if diff:
        p.append(f"harness commit changes engine/ or vendor/ against {NEW_ROWS[:8]}: {diff}")
    engine_head = git("rev-parse", "HEAD", cwd=engine_tree)
    if git("status", "--porcelain", "--untracked-files=no", cwd=engine_tree):
        p.append("engine tree has local changes")
    if rows == "new":
        if engine_tree.resolve() != harness_root.resolve():
            p.append("new arms take engine/ and vendor/ from the harness tree itself")
    else:
        if engine_head != OLD_ROWS:
            p.append(f"old-rows engine tree HEAD {engine_head} is not main {OLD_ROWS}")
    vendor = git("rev-parse", "HEAD", cwd=engine_tree / VENDOR_DIR)
    gitlink = git("rev-parse", f"{engine_head}:{VENDOR_DIR}", cwd=engine_tree)
    if vendor != VENDOR or gitlink != VENDOR:
        p.append(f"vendor {vendor} / gitlink {gitlink} is not {VENDOR}")
    gauge = git("hash-object", "engine/cmc_gauge.py", cwd=engine_tree)
    if gauge != (NEW_GAUGE_BLOB if rows == "new" else OLD_GAUGE_BLOB):
        p.append(f"engine/cmc_gauge.py blob {gauge} is not the {rows}-rows blob")
    return p, {"harness_commit": harness, "engine_tree_head": engine_head, "vendor": vendor,
               "vendor_gitlink": gitlink, "cmc_gauge_blob": gauge,
               "harness_diff_vs_new_rows_engine_vendor": diff}


# ---------------------------------------------------------------- AMENDMENT-3 A: import closure

def import_closure(rows, harness_root, engine_tree):
    """engine/ and vendor/ modules in sys.modules, resolved to the engine tree, with blob checks."""
    harness_root, engine_tree = Path(harness_root).resolve(), Path(engine_tree).resolve()
    vendor_dir = engine_tree / VENDOR_DIR
    closure, research, problems = {}, {}, []
    for name, module in list(sys.modules.items()):
        f = getattr(module, "__file__", None)
        if not f or f.startswith("<"):
            continue
        path = Path(f).resolve()
        if name == "engine" or name.startswith("engine.") or path.is_relative_to(vendor_dir):
            if not path.is_relative_to(engine_tree):
                problems.append(f"{name} loaded from outside the engine tree: {path}")
                continue
            closure[path.relative_to(engine_tree).as_posix()] = git("hash-object", str(path), cwd=engine_tree)
        elif path.is_relative_to(harness_root):
            rel = path.relative_to(harness_root).as_posix()
            if rel.startswith("research/"):
                research[rel] = sha(path)
            elif rel.startswith(("engine/", "vendor/")):
                problems.append(f"{name} loaded from the harness tree's {rel}, not the engine tree")
    for rel, blob in sorted(closure.items()):
        if "native_v1" in rel:
            problems.append(f"Native V1 module imported: {rel}")
            continue
        if rel.startswith("vendor/"):
            ref = git("rev-parse", f"{VENDOR}:{rel.split('/', 2)[2]}", cwd=vendor_dir)
        elif rel == "engine/cmc_gauge.py" and rows == "new":
            ref = NEW_GAUGE_BLOB
        else:
            ref = git("rev-parse", f"{SRC591}:{rel}", cwd=engine_tree)
        if blob != ref:
            problems.append(f"{rel}: blob {blob} != expected {ref}")
    if "engine/cmc_gauge.py" not in closure:
        problems.append("engine/cmc_gauge.py not in the closure")
    return {"pass": not problems, "problems": problems, "modules": len(closure),
            "blobs": dict(sorted(closure.items()))}, dict(sorted(research.items()))


# ---------------------------------------------------------------- AMENDMENT-3 B: input identity

def input_identity(harness_root, digest):
    root = Path(harness_root)
    files = {p: {"sha256": sha(root / p), "expected": h} for p, h in EXPECTED_INPUTS.items()}
    sums = dict(reversed(line.split()) for line in (root / SUMS591).read_text().splitlines())
    bad = [n for n, h in sums.items() if sha(root / Path(SUMS591).parent / n) != h]
    ok = all(v["sha256"] == v["expected"] for v in files.values())
    digest_ok = digest == EXPECTED_INPUTS["results/research/w1_static_slice/native_static.npz"]
    return {"pass": bool(ok and digest_ok and not bad), "files": files, "origin_trace_DIGEST_matches": digest_ok,
            "sums_591": {"files": len(sums), "mismatches": bad}}


# ---------------------------------------------------------------- AMENDMENT-3 C and R5

def ulps(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    same = np.sign(x) == np.sign(y)
    return np.where(same, np.abs(x.view(np.int64) - y.view(np.int64)), 10**18)


def t0_check(row0_cells, trace_row0):
    cmp = {}
    for k, v in trace_row0["cells"].items():
        a, b = np.asarray(row0_cells[k], float), np.asarray(v, float)
        cmp[k] = {"bitwise": bool(np.array_equal(a, b)), "max_abs_diff": float(np.max(np.abs(a - b))),
                  "max_ulps": int(np.max(ulps(a, b)))}
    ok = all(c["bitwise"] for k, c in cmp.items() if k != "alpha")
    return {"pass": ok, "trace_t": trace_row0["t"], "non_bitwise": [k for k, c in cmp.items() if not c["bitwise"]],
            "alpha_vs_trace_diagnostic": cmp.get("alpha"), "per_field": cmp}


def uniformity(values, cells=14):
    x = np.asarray(values[:cells], float)
    return {"distinct": int(np.unique(x).size), "spread_ulps": int(np.max(ulps(x, np.full_like(x, x.min()))))}


def r5(geometry):
    return {k: uniformity(getattr(geometry, k)) for k in ("a", "b", "X", "alpha")}


# ---------------------------------------------------------------- AMENDMENT-4 s3: manifest

def manifest_problems(manifest, profile, trees, research_shas):
    """Each arm start: same harness commit, same harness file shas, same H1 profile as the dry load named."""
    p = []
    if manifest.get("clean") is not True:
        p.append("the dry-load manifest is not clean")
    if trees["harness_commit"] != manifest["harness_commit"]:
        p.append(f"harness commit {trees['harness_commit']} != dry load's {manifest['harness_commit']}")
    named = manifest["harness_sha256"]
    for rel in sorted(set(named) | set(research_shas)):
        if named.get(rel) != research_shas.get(rel):
            p.append(f"harness file {rel}: sha {research_shas.get(rel)} != dry load's {named.get(rel)}")
    for k, v in manifest["profile"].items():
        if profile.get(k) != v:
            p.append(f"profile {k} changed since the dry load: {profile.get(k)!r} != {v!r}")
    return p
