#!/usr/bin/env python3
"""A0 evidence-only capture driver (PROPOSED, r7 Amendment 2 plus the pre-freeze fixes from
Finch's and Dot's reviews of 2e2e22cb). BUILD ONLY: nothing here has run.

Commands (each needs its own go):
  dryload  INERT: no evolution and no engine code. Stages BOTH rulers together on the
           persistent project folder through the same recorder, seal and readback path,
           writes the runtime pin and a continuity token, and writes dryload_receipt.json.
           Jeremiah records the pin digest and the completion digests it prints.
  gate     the exact-runtime gate against a pin whose digest is passed in on its own.
  capture  one ruler (--onset 90 or 80) per command: pin digest, gate, input hashes, floor,
           then the evolution with copy-only hooks, then seal and readback, then the
           completion manifest. One attempt per ruler per dry load: no retry.
  stage    the Drive route: copy one ruler's completion manifest and listed files to a local
           upload folder, re-hash every copy and run verify-bundle on it. Uploads nothing.

Whole-command budget: one timer covers every phase of a command (pin digest, gate, hashing,
evolution, seal, readback, sums). If it runs out the result is INCOMPLETE: INCOMPLETE.json is
written, no completion manifest is written, exit code 3, and the ruler's attempt is used up.
The timer stays armed until the completion manifest (or the dry-load receipt) is published; a
failure after publication renames it to *.REJECTED.json, so no accepted receipt remains.
A folder without completion_manifest.json is INCOMPLETE whatever else it holds.

Records per ruler (little-endian float64, C order, NPY v1, first axis = tick or step), with
shapes and ranges from contract_records.json:
  trajectory  [4003, 4, 2400]  S, D, P_S, P_D at boundaries 9999..14001
  q3_cache    [4001, 2, 802]   actual force caches a, b at boundaries 10000..14000, cells 0..801
  q3_drift    [4000, 2, 802]   actual drift velocities after both first half-kicks, steps 10000..13999
  r.npy, sig.npy               the actual runtime grid and sponge sigma (full grid)
The S and D halo at cell 802 is in the trajectory.

Storage: the records are built in a local scratch folder (memory-mapped, outside the project
folder), sealed into chunks written straight to the persistent ruler folder under
/mnt/project-files, and read back from there against the local original. The persistent
ruler folder alone holds the complete record set.
"""
import argparse
import hashlib
import json
import os
import platform
import secrets
import shutil
import signal
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import readback_verify as rv  # noqa: E402

with open(os.path.abspath(__file__), "rb") as _f:
    DRIVER_SHA256 = hashlib.sha256(_f.read()).hexdigest()   # the bytes this process imported

# ---- pinned inputs (r7 section 4, r7 Amendment 2) ----
CAPTURE_SOURCE = os.path.join(HERE, "effective_capture.py")
CAPTURE_SOURCE_SHA256 = "72cc3ead99ab1ec3878afe701524b85a22cdd452ec18d4a14f780495424eb767"
CONTRACT_PATH = os.path.join(HERE, "contract_records.json")
CONTRACT_SHA256 = "82752926f84da6769679691f765d636c510a680cc88130f1aa12185f51087233"
NPZ_SHA256 = "f3675f7111507a530b78694979d5c37f6ef57cfb7dfaec46270cab6d9a43cf95"
T0_SHA256 = {
    "t0_s": "11627232e53f5d538efb7b8bf9e7ac1b85d5e9b525678987b1f39f73ba6c4a0d",
    "t0_d": "61746e2c49880b9efc84ff4fe45093dd0bde23736fec8379152d6d190d85c182",
    "t0_ps": "e2e8aa5d4db535d411364729dfaf4af8f449938b4f0fad6dfcf9421ea69dcdc0",
    "t0_pd": "0b8d79ea941c83933dcd0f0c130d955457dca40e63078ea34832700e3d98956e",
}
Q3A_GATE = os.path.join(os.path.dirname(os.path.dirname(HERE)), "q3a_dry_control", "gate.py")
Q3A_GATE_SHA256 = "0a653d1a3a74be2f3af13a789bea0b62f1d5856fb456f0461c8a8974b86de811"
Q3A_SPEC_SHA256 = "a12da5e20afc912fd5dfa4c2d6237d9a1aefd62a77e6ee6c98a62744f680f0c1"

DR, DT, W = .05, .025, 1.8995
T_END = 350.025                    # owner choice; n = round(T/dt) = 14001
RMAX = 120.0
ONSETS = (90.0, 80.0)              # baseline and second ruler (APPROVED)
N_CELLS = 2400
N_STEPS = 14001
TICK0, TICK1 = 9999, 14001         # trajectory boundaries, inclusive
CACHE0, CACHE1 = 10000, 14000      # Q3a caches, inclusive
DRIFT0, DRIFT1 = 10000, 13999      # Q3a drift steps, inclusive
Q3_CELLS = 802                     # cells 0..801
SIGMA_ZERO_THROUGH = 817           # Q5 J800 aperture + halo

# ---- PROPOSED procedure values (pre-freeze fixes) ----
PROJECT_ROOT = "/mnt/project-files"        # persistent outputs must resolve inside this tree
DEST_DIR = "a0-capture-r7"                  # named destination: PROJECT_ROOT/DEST_DIR/<kind>-<label>
DRIVE_FOLDER = "A0 capture r7 2026-12-12"   # PROPOSED Drive folder; mirrors DEST_DIR's sub-folders
REJECTED_NAME = "completion_manifest.REJECTED.json"
COMMAND_BUDGET_S = 570.0                    # whole command, inside a 600 s foreground limit
TWO_RULER_FLOOR = 3_000_000_000             # free bytes required on each of out and scratch
THREAD_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
TOKEN_NAME = ".a0_continuity_token"
INCOMPLETE_NAME = "INCOMPLETE.json"
COMPLETION_NAME = rv.COMPLETION_NAME
EXIT_STOP, EXIT_INCOMPLETE = 2, 3


def sha256_file(p):
    return rv.sha256_file(p)


def _load_contract():
    with open(CONTRACT_PATH, "rb") as f:
        raw = f.read()
    if hashlib.sha256(raw).hexdigest() != CONTRACT_SHA256:
        raise SystemExit("STOP: contract_records.json hash mismatch")
    c = json.loads(raw)
    r = c["records"]
    want = {"trajectory": ([TICK1 - TICK0 + 1, 4, N_CELLS], TICK0, TICK1),
            "q3_cache": ([CACHE1 - CACHE0 + 1, 2, Q3_CELLS], CACHE0, CACHE1),
            "q3_drift": ([DRIFT1 - DRIFT0 + 1, 2, Q3_CELLS], DRIFT0, DRIFT1)}
    for k, (shape, t0, t1) in want.items():
        if (r[k]["shape"], r[k]["tick_start"], r[k]["tick_end"]) != (shape, t0, t1):
            raise SystemExit("STOP: driver constants differ from the contract for %s" % k)
    if c["rows_per_chunk"] != 64 or N_STEPS != int(round(T_END / DT)) or N_STEPS != TICK1:
        raise SystemExit("STOP: contract rows or step count inconsistent")
    return c


CONTRACT = _load_contract()


def ranges(contract):
    r = contract["records"]
    return dict(tick0=r["trajectory"]["tick_start"], tick1=r["trajectory"]["tick_end"],
                cache0=r["q3_cache"]["tick_start"], cache1=r["q3_cache"]["tick_end"],
                drift0=r["q3_drift"]["tick_start"], drift1=r["q3_drift"]["tick_end"],
                cells=r["trajectory"]["shape"][2], q3_cells=r["q3_cache"]["shape"][2])


def record_bytes(contract):
    """Bytes of one ruler's three records (payload plus a 128-byte header each)."""
    total = 0
    for r in contract["records"].values():
        n = 8
        for s in r["shape"]:
            n *= s
        total += n + 128
    return total


def ghost_constants():
    k = 2 / DR * np.arcsin(DR / 2 * np.sqrt((2 / DT * np.sin(W * DT)) ** 2 - 2))
    return {"cos_phase": np.cos(k * DR), "sin_phase": np.sin(k * DR),
            "omega_v": np.sin(2 * W * DT) / DT, "k": k}


# ---- whole-command budget ----
class CommandTimeout(BaseException):
    """Not an Exception subclass, so no `except Exception` in any callee can swallow it."""


class Budget:
    def __init__(self, seconds):
        self.seconds = float(seconds)
        self.start = time.monotonic()
        self.armed = False

    def elapsed(self):
        return time.monotonic() - self.start

    def remaining(self):
        return self.seconds - self.elapsed()

    def _fire(self, *_):
        raise CommandTimeout("whole-command budget of %.0f s passed" % self.seconds)

    def arm(self):
        signal.signal(signal.SIGALRM, self._fire)
        signal.setitimer(signal.ITIMER_REAL, max(self.remaining(), 1e-3))
        self.armed = True

    def disarm(self):
        if self.armed:
            signal.setitimer(signal.ITIMER_REAL, 0)
            self.armed = False

    def check(self, where=""):
        if self.remaining() <= 0:
            raise CommandTimeout("whole-command budget of %.0f s passed%s"
                                 % (self.seconds, " at " + where if where else ""))


# ---- paths ----
def _inside(path, root):
    p, r = os.path.realpath(path), os.path.realpath(root)
    return p == r or p.startswith(r + os.sep)


def check_paths(out, scratch, kind):
    dest = os.path.join(PROJECT_ROOT, DEST_DIR)
    if not _inside(out, PROJECT_ROOT):
        raise SystemExit("STOP: --out %s is outside %s" % (out, PROJECT_ROOT))
    if os.path.dirname(os.path.realpath(out)) != os.path.realpath(dest) or \
            not os.path.basename(os.path.normpath(out)).startswith(kind + "-"):
        raise SystemExit("STOP: --out must be %s/%s-<label>" % (dest, kind))
    if _inside(scratch, PROJECT_ROOT):
        raise SystemExit("STOP: --scratch must be local disk, outside %s" % PROJECT_ROOT)


def _existing_parent(p):
    p = os.path.abspath(p)
    while not os.path.exists(p):
        p = os.path.dirname(p)
    return p


def free_report(out, scratch):
    rep = {"out_free": shutil.disk_usage(_existing_parent(out)).free,
           "scratch_free": shutil.disk_usage(_existing_parent(scratch)).free,
           "floor_each": TWO_RULER_FLOOR, "two_ruler_record_bytes": 2 * record_bytes(CONTRACT)}
    rep["ok"] = rep["out_free"] >= TWO_RULER_FLOOR and rep["scratch_free"] >= TWO_RULER_FLOOR
    return rep


# ---- host record, pin, gate ----
def load_q3a_gate():
    """Reuse the Q3a checks (rounding, subnormal, x**3) from the hash-pinned Q3a gate."""
    gdir = os.path.dirname(Q3A_GATE)
    if sha256_file(Q3A_GATE) != Q3A_GATE_SHA256 or \
            sha256_file(os.path.join(gdir, "spec.py")) != Q3A_SPEC_SHA256:
        raise SystemExit("STOP: Q3a gate.py or spec.py hash mismatch")
    import importlib.util
    spec = importlib.util.spec_from_file_location("q3a_gate", Q3A_GATE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def numpy_dispatch():
    """NumPy's SIMD baseline, dispatch targets and the features enabled on this host, and the
    BLAS build line, where NumPy exposes them."""
    out = {}
    try:
        m = np._core._multiarray_umath
        out["baseline"] = list(m.__cpu_baseline__)
        out["dispatch"] = list(m.__cpu_dispatch__)
        out["enabled"] = sorted(k for k, v in m.__cpu_features__.items() if v)
    except AttributeError as e:
        out["error"] = "not exposed: %s" % e
    try:
        blas = np.show_config(mode="dicts")["Build Dependencies"]["blas"]
        out["blas"] = {k: blas.get(k) for k in ("name", "version", "openblas configuration")}
    except Exception as e:                         # noqa: BLE001  (report, never fail here)
        out["blas"] = {"error": str(e)}
    return out


def host_record(g=None):
    g = g or load_q3a_gate()
    model, flags = g.cpu()
    gc = ghost_constants()
    return {
        "cpu_model": model, "cpu_flags_sha256": hashlib.sha256(" ".join(flags).encode()).hexdigest(),
        "cpu_flags_required_present": all(f in flags for f in ("fma", "avx2", "avx512f")),
        "logical_cpus": os.cpu_count(), "glibc": platform.libc_ver()[1], "kernel": platform.release(),
        "python": sys.version.split()[0], "numpy": np.__version__, "numpy_dispatch": numpy_dispatch(),
        "threads": {k: os.environ.get(k) for k in THREAD_ENV},
        "ghost_constants_hex": {k: float(v).hex() for k, v in gc.items()},
    }


RUNTIME_KEYS = ("cpu_model", "cpu_flags_sha256", "logical_cpus", "glibc", "python", "numpy",
                "numpy_dispatch", "ghost_constants_hex")


def boot_id():
    try:
        with open("/proc/sys/kernel/random/boot_id") as f:
            return f.read().strip()
    except OSError:
        return None


def code_record():
    return {"driver": DRIVER_SHA256, "readback_verify": sha256_file(rv.__file__),
            "capture_source": sha256_file(CAPTURE_SOURCE), "contract": sha256_file(CONTRACT_PATH),
            "q3a_gate": sha256_file(Q3A_GATE),
            "q3a_spec": sha256_file(os.path.join(os.path.dirname(Q3A_GATE), "spec.py"))}


def make_pin(token_path, token_sha):
    host = host_record()
    return {"schema": "a0-runtime-pin/1",
            "runtime": {k: host[k] for k in RUNTIME_KEYS},
            "continuity": {"boot_id": boot_id(), "hostname": platform.node(),
                           "token_path": os.path.abspath(token_path), "token_sha256": token_sha},
            "code": code_record()}


def read_pin(pin_path, expect_sha):
    """Read the pin once; its digest must equal the independently recorded dry-load digest."""
    with open(pin_path, "rb") as f:
        raw = f.read()
    got = hashlib.sha256(raw).hexdigest()
    if got != expect_sha.lower():
        raise SystemExit("STOP: pin digest %s is not the recorded dry-load digest %s" % (got, expect_sha))
    pin = json.loads(raw)
    if pin.get("schema") != "a0-runtime-pin/1":
        raise SystemExit("STOP: pin schema %r" % pin.get("schema"))
    return pin, got


def runtime_gate(pin):
    """Three separate verdicts: runtime equal (CPU, libraries, dispatch, constants), same
    container (boot id, host name, local token), and same code (driver, verifier, source,
    contract, Q3a gate). Plus the Q3a numeric checks and single threading."""
    g = load_q3a_gate()
    host = host_record(g)
    pr = pin["runtime"]
    runtime_mism = {k: (host[k], pr.get(k)) for k in RUNTIME_KEYS if host[k] != pr.get(k)}
    pc = pin["continuity"]
    tok = pc.get("token_path")
    tok_sha = sha256_file(tok) if tok and os.path.isfile(tok) else None
    continuity = {"boot_id_same": boot_id() == pc.get("boot_id") and boot_id() is not None,
                  "hostname_same": platform.node() == pc.get("hostname"),
                  "token_same": tok_sha is not None and tok_sha == pc.get("token_sha256")}
    code_now = code_record()
    code_mism = {k: (code_now[k], pin["code"].get(k)) for k in code_now if code_now[k] != pin["code"].get(k)}
    threads_ok = all(v == "1" for v in host["threads"].values())
    rnd, sub, pw = g.rounding_checks(), g.subnormal_checks(), g.pow_checks()
    numeric_ok = (host["cpu_flags_required_present"] and all(rnd.values()) and all(sub.values())
                  and pw["within_limit"] and pw["dr_squared_correctly_rounded"])
    verdicts = {"runtime_equal": not runtime_mism, "same_container": all(continuity.values()),
                "same_code": not code_mism, "threads_ok": threads_ok, "numeric_ok": bool(numeric_ok)}
    return {"pass": all(verdicts.values()), "verdicts": verdicts, "host": host,
            "runtime_mismatches": runtime_mism, "continuity": continuity, "code_mismatches": code_mism,
            "rounding": rnd, "subnormal": sub, "pow_max_ulp_err": pw["max_ulp_err"]}


# ---- recorder: copy-only hooks ----
class CaptureStop(RuntimeError):
    pass


class Recorder:
    """Copies retained rows into preallocated NPY files. Never writes to the live arrays."""

    def __init__(self, out, n_steps, tick0=TICK0, tick1=TICK1, cache0=CACHE0, cache1=CACHE1,
                 drift0=DRIFT0, drift1=DRIFT1, cells=N_CELLS, q3_cells=Q3_CELLS,
                 sigma_zero_through=SIGMA_ZERO_THROUGH, clock=None):
        self.out, self.n = out, n_steps
        self.t0, self.t1, self.c0, self.c1, self.d0, self.d1 = tick0, tick1, cache0, cache1, drift0, drift1
        self.cells, self.q3, self.szt = cells, q3_cells, sigma_zero_through
        if not (0 <= tick0 < cache0 and cache1 < tick1 <= n_steps and drift0 >= cache0 and drift1 < cache1):
            raise ValueError("inconsistent capture ranges")
        os.makedirs(out, exist_ok=True)
        mm = np.lib.format.open_memmap
        self.paths = {k: os.path.join(out, k + ".npy") for k in ("trajectory", "q3_cache", "q3_drift")}
        for p in self.paths.values():
            if os.path.exists(p):
                raise ValueError("refusing to overwrite %s" % p)
        self.traj = mm(self.paths["trajectory"], "w+", "<f8", (tick1 - tick0 + 1, 4, cells), version=(1, 0))
        self.cache = mm(self.paths["q3_cache"], "w+", "<f8", (cache1 - cache0 + 1, 2, q3_cells), version=(1, 0))
        self.drift = mm(self.paths["q3_drift"], "w+", "<f8", (drift1 - drift0 + 1, 2, q3_cells), version=(1, 0))
        self.next_boundary, self.next_drift = 0, 0
        self.setup_done = False
        self.row_sha = []
        self.start = time.monotonic()
        self.clock = clock or (lambda where="": None)

    def setup(self, r, sig):
        if self.setup_done:
            raise CaptureStop("capture_setup called twice")
        self.setup_done = True
        self.r, self.sig = np.array(r, dtype="<f8", copy=True), np.array(sig, dtype="<f8", copy=True)
        if self.r.shape != (self.cells,) or self.sig.shape != (self.cells,):
            raise CaptureStop("runtime grid shape %r, declared (%d,)" % (self.r.shape, self.cells))

    def boundary(self, i, s, d, ps, pd, a, b):
        if not self.setup_done:
            raise CaptureStop("boundary before setup")
        if i != self.next_boundary:
            raise CaptureStop("boundary %r, expected %r (missing or duplicate)" % (i, self.next_boundary))
        if i != self.next_drift:
            raise CaptureStop("boundary %r arrived before drift %r" % (i, self.next_drift))
        self.next_boundary += 1
        if self.t0 <= i <= self.t1:
            k = i - self.t0
            row = self.traj[k]
            row[0], row[1], row[2], row[3] = s, d, ps, pd          # copies into the record
            self.row_sha.append(hashlib.sha256(np.ascontiguousarray(row).tobytes()).hexdigest())
        if self.c0 <= i <= self.c1:
            k = i - self.c0
            self.cache[k, 0], self.cache[k, 1] = a[:self.q3], b[:self.q3]
        if i % 64 == 0:
            self.clock("boundary %d" % i)

    def drift_step(self, i, ps, pd):
        if i != self.next_drift or i != self.next_boundary - 1:
            raise CaptureStop("drift %r, expected %r after boundary %r" % (i, self.next_drift, self.next_boundary - 1))
        if i >= self.n:
            raise CaptureStop("drift %r at or past the last boundary %r: extra step" % (i, self.n))
        self.next_drift += 1
        if self.d0 <= i <= self.d1:
            k = i - self.d0
            self.drift[k, 0], self.drift[k, 1] = ps[:self.q3], pd[:self.q3]

    def finish(self):
        """Check completeness: boundaries 0..n exactly once, steps 0..n-1 exactly once."""
        if self.next_boundary != self.n + 1:
            raise CaptureStop("last boundary %r, expected %r" % (self.next_boundary - 1, self.n))
        if self.next_drift != self.n:
            raise CaptureStop("%r steps taken, expected exactly %r" % (self.next_drift, self.n))
        for m in (self.traj, self.cache, self.drift):
            m.flush()
        info = {"boundaries": self.next_boundary, "steps": self.next_drift,
                "last_boundary": self.next_boundary - 1, "trajectory_rows": len(self.row_sha),
                "row_sha256_list_sha256": hashlib.sha256("\n".join(self.row_sha).encode()).hexdigest(),
                "evolution_seconds": time.monotonic() - self.start}
        del self.traj, self.cache, self.drift
        np.save(os.path.join(self.out, "r.npy"), self.r)
        np.save(os.path.join(self.out, "sig.npy"), self.sig)
        nz = np.nonzero(self.sig)[0]
        info["sigma_first_nonzero_cell"] = int(nz[0]) if nz.size else None
        info["sigma_zero_through_cell"] = self.szt
        info["sigma_zero_through_ok"] = bool(np.all(self.sig[:self.szt + 1] == 0.0))
        info["grid_matches_affine"] = bool(np.array_equal(self.r, (np.arange(self.cells) + 0.5) * DR))
        with open(os.path.join(self.out, "tick_row_sha256.txt"), "w") as f:
            for t, h in zip(range(self.t0, self.t1 + 1), self.row_sha):
                f.write("%d %s\n" % (t, h))
        return info


# ---- seal, readback, small files, sums, completion ----
SMALL_FILES = ("r.npy", "sig.npy", "tick_row_sha256.txt")


def _call(argv):
    import io
    from contextlib import redirect_stdout
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = rv.main(argv)
    return code, json.loads(buf.getvalue().strip().splitlines()[-1])


def seal_and_verify(local_dir, chunks_dir, contract, clock=None):
    """Seal each local record into chunks in chunks_dir, then read the chunks back from there
    with the contract's shape, tick range and rows, and against the local original."""
    clock = clock or (lambda where="": None)
    rows = contract["rows_per_chunk"]
    results = {}
    for name, c in contract["records"].items():
        rec = os.path.join(local_dir, name + ".npy")
        shape = ",".join(map(str, c["shape"]))
        t = time.monotonic()
        code, seal = _call(["seal", rec, "--dest", chunks_dir, "--tick-start", str(c["tick_start"]),
                            "--rows", str(rows), "--shape", shape, "--name", name])
        if code != 0:
            raise CaptureStop("seal failed for %s: %s" % (name, seal))
        t_seal = time.monotonic() - t
        clock("sealed " + name)
        t = time.monotonic()
        code, ver = _call(["verify", "--dest", chunks_dir, "--manifest", seal["manifest"],
                           "--expect-manifest-sha256", seal["manifest_sha256"], "--shape", shape,
                           "--tick-start", str(c["tick_start"]), "--tick-end", str(c["tick_end"]),
                           "--rows", str(rows), "--original", rec])
        if code != 0:
            raise CaptureStop("readback failed for %s: %s" % (name, ver))
        results[name] = {"seal": seal, "verify": ver, "seal_seconds": t_seal,
                         "verify_seconds": time.monotonic() - t}
        clock("verified " + name)
    return results


def publish_small(local_dir, ruler_dir):
    """Copy the small runtime files to the persistent ruler folder and check each copy."""
    shas = {}
    for fn in SMALL_FILES:
        src, dst = os.path.join(local_dir, fn), os.path.join(ruler_dir, fn)
        if os.path.exists(dst):
            raise CaptureStop("refusing to overwrite %s" % dst)
        shutil.copyfile(src, dst)
        a, b = sha256_file(src), sha256_file(dst)
        if a != b:
            raise CaptureStop("copy of %s does not match" % fn)
        shas[fn] = a
    return shas


def _listing(folder, skip=(COMPLETION_NAME, INCOMPLETE_NAME, "SHA256SUMS")):
    out = []
    for root, _, files in os.walk(folder):
        for fn in files:
            p = os.path.join(root, fn)
            rel = os.path.relpath(p, folder).replace(os.sep, "/")
            if rel in skip or fn.startswith(".completion"):
                continue
            out.append({"path": rel, "bytes": os.path.getsize(p), "sha256": sha256_file(p)})
    return sorted(out, key=lambda e: e["path"])


def write_sums(folder):
    lines = ["%s  %s" % (e["sha256"], e["path"]) for e in _listing(folder)]
    with open(os.path.join(folder, "SHA256SUMS"), "x") as f:
        f.write("\n".join(lines) + "\n")
    return sha256_file(os.path.join(folder, "SHA256SUMS"))


def write_completion(ruler_dir, seal_results, meta, clock=None):
    """The completion receipt, written last and atomically. Lists every other file in the
    ruler folder (SHA256SUMS included) with its size and sha256, and each record's manifest."""
    files = _listing(ruler_dir, skip=(COMPLETION_NAME, INCOMPLETE_NAME, REJECTED_NAME))
    cm = {"schema": rv.COMPLETION_SCHEMA, **meta, "files": files,
          "records": {k: {"manifest": "chunks/" + v["seal"]["manifest"],
                          "manifest_sha256": v["seal"]["manifest_sha256"],
                          "whole_sha256": v["seal"]["whole_sha256"]} for k, v in seal_results.items()}}
    b = (json.dumps(cm, indent=1, sort_keys=True) + "\n").encode()
    tmp = os.path.join(ruler_dir, ".completion.tmp")
    with open(tmp, "xb") as f:
        f.write(b)
    final = os.path.join(ruler_dir, COMPLETION_NAME)
    if os.path.exists(final):
        raise CaptureStop("completion manifest already exists")
    if clock is not None:
        clock("publish completion")
    os.replace(tmp, final)
    return hashlib.sha256(b).hexdigest()


def reject_completion(folder):
    """After a failure that may have come after publication: no accepted receipt remains."""
    for name in (COMPLETION_NAME, ".completion.tmp"):
        p = os.path.join(folder, name)
        if os.path.exists(p):
            os.replace(p, os.path.join(folder, REJECTED_NAME if name == COMPLETION_NAME
                                       else ".completion.tmp.REJECTED"))


def write_incomplete(folder, reason, elapsed):
    try:
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, INCOMPLETE_NAME), "w") as f:
            json.dump({"result": "INCOMPLETE", "reason": reason, "elapsed_seconds": elapsed,
                       "retry": "none: this ruler's attempt is used"}, f, indent=1, sort_keys=True)
    except OSError:
        pass


def fill_ruler(local_dir, ruler_dir, n, contract, clock, sigma=None, evolve=None):
    """Shared by dryload and capture: record into local_dir, then seal into ruler_dir."""
    os.makedirs(ruler_dir)
    rec = Recorder(local_dir, n, clock=clock, **ranges(contract))
    if evolve is None:                       # INERT pattern, same call order as the source
        cells = ranges(contract)["cells"]
        rec.setup((np.arange(cells) + 0.5) * DR, np.zeros(cells) if sigma is None else sigma)
        pat = np.arange(cells, dtype="<f8")
        for i in range(n + 1):
            v = pat + i
            rec.boundary(i, v, -v, v * 0.5, -v * 0.5, v * 0.25, -v * 0.25)
            if i == n:
                break
            rec.drift_step(i, pat - i, pat + i)
    else:
        evolve(rec)
    info = rec.finish()
    clock("finish")
    small = publish_small(local_dir, ruler_dir)
    res = seal_and_verify(local_dir, os.path.join(ruler_dir, "chunks"), contract, clock)
    return info, small, res


def _summary(res):
    return {k: {"manifest_sha256": v["seal"]["manifest_sha256"], "whole_sha256": v["seal"]["whole_sha256"],
                "header_len": v["seal"]["header_len"], "chunks": v["seal"]["chunks"],
                "readback": v["verify"]["result"], "seal_seconds": v["seal_seconds"],
                "verify_seconds": v["verify_seconds"]} for k, v in res.items()}


def _write_json_x(path, obj):
    with open(path, "x") as f:
        json.dump(obj, f, indent=1, sort_keys=True)


# ---- commands ----
def cmd_dryload(a, budget):
    """INERT. No evolution and no engine code. Both rulers, together, on the persistent path."""
    check_paths(a.out, a.scratch, "dryload")
    free0 = free_report(a.out, a.scratch)
    if not free0["ok"]:
        print(json.dumps({"command": "dryload", "result": "STOP", "free": free0}, sort_keys=True))
        return EXIT_STOP
    os.makedirs(a.out)
    os.makedirs(a.scratch)
    token = secrets.token_hex(32)
    token_path = os.path.join(a.scratch, TOKEN_NAME)
    with open(token_path, "x") as f:
        f.write(token + "\n")
    pin_path = os.path.join(a.out, "runtime_pin.json")
    _write_json_x(pin_path, make_pin(token_path, sha256_file(token_path)))
    pin_sha = sha256_file(pin_path)
    pin, _ = read_pin(pin_path, pin_sha)
    gate = runtime_gate(pin)
    if not gate["pass"]:                     # explicit stop: no ruler is staged on a failed gate
        reason = "runtime gate failed: %s" % json.dumps(gate["verdicts"], sort_keys=True)
        write_incomplete(a.out, reason, budget.elapsed())
        print(json.dumps({"command": "dryload", "result": "STOP", "reason": reason, "gate": gate},
                         sort_keys=True))
        return EXIT_STOP
    rulers = {}
    try:
        for onset in ONSETS:
            tag = "onset%d" % int(onset)
            t = time.monotonic()
            info, small, res = fill_ruler(os.path.join(a.scratch, tag), os.path.join(a.out, tag),
                                          N_STEPS, CONTRACT, budget.check)
            ruler_dir = os.path.join(a.out, tag)
            _write_json_x(os.path.join(ruler_dir, "run_record.json"),
                          {"kind": "dryload", "inert": True, "onset": onset, "pin_sha256": pin_sha,
                           "contract_sha256": CONTRACT_SHA256, "info": info, "small_files": small,
                           "records": _summary(res)})
            write_sums(ruler_dir)
            budget.check("completion " + tag)
            csha = write_completion(ruler_dir, res, {"kind": "dryload", "inert": True, "onset": onset,
                                                     "pin_sha256": pin_sha, "contract_sha256": CONTRACT_SHA256},
                                    clock=budget.check)
            rulers[tag] = {"completion_sha256": csha, "seconds": time.monotonic() - t,
                           "persistent_bytes": sum(e["bytes"] for e in _listing(ruler_dir, skip=())),
                           "records": _summary(res)}
        receipt = {"command": "dryload", "inert": True, "result": "DRY LOAD COMPLETE",
                   "pin_sha256": pin_sha, "gate": {"pass": gate["pass"], "verdicts": gate["verdicts"]},
                   "rulers": rulers, "budget_seconds": COMMAND_BUDGET_S,
                   "free_before": free0, "free_after": free_report(a.out, a.scratch),
                   "both_rulers_bytes_on_persistent_path": sum(r["persistent_bytes"] for r in rulers.values()),
                   "destination": {"persistent": os.path.realpath(a.out), "drive_folder": DRIVE_FOLDER},
                   "note": "timing covers recorder, seal and readback only; an inert load cannot time the evolution"}
        receipt["elapsed_seconds"] = budget.elapsed()
        rb = (json.dumps(receipt, indent=1, sort_keys=True) + "\n").encode()
        tmp = os.path.join(a.out, ".receipt.tmp")
        with open(tmp, "xb") as f:
            f.write(rb)
        budget.check("publish receipt")      # the timer is still armed: publication is inside it
        os.replace(tmp, os.path.join(a.out, "dryload_receipt.json"))
        budget.disarm()
    except BaseException as e:               # CommandTimeout, CaptureStop or any other failure
        budget.disarm()
        reason = "%s: %s" % (type(e).__name__, e)
        for tag in ("onset%d" % int(o) for o in ONSETS):
            reject_completion(os.path.join(a.out, tag))
        rec = os.path.join(a.out, "dryload_receipt.json")
        if os.path.exists(rec):
            os.replace(rec, os.path.join(a.out, "dryload_receipt.REJECTED.json"))
        write_incomplete(a.out, reason, budget.elapsed())
        print(json.dumps({"command": "dryload", "result": "INCOMPLETE", "reason": reason,
                          "elapsed_seconds": budget.elapsed(), "rulers_done": sorted(rulers)}, sort_keys=True))
        return EXIT_INCOMPLETE
    print(json.dumps({**receipt, "receipt_sha256": hashlib.sha256(rb).hexdigest()}, sort_keys=True))
    return 0


def cmd_gate(a, budget):
    pin, _ = read_pin(a.pin, a.expect_pin_sha256)
    g = runtime_gate(pin)
    budget.disarm()
    print(json.dumps(g, sort_keys=True))
    return 0 if g["pass"] else EXIT_STOP


def cmd_capture(a, budget):
    onset = float(a.onset)
    if onset not in ONSETS:
        raise SystemExit("onset must be 90 or 80")
    pin, pin_sha = read_pin(a.pin, a.expect_pin_sha256)          # 1. recorded dry-load digest
    g = runtime_gate(pin)                                        # 2. runtime, container, code
    if not g["pass"]:
        print(json.dumps(g, sort_keys=True))
        sys.stderr.write("STOP: runtime gate failed; no physics step taken; no automatic host change\n")
        return EXIT_STOP
    check_paths(a.out, a.scratch, "capture")
    with open(CAPTURE_SOURCE, "rb") as f:                        # 3. one read: hash and compile
        src = f.read()
    if hashlib.sha256(src).hexdigest() != CAPTURE_SOURCE_SHA256:
        raise SystemExit("STOP: capture source hash mismatch")
    with open(a.npz, "rb") as f:
        npz_bytes = f.read()
    if hashlib.sha256(npz_bytes).hexdigest() != NPZ_SHA256:
        raise SystemExit("STOP: initializer hash mismatch")
    import io
    z = np.load(io.BytesIO(npz_bytes), allow_pickle=False)
    fields = []
    for key in ("t0_s", "t0_d", "t0_ps", "t0_pd"):
        arr = np.ascontiguousarray(z[key])
        if hashlib.sha256(arr.tobytes()).hexdigest() != T0_SHA256[key] or arr.dtype != np.dtype("<f8"):
            raise SystemExit("STOP: %s hash or dtype mismatch" % key)
        fields.append(arr)
    free0 = free_report(a.out, a.scratch)                        # 4. two-ruler floor
    if not free0["ok"]:
        print(json.dumps({"command": "capture", "result": "STOP", "free": free0}, sort_keys=True))
        return EXIT_STOP
    n = int(round(T_END / DT))
    if n != N_STEPS:
        raise SystemExit("STOP: n = %d, expected %d" % (n, N_STEPS))
    tag = "onset%d" % int(onset)
    ruler_dir, local_dir = os.path.join(a.out, tag), os.path.join(a.scratch, tag)
    if os.path.exists(ruler_dir) or os.path.exists(local_dir):
        raise SystemExit("STOP: %s already exists; no retry" % tag)
    attempts = os.path.join(os.path.dirname(os.path.abspath(a.pin)), "attempts")
    os.makedirs(attempts, exist_ok=True)
    try:                                                         # 5. one attempt per ruler
        _write_json_x(os.path.join(attempts, tag + ".json"),
                      {"onset": onset, "out": os.path.abspath(ruler_dir), "pin_sha256": pin_sha})
    except FileExistsError:
        raise SystemExit("STOP: the %s attempt for this dry load is already used; no retry" % tag)
    gc = ghost_constants()
    try:
        budget.check("before step 0")
        def evolve(rec):
            ns = {"__name__": "a0_effective_capture", "cos_phase": gc["cos_phase"],
                  "sin_phase": gc["sin_phase"], "omega_v": gc["omega_v"], "capture_setup": rec.setup,
                  "capture_boundary": rec.boundary, "capture_drift": rec.drift_step}
            path_before = list(sys.path)
            exec(compile(src, "effective_capture.py", "exec"), ns)    # the bytes that were hashed
            sys.path[:] = path_before                   # undo the source's own sys.path inserts
            ns["run"](*fields, DR, DT, T_END, RMAX, onset, lambda *args: None)
        t = time.monotonic()
        info, small, res = fill_ruler(local_dir, ruler_dir, n, CONTRACT, budget.check, evolve=evolve)
        info["run_seconds"] = time.monotonic() - t
        info["regulator_modules_loaded"] = sorted(m for m in sys.modules if "hbfull" in m)
        _write_json_x(os.path.join(ruler_dir, "run_record.json"),
                      {"kind": "capture", "gate": g, "onset": onset, "T": T_END, "n_steps": n, "dr": DR,
                       "dt": DT, "rmax": RMAX, "pin_sha256": pin_sha, "code": code_record(),
                       "npz_sha256": NPZ_SHA256, "contract_sha256": CONTRACT_SHA256,
                       "ghost_constants_hex": {k: float(v).hex() for k, v in gc.items()},
                       "info": info, "small_files": small, "records": _summary(res),
                       "budget_seconds": COMMAND_BUDGET_S, "elapsed_before_sums": budget.elapsed()})
        write_sums(ruler_dir)
        budget.check("completion")
        csha = write_completion(ruler_dir, res, {"kind": "capture", "onset": onset, "pin_sha256": pin_sha,
                                                 "contract_sha256": CONTRACT_SHA256},
                                clock=budget.check)   # the timer stays armed through publication
        budget.disarm()
    except BaseException as e:
        budget.disarm()
        reason = "%s: %s" % (type(e).__name__, e)
        reject_completion(ruler_dir)
        write_incomplete(ruler_dir, reason, budget.elapsed())
        print(json.dumps({"command": "capture", "onset": onset, "result": "INCOMPLETE", "reason": reason,
                          "elapsed_seconds": budget.elapsed()}, sort_keys=True))
        return EXIT_INCOMPLETE
    print(json.dumps({"command": "capture", "onset": onset, "result": "CAPTURE COMPLETE",
                      "completion_sha256": csha, "records": _summary(res), "info": info,
                      "elapsed_seconds": budget.elapsed()}, sort_keys=True))
    return 0


def cmd_stage(a, budget):
    """Drive route, local half: copy one ruler's completion manifest and listed files to a local
    upload folder, re-hash every copy, then run verify-bundle on the copy. Uploads nothing."""
    budget.disarm()                          # staging is not part of the capture command
    if _inside(a.to, PROJECT_ROOT):
        raise SystemExit("STOP: --to must be local disk, outside %s" % PROJECT_ROOT)
    if os.path.exists(a.to):
        raise SystemExit("STOP: %s exists" % a.to)
    with open(os.path.join(a.ruler_dir, COMPLETION_NAME), "rb") as f:
        cb = f.read()
    if hashlib.sha256(cb).hexdigest() != a.expect_completion_sha256.lower():
        raise SystemExit("STOP: completion manifest is not the recorded digest")
    cm = json.loads(cb)
    os.makedirs(a.to)
    plan = []
    for e in cm["files"]:
        if not rv._safe_rel(e["path"]):
            raise SystemExit("STOP: unsafe path %r" % e["path"])
        dst = os.path.join(a.to, e["path"])
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copyfile(os.path.join(a.ruler_dir, e["path"]), dst)
        if os.path.getsize(dst) != e["bytes"] or sha256_file(dst) != e["sha256"]:
            raise SystemExit("STOP: staged copy of %s does not match" % e["path"])
        plan.append(e)
    with open(os.path.join(a.to, COMPLETION_NAME), "xb") as f:
        f.write(cb)
    ok, bad, summary = rv.verify_bundle(a.to, a.expect_completion_sha256, CONTRACT)
    plan_doc = {"stage": os.path.abspath(a.to), "completion_sha256": a.expect_completion_sha256,
                "upload_files": [COMPLETION_NAME] + [e["path"] for e in plan],
                "upload_count": 1 + len(plan), "upload_bytes": len(cb) + sum(e["bytes"] for e in plan),
                "staged_bundle": "BUNDLE VERIFIED" if ok else "BUNDLE FAILED", "findings": bad,
                "duet_check": "python3 readback_verify.py verify-bundle --dir <download> "
                              "--expect-completion-sha256 <Jeremiah's recorded digest> "
                              "--contract capture/contract_records.json"}
    with open(os.path.abspath(a.to) + ".upload_plan.json", "x") as f:
        json.dump(plan_doc, f, indent=1)
    print(json.dumps({k: v for k, v in plan_doc.items() if k != "upload_files"}, sort_keys=True))
    return 0 if ok else 1


def main(argv=None, budget_seconds=None):
    budget = Budget(COMMAND_BUDGET_S if budget_seconds is None else budget_seconds)
    budget.arm()                             # one timer for the whole command, from the start
    try:
        p = argparse.ArgumentParser(description="A0 evidence-only capture driver (PROPOSED)")
        sub = p.add_subparsers(dest="cmd", required=True)
        s = sub.add_parser("dryload")
        s.add_argument("--out", required=True, help="new folder /mnt/project-files/a0-capture-r7/dryload-<label>")
        s.add_argument("--scratch", required=True, help="new local folder, outside /mnt/project-files")
        s = sub.add_parser("gate")
        s.add_argument("--pin", required=True)
        s.add_argument("--expect-pin-sha256", required=True)
        s = sub.add_parser("capture")
        s.add_argument("--onset", required=True, choices=("90", "80"))
        s.add_argument("--pin", required=True)
        s.add_argument("--expect-pin-sha256", required=True, help="digest Jeremiah recorded at the dry load")
        s.add_argument("--npz", required=True)
        s.add_argument("--out", required=True, help="/mnt/project-files/a0-capture-r7/capture-<label>")
        s.add_argument("--scratch", required=True, help="local folder, outside /mnt/project-files")
        s = sub.add_parser("stage")
        s.add_argument("--ruler-dir", required=True)
        s.add_argument("--expect-completion-sha256", required=True)
        s.add_argument("--to", required=True)
        a = p.parse_args(argv)
        return {"dryload": cmd_dryload, "gate": cmd_gate, "capture": cmd_capture,
                "stage": cmd_stage}[a.cmd](a, budget)
    except CommandTimeout as e:              # overrun outside a ruler (pin, gate, hashing)
        print(json.dumps({"result": "INCOMPLETE", "reason": str(e)}))
        return EXIT_INCOMPLETE
    finally:
        budget.disarm()


if __name__ == "__main__":
    sys.exit(main())
