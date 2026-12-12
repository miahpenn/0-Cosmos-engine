#!/usr/bin/env python3
"""A0 evidence-only capture driver (PROPOSED, r7 Amendment 2). BUILD ONLY: nothing here has run.

Commands (each needs its own go):
  pin      write runtime_pin.json for this host (part of the dry load).
  gate     run the exact-runtime gate against runtime_pin.json; exit 2 on any mismatch.
  dryload  INERT: no evolution. Writes full-size records of the declared shapes through the
           same recorder, seal and readback path, and reports header lengths, disk and time.
  capture  one ruler (--onset 90 or 80): gate, input hashes, disk floor, then the evolution
           with copy-only hooks, then seal and readback with readback_verify.py.

Records per ruler (little-endian float64, C order, NPY v1, first axis = tick or step):
  trajectory.npy  [4003, 4, 2400]  S, D, P_S, P_D at boundaries 9999..14001
  q3_cache.npy    [4001, 2, 802]   actual force caches a, b at boundaries 10000..14000, cells 0..801
  q3_drift.npy    [4000, 2, 802]   actual drift velocities P_S, P_D after both first half-kicks,
                                   steps 10000..13999, cells 0..801
  setup.npz-free: r.npy, sig.npy   the actual runtime grid and sponge sigma (full grid)
The S and D halo at cell 802 is in trajectory.npy.

The hooks only read the live arrays and copy into the records; they never assign to them.
Every boundary and every step must arrive exactly once and in order, or the capture stops.
"""
import argparse
import hashlib
import json
import os
import platform
import shutil
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import readback_verify as rv  # noqa: E402

# ---- pinned inputs (r7 section 4, r7 Amendment 2) ----
CAPTURE_SOURCE = os.path.join(HERE, "effective_capture.py")
CAPTURE_SOURCE_SHA256 = "72cc3ead99ab1ec3878afe701524b85a22cdd452ec18d4a14f780495424eb767"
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
TICK0, TICK1 = 9999, 14001         # trajectory boundaries, inclusive
CACHE0, CACHE1 = 10000, 14000      # Q3a caches, inclusive
DRIFT0, DRIFT1 = 10000, 13999      # Q3a drift steps, inclusive
Q3_CELLS = 802                     # cells 0..801
SIGMA_ZERO_THROUGH = 817           # Q5 J800 aperture + halo
ROWS_PER_CHUNK = 64
DEADLINE_S = 540.0                 # stop before a 10-minute foreground limit
MIN_FREE_BYTES = 1_500_000_000     # per ruler: records + chunk copies + margin
THREAD_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")


def sha256_file(p):
    return rv.sha256_file(p)


def ghost_constants():
    k = 2 / DR * np.arcsin(DR / 2 * np.sqrt((2 / DT * np.sin(W * DT)) ** 2 - 2))
    return {"cos_phase": np.cos(k * DR), "sin_phase": np.sin(k * DR),
            "omega_v": np.sin(2 * W * DT) / DT, "k": k}


# ---- runtime gate ----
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


def host_record():
    g = load_q3a_gate()
    model, flags = g.cpu()
    gc = ghost_constants()
    return {
        "cpu_model": model, "cpu_flags_sha256": hashlib.sha256(" ".join(flags).encode()).hexdigest(),
        "cpu_flags_required_present": all(f in flags for f in ("fma", "avx2", "avx512f")),
        "logical_cpus": os.cpu_count(), "glibc": platform.libc_ver()[1], "kernel": platform.release(),
        "python": sys.version.split()[0], "numpy": np.__version__,
        "threads": {k: os.environ.get(k) for k in THREAD_ENV},
        "ghost_constants_hex": {k: float(v).hex() for k, v in gc.items()},
    }


PIN_KEYS = ("cpu_model", "cpu_flags_sha256", "logical_cpus", "glibc", "python", "numpy",
            "ghost_constants_hex")


def runtime_gate(pin_path):
    g = load_q3a_gate()
    host = host_record()
    with open(pin_path) as f:
        pin = json.load(f)
    mism = {k: (host[k], pin.get(k)) for k in PIN_KEYS if host[k] != pin.get(k)}
    threads_ok = all(v == "1" for v in host["threads"].values())
    rnd, sub, pw = g.rounding_checks(), g.subnormal_checks(), g.pow_checks()
    ok = (not mism and threads_ok and host["cpu_flags_required_present"] and all(rnd.values())
          and all(sub.values()) and pw["within_limit"] and pw["dr_squared_correctly_rounded"])
    return {"pass": bool(ok), "pin_sha256": sha256_file(pin_path), "host": host,
            "mismatches": mism, "threads_ok": threads_ok, "rounding": rnd, "subnormal": sub,
            "pow_max_ulp_err": pw["max_ulp_err"], "pow_within_limit": pw["within_limit"]}


# ---- recorder: copy-only hooks ----
class CaptureStop(RuntimeError):
    pass


class Recorder:
    """Copies retained rows into preallocated NPY files. Never writes to the live arrays."""

    def __init__(self, out, n_steps, tick0=TICK0, tick1=TICK1, cache0=CACHE0, cache1=CACHE1,
                 drift0=DRIFT0, drift1=DRIFT1, cells=N_CELLS, q3_cells=Q3_CELLS,
                 sigma_zero_through=SIGMA_ZERO_THROUGH, deadline_s=DEADLINE_S, dryload=False):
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
        self.deadline = deadline_s
        self.dryload = dryload

    def _clock(self):
        if time.monotonic() - self.start > self.deadline:
            raise CaptureStop("deadline %.0f s passed; capture INCOMPLETE" % self.deadline)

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
            self._clock()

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


# ---- seal, readback, sums ----
def seal_and_verify(out, chunks_dir, starts):
    results = {}
    for name, tick_start in starts.items():
        rec = os.path.join(out, name + ".npy")
        code, seal = _call(["seal", rec, "--dest", chunks_dir, "--tick-start", str(tick_start),
                            "--rows", str(ROWS_PER_CHUNK), "--name", name])
        if code != 0:
            raise CaptureStop("seal failed for %s: %s" % (name, seal))
        code, ver = _call(["verify", "--dest", chunks_dir, "--manifest", seal["manifest"],
                           "--expect-manifest-sha256", seal["manifest_sha256"], "--original", rec])
        results[name] = {"seal": seal, "verify": ver}
        if code != 0:
            raise CaptureStop("readback failed for %s: %s" % (name, ver))
    return results


def _call(argv):
    import io
    from contextlib import redirect_stdout
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = rv.main(argv)
    return code, json.loads(buf.getvalue().strip().splitlines()[-1])


def write_sums(out):
    lines = []
    for root, _, files in os.walk(out):
        for fn in sorted(files):
            if fn == "SHA256SUMS":
                continue
            p = os.path.join(root, fn)
            lines.append("%s  %s" % (sha256_file(p), os.path.relpath(p, out)))
    lines.sort(key=lambda x: x.split("  ", 1)[1])
    with open(os.path.join(out, "SHA256SUMS"), "w") as f:
        f.write("\n".join(lines) + "\n")
    return sha256_file(os.path.join(out, "SHA256SUMS"))


def free_bytes(path):
    return shutil.disk_usage(path).free


# ---- commands ----
def cmd_pin(a):
    host = host_record()
    pin = {k: host[k] for k in PIN_KEYS}
    with open(a.pin, "x") as f:
        json.dump(pin, f, indent=1, sort_keys=True)
    print(json.dumps({"pin": a.pin, "pin_sha256": sha256_file(a.pin), **pin}, sort_keys=True))
    return 0


def cmd_gate(a):
    g = runtime_gate(a.pin)
    print(json.dumps(g, sort_keys=True))
    return 0 if g["pass"] else 2


STARTS = {"trajectory": TICK0, "q3_cache": CACHE0, "q3_drift": DRIFT0}


def cmd_dryload(a):
    """INERT. No evolution and no engine code: fills the records with a deterministic pattern."""
    out = os.path.join(a.out, "dryload")
    free0 = free_bytes(a.out if os.path.exists(a.out) else os.path.dirname(os.path.abspath(a.out)))
    t = time.monotonic()
    n = int(round(T_END / DT))
    rec = Recorder(out, n, dryload=True)
    z = np.zeros(N_CELLS)
    rec.setup((np.arange(N_CELLS) + 0.5) * DR, z)
    pat = np.arange(N_CELLS, dtype="<f8")
    for i in range(n + 1):                   # same call order as the capture source
        v = pat + i
        rec.boundary(i, v, -v, v * 0.5, -v * 0.5, v * 0.25, -v * 0.25)
        if i == n:
            break
        rec.drift_step(i, pat - i, pat + i)
    info = rec.finish()
    t_write = time.monotonic() - t
    res = seal_and_verify(out, os.path.join(out, "chunks"), STARTS)
    sums = write_sums(out)
    used = sum(os.path.getsize(os.path.join(r, f)) for r, _, fs in os.walk(out) for f in fs)
    print(json.dumps({"command": "dryload", "inert": True, "info": info, "write_seconds": t_write,
                      "total_seconds": time.monotonic() - t, "free_bytes_before": free0,
                      "bytes_used": used, "free_bytes_after": free_bytes(out),
                      "readback": {k: v["verify"]["result"] for k, v in res.items()},
                      "header_len": {k: v["seal"]["header_len"] for k, v in res.items()},
                      "manifest_sha256": {k: v["seal"]["manifest_sha256"] for k, v in res.items()},
                      "sha256sums_sha256": sums}, sort_keys=True))
    return 0


def cmd_capture(a):
    onset = float(a.onset)
    if onset not in ONSETS:
        raise SystemExit("onset must be 90 or 80")
    g = runtime_gate(a.pin)
    if not g["pass"]:
        print(json.dumps(g, sort_keys=True))
        sys.stderr.write("STOP: runtime gate failed; no physics step taken\n")
        return 2
    if sha256_file(CAPTURE_SOURCE) != CAPTURE_SOURCE_SHA256:
        raise SystemExit("STOP: capture source hash mismatch")
    if sha256_file(a.npz) != NPZ_SHA256:
        raise SystemExit("STOP: initializer hash mismatch")
    z = np.load(a.npz, allow_pickle=False)
    fields = []
    for key in ("t0_s", "t0_d", "t0_ps", "t0_pd"):
        arr = np.ascontiguousarray(z[key])
        if hashlib.sha256(arr.tobytes()).hexdigest() != T0_SHA256[key] or arr.dtype != np.dtype("<f8"):
            raise SystemExit("STOP: %s hash or dtype mismatch" % key)
        fields.append(arr)
    out = os.path.join(a.out, "onset%d" % int(onset))
    os.makedirs(a.out, exist_ok=True)
    if free_bytes(a.out) < MIN_FREE_BYTES:
        raise SystemExit("STOP: less than %d bytes free" % MIN_FREE_BYTES)
    n = int(round(T_END / DT))
    if n != TICK1:
        raise SystemExit("STOP: n = %d, expected %d" % (n, TICK1))
    rec = Recorder(out, n)
    gc = ghost_constants()
    ns = {"__name__": "a0_effective_capture", "cos_phase": gc["cos_phase"], "sin_phase": gc["sin_phase"],
          "omega_v": gc["omega_v"], "capture_setup": rec.setup, "capture_boundary": rec.boundary,
          "capture_drift": rec.drift_step}
    with open(CAPTURE_SOURCE, encoding="utf-8") as f:
        src = f.read()
    path_before = list(sys.path)
    exec(compile(src, "effective_capture.py", "exec"), ns)
    sys.path[:] = path_before                       # undo the source's own sys.path inserts
    t = time.monotonic()
    ns["run"](*fields, DR, DT, T_END, RMAX, onset, lambda *args: None)
    info = rec.finish()
    info["run_seconds"] = time.monotonic() - t
    info["regulator_modules_loaded"] = sorted(m for m in sys.modules if "hbfull" in m)
    res = seal_and_verify(out, os.path.join(out, "chunks"), STARTS)
    runtime = {"gate": g, "onset": onset, "T": T_END, "n_steps": n, "dr": DR, "dt": DT, "rmax": RMAX,
               "capture_source_sha256": CAPTURE_SOURCE_SHA256, "npz_sha256": NPZ_SHA256,
               "driver_sha256": sha256_file(os.path.abspath(__file__)),
               "readback_verify_sha256": sha256_file(rv.__file__),
               "ghost_constants_hex": {k: float(v).hex() for k, v in gc.items()}, "info": info,
               "records": {k: {"manifest_sha256": v["seal"]["manifest_sha256"],
                               "whole_sha256": v["seal"]["whole_sha256"],
                               "header_len": v["seal"]["header_len"],
                               "readback": v["verify"]["result"]} for k, v in res.items()}}
    with open(os.path.join(out, "run_record.json"), "x") as f:
        json.dump(runtime, f, indent=1, sort_keys=True)
    sums = write_sums(out)
    print(json.dumps({"command": "capture", "onset": onset, "sha256sums_sha256": sums,
                      "records": runtime["records"], "info": info}, sort_keys=True))
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description="A0 evidence-only capture driver (PROPOSED)")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("pin"); s.add_argument("--pin", required=True)
    s = sub.add_parser("gate"); s.add_argument("--pin", required=True)
    s = sub.add_parser("dryload"); s.add_argument("--out", required=True)
    s = sub.add_parser("capture")
    s.add_argument("--onset", required=True, choices=("90", "80"))
    s.add_argument("--pin", required=True)
    s.add_argument("--npz", required=True)
    s.add_argument("--out", required=True)
    a = p.parse_args(argv)
    return {"pin": cmd_pin, "gate": cmd_gate, "dryload": cmd_dryload, "capture": cmd_capture}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
