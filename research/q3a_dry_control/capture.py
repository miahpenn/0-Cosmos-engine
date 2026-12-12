"""Q3a dry-control fixture: the one capture (declaration Sec 1 and Sec 4).

Runs N_s = 40 KDK steps of the pinned evo.py operations on the uniform initial data
and stores every stage on the full grid. The integrator text is taken verbatim from
the pinned evo.py (sha-checked) and executed statement by statement, so the stored
stages are the evo.py operations, in evo.py order.

Executes physics steps: run only with a run go, as
    python3 capture.py --execute --outdir results/q3a_dry_control/<tag>
"""
import argparse
import datetime
import hashlib
import os
import platform
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as cm  # noqa: E402
import spec  # noqa: E402

# evo.py text the fixture uses (1-indexed lines of the pinned file).
EXPECT_SETUP = [
    "    r=(np.arange(int(round(rmax/dr)))+0.5)*dr;N=len(r)",
    "    sig=np.where(r>rmax-30,0.3*((r-(rmax-30))/30)**2,0.0)",
    "    def lap(f,bg=0.0):",
    "        q=r*f;e=np.concatenate(([-q[0]],q,[(r[-1]+dr)*bg]));return (e[2:]-2*e[1:-1]+e[:-2])/dr**2/r",
    "    def acc(s,d,ps,pd): return lap(s)-(s+0.5*s**3+1.5*s*d*d)-sig*ps, lap(d,np.sqrt(2))-(-d+1.5*s*s*d+0.5*d**3)-sig*pd",
]
EXPECT_INIT = "a,b=acc(s,d,ps,pd)"
EXPECT_STEP = ["ps+=0.5*dt*a", "pd+=0.5*dt*b", "s+=dt*ps", "d+=dt*pd",
               "a,b=acc(s,d,ps,pd)", "ps+=0.5*dt*a", "pd+=0.5*dt*b"]


def evo_text():
    """Read the pinned evo.py, check its sha and the lines used. No physics."""
    if cm.sha256_file(cm.EVO_PATH) != spec.EVO_SHA256:
        cm.fail("pinned evo.py sha256 mismatch")
    lines = open(cm.EVO_PATH).read().split("\n")
    setup = lines[4:9]                       # lines 5-9
    if setup != EXPECT_SETUP:
        cm.fail("evo.py lines 5-9 differ from the declared text")
    init = lines[22].strip().split(";")[0]   # line 23, first statement
    if init != EXPECT_INIT:
        cm.fail("evo.py line 23 differs from the declared text")
    step = lines[28].strip().split(";")      # line 29
    if step != EXPECT_STEP:
        cm.fail("evo.py line 29 differs from the declared text")
    return setup, init, step


def build_ops(setup):
    """Define r, sig, lap, acc from the verbatim evo.py lines 5-9. No physics step."""
    body = "\n".join("    " + l[4:] for l in setup)
    code = "def _mk(dr,rmax):\n" + body + "\n    return r,N,sig,lap,acc\n"
    ns = {"np": np}
    exec(compile(code, cm.EVO_PATH + ":5-9", "exec"), ns)
    return ns["_mk"](spec.DR, spec.RMAX)


def host_record():
    rec = {
        "python": sys.version,
        "numpy": np.__version__,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "libc": list(platform.libc_ver()),
        "env_threads": {k: os.environ.get(k) for k in
                        ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                         "NPY_DISABLE_CPU_FEATURES")},
    }
    try:
        info = open("/proc/cpuinfo").read().split("\n\n")[0]
        for line in info.split("\n"):
            if line.startswith("model name"):
                rec["cpu_model"] = line.split(":", 1)[1].strip()
            if line.startswith("flags"):
                flags = line.split(":", 1)[1].strip()
                rec["cpu_flags_sha256"] = hashlib.sha256(flags.encode()).hexdigest()
                rec["cpu_has"] = {f: (f in flags.split()) for f in ("fma", "avx2", "avx512f")}
    except OSError:
        rec["cpu_model"] = "unreadable"
    try:
        cfg = np.show_config(mode="dicts")
        rec["numpy_simd"] = cfg.get("SIMD Extensions", {})
        rec["numpy_blas"] = cfg.get("Build Dependencies", {}).get("blas", {})
    except Exception as exc:  # older numpy
        rec["numpy_config_error"] = repr(exc)
    # Binary64 rounding-mode and subnormal self-checks (no physics).
    one = np.float64(1.0)
    u = np.float64(2.0) ** -53
    rec["fp_round_nearest_even"] = bool((one + u) == one and (one + 3 * u) == one + 4 * u)
    tiny = np.float64(2.2250738585072014e-308)
    rec["fp_subnormals_kept"] = bool(tiny / 2 != 0)
    rec["fp_fusion"] = "numpy ufuncs, no fused multiply-add in the pinned expressions"
    return rec


def live_summaries(r, rec, J):
    """Binary64 live summaries for r3 sec 4's report-only reconstruction check."""
    vol = 4 * np.pi * r ** 2 * spec.DR
    L = J - 1

    def phi(qS, qD, vS, vD):
        gJ, gL = qD[J] - spec.C, qD[L] - spec.C
        return (4 * np.pi / spec.DR) * ((r[J] * qS[J] - r[L] * qS[L]) * (r[L] * vS[L] + r[J] * vS[J])
                                        + (r[J] * gJ - r[L] * gL) * (r[L] * vD[L] + r[J] * vD[J])) / 2

    def H(qS, qD, aS, aD):
        return float(np.sum(vol[:J] * (aS[:J] ** 2 + aD[:J] ** 2)) / 8 - phi(qS, qD, aS, aD) / 4)

    cub = []
    for n in range(len(rec["q0S"])):
        x = rec["q1S"][n][:J] - rec["q0S"][n][:J]
        y = rec["q1D"][n][:J] - rec["q0D"][n][:J]
        Sm = (rec["q0S"][n][:J] + rec["q1S"][n][:J]) / 2
        Dm = (rec["q0D"][n][:J] + rec["q1D"][n][:J]) / 2
        cub.append(float(np.sum(vol[:J] * (3 * Sm * x ** 3 + 9 * Dm * x * x * y + 9 * Sm * x * y * y + 3 * Dm * y ** 3))))
    last = len(rec["q0S"]) - 1
    return {"cubic_tube_sum_per_step": cub,
            "H_start": H(rec["q0S"][0], rec["q0D"][0], rec["a0S"][0], rec["a0D"][0]),
            "H_end": H(rec["q1S"][last], rec["q1D"][last], rec["a1S"][last], rec["a1D"][last])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--execute", action="store_true", help="required: this runs physics steps")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    probs = spec.check_constants()
    if probs:
        cm.fail("constant pins: %s" % probs)
    setup, init, step = evo_text()
    if not args.execute:
        print("evo.py text and pins OK; nothing executed (pass --execute only with a run go)")
        return
    os.makedirs(args.outdir, exist_ok=True)
    for fn in (cm.CAPTURE_NPZ, cm.MANIFEST, cm.COMPLETION):
        if os.path.exists(os.path.join(args.outdir, fn)):
            cm.fail("capture already exists in %s; one capture only" % args.outdir)
    started = datetime.datetime.now(datetime.timezone.utc).isoformat()
    import gate                                   # runtime gate before the first step (D-3)
    g = gate.runtime_gate()
    if not g["pass"]:
        cm.write_json(os.path.join(args.outdir, "runtime_gate_FAILED.json"), g)
        cm.fail("runtime gate failed before any physics step: see runtime_gate_FAILED.json")

    r, N, sig, lap, acc = build_ops(setup)
    if N != spec.N_CELLS:
        cm.fail("grid size")
    if np.sqrt(2) != spec.C:
        cm.fail("np.sqrt(2) differs from the pinned c")
    s = np.full(N, spec.S0)
    d = np.full(N, np.sqrt(2))
    ps = np.full(N, spec.PS0)
    pd = np.full(N, spec.PD0)
    init_arrays = {"init_S": s.copy(), "init_D": d.copy(), "init_PS": ps.copy(), "init_PD": pd.copy()}

    ns = {"np": np, "acc": acc, "dt": spec.H, "s": s, "d": d, "ps": ps, "pd": pd}
    code = {t: compile(t, cm.EVO_PATH + ":23/29", "exec") for t in [init] + step}
    exec(code[init], ns)
    rec = {k: [] for k in cm.STAGE_ARRAYS}
    for n in range(spec.N_STEPS):
        rec["q0S"].append(ns["s"].copy()); rec["q0D"].append(ns["d"].copy())
        rec["p0S"].append(ns["ps"].copy()); rec["p0D"].append(ns["pd"].copy())
        rec["a0S"].append(ns["a"].copy()); rec["a0D"].append(ns["b"].copy())
        exec(code[step[0]], ns); exec(code[step[1]], ns)
        rec["wS"].append(ns["ps"].copy()); rec["wD"].append(ns["pd"].copy())
        exec(code[step[2]], ns); exec(code[step[3]], ns)
        rec["q1S"].append(ns["s"].copy()); rec["q1D"].append(ns["d"].copy())
        exec(code[step[4]], ns)
        rec["a1S"].append(ns["a"].copy()); rec["a1D"].append(ns["b"].copy())
        exec(code[step[5]], ns); exec(code[step[6]], ns)
        rec["p1S"].append(ns["ps"].copy()); rec["p1D"].append(ns["pd"].copy())

    arrays = {k: np.ascontiguousarray(np.array(v), dtype="<f8") for k, v in rec.items()}
    arrays.update({k: np.ascontiguousarray(v, dtype="<f8") for k, v in init_arrays.items()})
    arrays["r_runtime"] = np.ascontiguousarray(r, dtype="<f8")
    arrays["sig_runtime"] = np.ascontiguousarray(sig, dtype="<f8")
    live = {str(J): live_summaries(r, rec, J) for J in spec.FACES}

    npz_p = os.path.join(args.outdir, cm.CAPTURE_NPZ)
    with open(npz_p, "xb") as f:
        np.savez(f, **arrays)
    man = {
        "what": "Q3a dry-control fixture capture (declaration Drive 15tIfRo8JBzSHcVHXUtWvolJsaingv_zg)",
        "started_utc": started,
        "npz_sha256": cm.sha256_file(npz_p),
        "arrays": {k: {"shape": list(v.shape), "dtype": "<f8", "sha256": cm.sha256_array(v),
                       "layout": "C-order, little-endian binary64; stage arrays indexed [step n, cell i]"}
                   for k, v in sorted(arrays.items())},
        "constants_hex": {"dr": spec.DR_HEX, "h": spec.H_HEX, "c": spec.C_HEX, "pi": spec.PI_HEX,
                          "rmax": float.hex(spec.RMAX)},
        "initial_hex": {"S": float.hex(spec.S0), "PS": float.hex(spec.PS0), "D": float.hex(float(np.sqrt(2))),
                        "PD": float.hex(spec.PD0)},
        "N_steps": spec.N_STEPS, "faces": list(spec.FACES), "final_boundary": spec.N_STEPS,
        "evo_sha256": spec.EVO_SHA256, "evo_setup_lines_5_9": setup, "evo_init_line_23": init,
        "evo_step_line_29": step,
        "source_sha256": cm.source_shas(),
        "runtime_gate": g,
        "host": host_record(),
        "live_summaries_binary64": live,
    }
    cm.write_json(os.path.join(args.outdir, cm.MANIFEST), man)
    cm.write_json(os.path.join(args.outdir, cm.COMPLETION), {
        "manifest_sha256": cm.sha256_file(os.path.join(args.outdir, cm.MANIFEST)),
        "finished_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "complete": True})
    print("capture written:", args.outdir)


if __name__ == "__main__":
    main()
