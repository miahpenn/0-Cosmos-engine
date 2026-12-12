"""Q3a dry-control: r3 sec 1 grid/sponge checks and sec 3 source-order checks.

Recomputes every stored stage from its stored operands with the pinned evo.py
operations and requires bitwise equality on the full grid. Writes stage_checks.json.
Reads the capture only; executes the stored operands' recomputation, which is part of
the run (use only after a run go).
"""
import argparse
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as cm  # noqa: E402
import spec  # noqa: E402


def pinned_ops():
    if cm.sha256_file(cm.EVO_PATH) != spec.EVO_SHA256:
        cm.fail("pinned evo.py sha256 mismatch")
    src = open(cm.EVO_PATH).read().split("\n")
    text = "def _ops(dr,rmax):\n" + "\n".join(src[4:9]) + "\n    return r,sig,acc\n"
    ns = {"np": np}
    exec(compile(text, "evo.py[5-9]", "exec"), ns)
    step = src[28].strip().split(";")
    return ns["_ops"](spec.DR, spec.RMAX), step


def same(a, b):
    a = np.ascontiguousarray(a, dtype="<f8")
    b = np.ascontiguousarray(b, dtype="<f8")
    if a.shape != b.shape:
        return False, None
    ne = np.nonzero(a.view("<u8") != b.view("<u8"))[0]
    return ne.size == 0, (int(ne[0]) if ne.size else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    man, A = cm.load_capture(args.outdir)
    (r, sig, acc), step = pinned_ops()
    if step[0] != "ps+=0.5*dt*a" or step[4] != "a,b=acc(s,d,ps,pd)":
        cm.fail("evo.py line 29 not as declared")
    dt = spec.H
    out = {"checks": [], "first_mismatch": None}

    def chk(name, ok, detail=None):
        out["checks"].append({"name": name, "pass": bool(ok), "detail": detail})
        if not ok and out["first_mismatch"] is None:
            out["first_mismatch"] = {"name": name, "detail": detail}

    # r3 sec 1: grid, sponge and radius checks.
    chk("runtime r equals evo.py r", same(A["r_runtime"], r)[0])
    chk("runtime sig equals evo.py sig", same(A["sig_runtime"], sig)[0])
    chk("sigma zero on cells 0-802", bool(np.all(A["sig_runtime"][:spec.TUBE_MAX + 1] == 0.0)))
    dr = Fraction(spec.DR)
    r802 = (802 + Fraction(1, 2)) * dr
    onset = Fraction(spec.RMAX - 30)          # evo.py: sig > 0 only where r > rmax-30
    chk("sponge onset 90 exceeds affine r_802", onset > r802, float(onset - r802))
    chk("affine r_802 - 40.125 > 0", r802 > Fraction(40125, 1000), float(r802 - Fraction(40125, 1000)))
    chk("runtime r_802 rounds to 40.125", A["r_runtime"][802] == 40.125)

    # Initial state and first cache, independently.
    chk("q0[0] S equals initial", same(A["q0S"][0], A["init_S"])[0])
    chk("q0[0] D equals initial", same(A["q0D"][0], A["init_D"])[0])
    chk("p0[0] S equals initial", same(A["p0S"][0], A["init_PS"])[0])
    chk("p0[0] D equals initial", same(A["p0D"][0], A["init_PD"])[0])
    # Starting arrays against the declared constants themselves, not only the capture's init_* (D-3).
    N = spec.N_CELLS
    for nm, arr, val in (("S", "init_S", spec.S0), ("D", "init_D", spec.C), ("P_S", "init_PS", spec.PS0),
                         ("P_D", "init_PD", spec.PD0)):
        chk("init %s equals declared %s on all %d cells" % (nm, float.hex(val), N),
            *same(A[arr], np.full(N, val)))
    for nm, arr, val in (("S", "q0S", spec.S0), ("D", "q0D", spec.C), ("P_S", "p0S", spec.PS0),
                         ("P_D", "p0D", spec.PD0)):
        chk("step 0 start %s equals declared constant" % nm, *same(A[arr][0], np.full(N, val)))
    a, b = acc(A["init_S"].copy(), A["init_D"].copy(), A["init_PS"].copy(), A["init_PD"].copy())
    chk("first cache a0[0] S", *same(A["a0S"][0], a))
    chk("first cache a0[0] D", *same(A["a0D"][0], b))

    ns_steps = A["q0S"].shape[0]
    chk("frozen N_s", ns_steps == spec.N_STEPS, ns_steps)
    for n in range(ns_steps):
        ps = A["p0S"][n].copy(); pd = A["p0D"][n].copy()
        ps += 0.5 * dt * A["a0S"][n]; pd += 0.5 * dt * A["a0D"][n]
        ok1 = same(A["wS"][n], ps); ok2 = same(A["wD"][n], pd)
        chk("step %d first kick S" % n, *ok1); chk("step %d first kick D" % n, *ok2)
        s = A["q0S"][n].copy(); d = A["q0D"][n].copy()
        s += dt * A["wS"][n]; d += dt * A["wD"][n]
        chk("step %d drift S" % n, *same(A["q1S"][n], s)); chk("step %d drift D" % n, *same(A["q1D"][n], d))
        a, b = acc(A["q1S"][n].copy(), A["q1D"][n].copy(), A["wS"][n].copy(), A["wD"][n].copy())
        chk("step %d end force S" % n, *same(A["a1S"][n], a)); chk("step %d end force D" % n, *same(A["a1D"][n], b))
        ps = A["wS"][n].copy(); pd = A["wD"][n].copy()
        ps += 0.5 * dt * A["a1S"][n]; pd += 0.5 * dt * A["a1D"][n]
        chk("step %d second kick S" % n, *same(A["p1S"][n], ps)); chk("step %d second kick D" % n, *same(A["p1D"][n], pd))
        if n + 1 < ns_steps:
            for x, y in (("q0S", "q1S"), ("q0D", "q1D"), ("p0S", "p1S"), ("p0D", "p1D"), ("a0S", "a1S"), ("a0D", "a1D")):
                chk("handoff %d->%d %s" % (n, n + 1, x), *same(A[x][n + 1], A[y][n]))
    chk("terminal cache a1[%d] present" % (ns_steps - 1), A["a1S"].shape[0] == ns_steps)

    # x**3 on the captured operands (D-3): the force cubes every s and d it is given (q0 at step 0, q1 each
    # step). Recompute the cube in the evo.py form on each full row, compare cells 0..TUBE_MAX with exact
    # cubes, and require the error within POW_ULP_MAX ulp, the assumption of declaration Sec 2c.
    worst = 0.0
    T = spec.TUBE_MAX + 1
    rows = [A["q0S"][0], A["q0D"][0]] + [A[k][n] for n in range(ns_steps) for k in ("q1S", "q1D")]
    for row in rows:
        got = row ** 3
        for x, g in zip(row[:T].tolist(), got[:T].tolist()):
            e = abs(Fraction(g) - Fraction(x) ** 3) / Fraction(float(np.spacing(abs(g))))
            if e > worst:
                worst = e
    chk("x**3 on captured operands within %d ulp" % spec.POW_ULP_MAX, worst <= spec.POW_ULP_MAX, float(worst))
    out["pass"] = all(c["pass"] for c in out["checks"])
    out["n_checks"] = len(out["checks"])
    out["capture_npz_sha256"] = man["npz_sha256"]
    out["verdict_effect"] = "a mismatch invalidates update fidelity: INDETERMINATE (r3 sec 3)"
    cm.write_json(os.path.join(args.outdir, cm.STAGE_CHECKS), out)
    print("stage checks:", "PASS" if out["pass"] else "FAIL at %s" % out["first_mismatch"])
    if not out["pass"]:
        raise SystemExit(3)


if __name__ == "__main__":
    main()
