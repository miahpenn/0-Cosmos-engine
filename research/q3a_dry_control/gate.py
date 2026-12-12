"""Q3a dry-control: runtime gate, run before the first physics step (DECLARATION r1 Amendment D-3).

No physics step. Checks, on the running interpreter:
  host      CPU model (exact) and flags, glibc, Python and NumPy versions (D-3), thread variables set to 1;
  rounding  binary64 round-to-nearest-even in +, -, *, / and sqrt, scalar and through NumPy array loops
            (ties, signs, and 4096 random operand pairs against exact rationals);
  subnormal no flush-to-zero and no denormals-are-zero, scalar and array;
  pow       x**3 on NumPy arrays (the evo.py form) over the declared operand ranges, S in [-0.2, 0.2] and
            D in [c - 0.05, c + 0.05], against exact cubes: max error must be <= POW_ULP_MAX ulp (the
            assumption of declaration Sec 2c); the scalar dr**2 must be correctly rounded.
`python3 gate.py --report` prints the checks without failing (for a host that is not the run host).
"""
import argparse
import hashlib
import json
import platform
import math
import os
import random
import sys
from fractions import Fraction as Q

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import spec  # noqa: E402


def rn(x):
    """Exact Fraction rounded to nearest-even binary64 (Python's float() of a Fraction does this)."""
    return float(x)


def ulp_err(got, exact):
    sp = Q(float(np.spacing(abs(got)))) if got != 0 else Q(5e-324)
    return float(abs(Q(float(got)) - exact) / sp)


def cpu():
    model, flags = "unreadable", []
    try:
        info = open("/proc/cpuinfo").read().split("\n\n")[0]
        for line in info.split("\n"):
            if line.startswith("model name"):
                model = line.split(":", 1)[1].strip()
            if line.startswith("flags"):
                flags = line.split(":", 1)[1].split()
    except OSError:
        pass
    return model, flags


def rounding_checks():
    out = {}
    one, u = 1.0, 2.0 ** -53
    a1 = np.full(4096, one)
    out["scalar_ties_even"] = (one + u == one) and (one + 3 * u == one + 4 * u) and (-one - u == -one) \
        and ((1 + 2 * u) * (1 + 2 * u) == 1 + 4 * u) and (one - u / 2 == one)
    out["array_ties_even"] = bool(np.all(a1 + u == a1) and np.all(a1 + 3 * u == one + 4 * u)
                                  and np.all(-a1 - u == -a1) and np.all((a1 + 2 * u) * (a1 + 2 * u) == 1 + 4 * u))
    rng = random.Random(9425)
    xs = np.array([rng.uniform(-3, 3) for _ in range(4096)])
    ys = np.array([rng.uniform(0.1, 3) * rng.choice((-1, 1)) for _ in range(4096)])
    ok = True
    for op, f in (("+", lambda a, b: a + b), ("-", lambda a, b: a - b), ("*", lambda a, b: a * b),
                  ("/", lambda a, b: a / b)):
        got = f(xs, ys)
        for x, y, g in zip(xs.tolist(), ys.tolist(), got.tolist()):
            if g != rn(f(Q(x), Q(y))):
                ok = False
                break
    out["array_random_ops_correctly_rounded"] = ok
    sq = np.sqrt(np.abs(xs))
    ok = True
    for x, s in zip(np.abs(xs).tolist(), sq.tolist()):
        S = Q(s)
        lo, hi = Q(float(np.nextafter(s, -np.inf))), Q(float(np.nextafter(s, np.inf)))
        X = Q(x)
        # s is the correctly rounded sqrt iff ((lo+S)/2)^2 <= X <= ((S+hi)/2)^2 (ties cannot occur for sqrt)
        if not (((lo + S) / 2) ** 2 <= X <= ((S + hi) / 2) ** 2):
            ok = False
            break
    out["array_sqrt_correctly_rounded"] = ok
    out["sqrt2_is_pinned_c"] = bool(np.sqrt(2) == spec.C and math.sqrt(2) == spec.C)
    return out


def subnormal_checks():
    tiny = 2.2250738585072014e-308
    den = 5e-324
    a = np.full(4096, tiny)
    d = np.full(4096, den)
    return {
        "scalar_no_ftz": (tiny / 2 != 0) and (tiny * 0.5 == 1.1125369292536007e-308),
        "scalar_no_daz": (den * 1.0 == den) and (den + den == 1e-323) and (den * 2.0 > 0),
        "array_no_ftz": bool(np.all(a / 2 != 0) and np.all(a * 0.5 == 1.1125369292536007e-308)),
        "array_no_daz": bool(np.all(d * 1.0 == den) and np.all(d + d == 1e-323)),
    }


def pow_checks():
    c = spec.C
    rows = []
    worst = 0.0
    for name, lo, hi in (("S", -0.2, 0.2), ("D", c - 0.05, c + 0.05)):
        grid = np.linspace(lo, hi, 2400 * 8)
        rng = np.random.default_rng(800)
        pert = grid * (1 + rng.uniform(-1e-12, 1e-12, grid.size))
        mx = 0.0
        for chunk in np.split(np.concatenate([grid, pert]), 16):    # 2400-cell arrays, as in evo.py
            got = chunk ** 3
            for x, g in zip(chunk.tolist(), got.tolist()):
                e = ulp_err(g, Q(x) ** 3)
                if e > mx:
                    mx = e
        rows.append({"operand": name, "range": [lo, hi], "n": int(2 * grid.size), "max_ulp_err": mx})
        worst = max(worst, mx)
    dr = spec.DR
    return {"x_cubed": rows, "max_ulp_err": worst, "limit_ulp": spec.POW_ULP_MAX,
            "within_limit": worst <= spec.POW_ULP_MAX,
            "dr_squared_correctly_rounded": (dr ** 2) == rn(Q(dr) ** 2)}


def runtime_gate():
    model, flags = cpu()
    host = {
        "cpu_model": model,
        "cpu_model_ok": model == spec.HOST_CPU_MODEL,
        "cpu_flags_ok": all(f in flags for f in spec.HOST_CPU_FLAGS),
        "cpu_flags_sha256": hashlib.sha256(" ".join(flags).encode()).hexdigest(),
        "logical_cpus": os.cpu_count(),
        "glibc": platform.libc_ver()[1], "glibc_ok": platform.libc_ver() == ("glibc", spec.HOST_GLIBC),
        "kernel": platform.release(),
        "python": sys.version.split()[0], "python_ok": sys.version.split()[0] == spec.PY_VERSION,
        "numpy": np.__version__, "numpy_ok": np.__version__ == spec.NUMPY_VERSION,
        "threads": {k: os.environ.get(k) for k in spec.THREAD_ENV},
    }
    host["threads_ok"] = all(v == "1" for v in host["threads"].values())
    rnd = rounding_checks()
    sub = subnormal_checks()
    pw = pow_checks()
    passed = (all(host[k] for k in ("cpu_model_ok", "cpu_flags_ok", "glibc_ok", "python_ok", "numpy_ok", "threads_ok"))
              and all(rnd.values()) and all(sub.values())
              and pw["within_limit"] and pw["dr_squared_correctly_rounded"])
    return {"pass": bool(passed), "host": host, "rounding": rnd, "subnormal": sub, "pow": pw}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true", help="print only; do not fail on a host mismatch")
    args = ap.parse_args()
    g = runtime_gate()
    print(json.dumps(g, indent=1))
    if not args.report and not g["pass"]:
        sys.stderr.write("STOP: runtime gate failed; no physics step taken\n")
        raise SystemExit(2)
