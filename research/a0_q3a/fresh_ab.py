"""One fresh synthetic A/B check. No capture locator, import path or release."""
import hashlib
import json
import math
import os
import platform
import sys
import types
from pathlib import Path

import numpy as np
from numpy.lib.introspect import opt_func_info

DR = 0.05
DR2_HEX = '0x1.47ae147ae147cp-9'
CAPTURE_POW_MAX = 0.6776725307663852
POW_N_PER_FIELD, POW_N_TOTAL, POW_STREAM_BYTES = 38400, 76800, 614400
THREADS = ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')
PINS = {
    'spec': 'a12da5e20afc912fd5dfa4c2d6237d9a1aefd62a77e6ee6c98a62744f680f0c1',
    'gate': '0a653d1a3a74be2f3af13a789bea0b62f1d5856fb456f0461c8a8974b86de811',
    'oracle': '44e1b4b102ccf752cce24be5348d988c1eeacff15bba8e06c8b047010f8863a4',
}

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()

def load_sources():
    roots = {'spec': 'reference/research/q3a_dry_control', 'gate': 'reference/research/q3a_dry_control',
             'oracle': 'current/research/a0_q3a'}
    data = {k: (Path(root)/(k+'.py')).read_bytes() for k, root in roots.items()}
    if {k: sha(raw) for k, raw in data.items()} != PINS:
        raise ValueError('source mismatch')
    mods = {}
    for name, raw in data.items():
        if name in sys.modules:
            raise ValueError('unexpected preload')
        mod = mods[name] = sys.modules[name] = types.ModuleType(name)
        mod.__file__ = str(Path(roots[name]).resolve() / (name+'.py'))
        prior = sys.path[:]
        try:
            exec(compile(raw, mod.__file__, 'exec'), vars(mod))
        finally:
            sys.path[:] = prior
    if mods['gate'].spec is not mods['spec'] or mods['spec'].C.hex() != '0x1.6a09e667f3bcdp+0' or mods['spec'].DR != DR:
        raise ValueError('constants')
    return mods['gate'], vars(mods['oracle'])

# Frozen rev5 B implementation, including report-only libm comparison.
def pow_operands(gate):
    """Exactly the operand generation and chunking of gate.pow_checks(): per field S then D,
    19,200 grid + 19,200 perturbed words (generator reseeded per field), 16 chunks of 2,400."""
    c = gate.spec.C
    chunks, fields = [], []
    for name, lo, hi in (("S", -0.2, 0.2), ("D", c - 0.05, c + 0.05)):
        grid = np.linspace(lo, hi, 2400 * 8)
        rng = np.random.default_rng(800)
        pert = grid * (1 + rng.uniform(-1e-12, 1e-12, grid.size))
        for ch in np.split(np.concatenate([grid, pert]), 16):
            chunks.append(ch)
            fields.append(name)
    return chunks, fields


def _max_and_index(errs):
    i = max(range(len(errs)), key=lambda j: (errs[j], -j))      # first index of the maximum
    return errs[i], i


def gate_b(gate, oracle):
    rnd, sub, pw = gate.rounding_checks(), gate.subnormal_checks(), gate.pow_checks()
    chunks, fields = pow_operands(gate)
    xs = np.concatenate(chunks)
    arr = np.concatenate([ch ** 3 for ch in chunks])           # array path, 2400-cell chunks
    lib = np.array([math.pow(x, 3.0) for x in xs.tolist()])     # libm path
    Q = gate.Q
    fld = np.repeat(np.array(fields), [ch.size for ch in chunks])
    arr_err, lib_err = [], []
    for x, g, h in zip(xs.tolist(), arr.tolist(), lib.tolist()):
        e = Q(x) ** 3
        arr_err.append(gate.ulp_err(g, e))
        lib_err.append(gate.ulp_err(h, e))
    arr_max, arr_i = _max_and_index(arr_err)
    lib_max, lib_i = _max_and_index(lib_err)
    per_field = {}
    for name in ("S", "D"):
        idx = [i for i in range(xs.size) if fld[i] == name]
        per_field[name] = {"array_max_ulp_err": max(arr_err[i] for i in idx),
                           "libm_max_ulp_err": max(lib_err[i] for i in idx), "n": len(idx)}
    differ_mask = arr.view("<u8") != lib.view("<u8")
    differ = int(np.count_nonzero(differ_mask))
    rows = pw["x_cubed"]
    ops_b, arr_b, lib_b = (a.astype("<f8").tobytes() for a in (xs, arr, lib))
    # B1: IEEE checks plus the dr**2 divisor word on both paths (engine: the Python float it is passed;
    # oracle: its own module DR). Python scalar ** is a pow call, so the word itself is pinned.
    eng_div, ora_div, spec_div = DR ** 2, oracle["DR"] ** 2, gate.spec.DR ** 2
    b1 = {"rounding_all": all(rnd.values()), "subnormal_all": all(sub.values()),
          "dr_squared_correctly_rounded": pw["dr_squared_correctly_rounded"], "within_limit": pw["within_limit"],
          "engine_divisor_word": type(DR) is float and eng_div.hex() == DR2_HEX,
          "oracle_divisor_word": type(oracle["DR"]) is float and ora_div.hex() == DR2_HEX,
          "spec_divisor_word": spec_div.hex() == DR2_HEX}
    b2 = {"max_ulp_err_equals_capture": pw["max_ulp_err"] == CAPTURE_POW_MAX}
    b5 = {"rows_S_then_D": [r["operand"] for r in rows] == ["S", "D"],
          "rows_n_38400_each": [r["n"] for r in rows] == [POW_N_PER_FIELD, POW_N_PER_FIELD],
          "rows_ranges": rows[0]["range"] == [-0.2, 0.2]
          and rows[1]["range"] == [gate.spec.C - 0.05, gate.spec.C + 0.05],
          "chunks_32_of_2400": len(chunks) == 32 and all(ch.size == 2400 for ch in chunks)
          and fields == ["S"] * 16 + ["D"] * 16,
          "operand_count": int(xs.size) == sum(r["n"] for r in rows) == POW_N_TOTAL,
          "stream_bytes_614400": len(ops_b) == len(arr_b) == len(lib_b) == POW_STREAM_BYTES,
          "per_field_max_reproduces_gate_rows": all(per_field[r["operand"]]["array_max_ulp_err"] == r["max_ulp_err"]
                                                    for r in rows),
          "regenerated_operands_reproduce_gate_max": arr_max == pw["max_ulp_err"]}
    b3 = {"libm_differing_operands": differ, "libm_max_ulp_err": lib_max, "libm_max_ulp_err_hex": float(lib_max).hex(),
          "libm_worst_index": lib_i,
          "first_differing_index": int(differ_mask.argmax()) if differ else None,
          # Report only. Compare the two maxima directly; carry the word-difference count separately.
          "libm_same_max": lib_max == pw["max_ulp_err"],
          "max_reading": "NON-DISCRIMINATING" if lib_max == pw["max_ulp_err"] else "DISCRIMINATING"}
    b4 = {"operands_sha256": sha(ops_b), "array_cubes_sha256": sha(arr_b), "libm_cubes_sha256": sha(lib_b),
          "stream_bytes": len(ops_b), "order": "S grid, S perturbed, D grid, D perturbed; 32 chunks of 2400",
          "max_ulp_err": pw["max_ulp_err"], "max_ulp_err_hex": float(pw["max_ulp_err"]).hex(),
          "array_worst_index": arr_i, "array_worst_operand_hex": float(xs[arr_i]).hex(), "per_field": per_field}
    ok = all(b1.values()) and all(b2.values()) and all(b5.values())
    return ok, {"B1": b1, "B2": b2, "B5": b5, "B3_report": b3, "B4_record": b4, "divisor_hex":
                {"engine": eng_div.hex(), "oracle": ora_div.hex(), "spec": spec_div.hex()},
                "rounding": rnd, "subnormal": sub, "pow_rows": rows}, differ


def run():
    gate, oracle = load_sources()
    m = np._core._multiarray_umath
    now = dict(baseline=list(m.__cpu_baseline__), dispatch=list(m.__cpu_dispatch__),
               enabled=sorted(k for k,v in m.__cpu_features__.items() if v))
    info = opt_func_info(func_name='^power$', signature='float64')
    target = info.get('power',{}).get('ddd',{}).get('current')
    binary = sha(Path(m.__file__).read_bytes())
    dispatch = sha(encode(now))
    a = dict(python=platform.python_version()=='3.13.18', numpy=np.__version__=='2.5.3',
             glibc=platform.libc_ver()==('glibc','2.39'),
             umath=binary=='097e10f2baaf99d5a4655e549a6c76b139e3931681af39068f79c7b3abddadac',
             threads=all(os.getenv(k)=='1' for k in THREADS),
             overrides_unset=all(k not in os.environ for k in ('NPY_DISABLE_CPU_FEATURES','NPY_ENABLE_CPU_FEATURES')),
             dispatch=dispatch=='50e6d35f3b150c9b3dc5d0fff7716f491e97a049b272338fa47946b4b4785b2e',
             target=target=='X86_V4',
             power=sha(encode(info))=='bbf08ec1e20799315f29a0bc4f0f54ec5b6ff3ae2bfc3e7065e84b429c625c20')
    report = dict(schema='q3a-fresh-ab/1', synthetic=True, sources=PINS, A=a,
                  python=platform.python_version(), numpy=np.__version__, glibc=platform.libc_ver()[1],
                  target=target, dispatch_sha256=dispatch, umath_sha256=binary, B=None,
                  status='STOP_A', capture_access=False, release=False, admitted=False, scoring=False)
    if all(a.values()):
        ok, b, _ = gate_b(gate, oracle)
        record = b['B4_record']
        checks = dict(operands=record['operands_sha256']=='91d458c12a3963cba09977d81b5593e407aaa0917345931bc3077a6fbff4c4df',
                      cubes=record['array_cubes_sha256']=='9cdcffc8d3b13f3a93417e226f78173d526444a1a457c0fae7583d33b494513c',
                      maximum=record['max_ulp_err_hex']=='0x1.5af7e4da140f3p-1')
        report.update(B=b, B4_checks=checks, status='PASS_AB_ONLY' if ok and all(checks.values()) else 'STOP_B')
    print(encode(report).decode('ascii'), flush=True)
    return 0 if report['status']=='PASS_AB_ONLY' else 1

if __name__=='__main__':
    raise SystemExit(run())
