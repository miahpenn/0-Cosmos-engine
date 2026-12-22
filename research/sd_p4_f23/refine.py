"""Rows, shells and time refined one at a time, on two made-up states (bump at the centre; matter that touches the wall). Diagnostic. No N1, archived or live state.
Each number is a carried quantity less the solved one at the end of T (sum over the steps of the drift the step records), so nothing in the solve enforces it.
  python -B research/sd_p4_f23/refine.py [T]        from the repository root, one BLAS thread, OPENBLAS_L2_SIZE unset"""
import sys, time
import numpy as np
sys.path[:0] = ["."]
from engine import sd_p4_constrained_step as step
from engine.sd_p4_weak_shift import action

# speed only, in this script: the basis matrices depend on the grid alone, so keep them
_make, _kept = action.basis, {}
def _basis(n, R, r):
    k = (n, R, r.size, float(r.flat[0]), float(r.flat[-1]))
    if k not in _kept:
        _kept[k] = _make(n, R, r)
    return _kept[k]
action.basis = _basis

T = float(sys.argv[1]) if len(sys.argv) > 1 else .5
def bump(n):
    r = (np.arange(n) + .5) * 12 / n; g = lambda w: np.exp(-(r / w)**2)
    return np.column_stack([.05 * g(2.2), np.sqrt(2) + .04 * g(1.8)]), np.column_stack([.06 * g(1.9), -.03 * g(2.4)])
def full(n):
    r = (np.arange(n) + .5) * 12 / n; c = lambda k: np.cos(k * np.pi * r / 12)
    return np.column_stack([.05 + .02 * c(1) + .01 * c(2), np.sqrt(2) + .03 * c(1) - .01 * c(3)]), np.column_stack([.03 - .02 * c(1) + .01 * c(2), .02 + .02 * c(2)])
def run(state, m, n, h):
    s = step.Settings(m, n, h, 8 * np.pi * .001, 1., -.04, "made up, refinement"); x = step.initialize(s, *state(n), enabled=True); tot = {k: 0. for k in ("X", "A", "K", "wall")}
    for _ in range(round(T / h)):
        t = step.trial(s, x, enabled=True); x = t.after
        for k in tot: tot[k] = tot[k] + t.drift[k]
    r = step.readback(s, t.stages[-1], x.q, x.p, x.x_w); at = lambda v: float(np.asarray(v).flat[np.abs(v).argmax()])
    return {**{k: at(v) for k, v in tot.items()}, "H'": at(r["Hdot"]), "M'": at(r["Mdot"]), "end": x}
def table(name, rows):
    print(f"\n{name}\n{'':14s}" + "".join(f"{k:>12s}" for k in ("X", "A", "K", "wall", "H'", "M'"))); last = None
    for tag, r in rows:
        print(f"{tag:14s}" + "".join(f"{r[k]:12.2e}" for k in ("X", "A", "K", "wall", "H'", "M'")) + ("" if last is None else "   falls by " + " ".join(f"{abs(last[k] / r[k]):.1f}" for k in ("X", "A", "K", "wall", "H'", "M'"))), flush=True); last = r
if __name__ == "__main__":
    print("T =", T)
    for state in (bump, full):
        t0 = time.time()
        table(f"{state.__name__}: rows alone, 1024 shells, dt 1/128", ((f"{m} rows", run(state, m, 1024, 1 / 128)) for m in (32, 64, 128)))
        table(f"{state.__name__}: shells alone, 32 rows, dt 1/128", ((f"{n} shells", run(state, 32, n, 1 / 128)) for n in (256, 512, 1024)))
        e = [run(state, 32, 256, h)["end"] for h in (1 / 32, 1 / 64, 1 / 128)]; d = [np.abs(a.q - b.q).max() for a, b in zip(e, e[1:])]
        print(f"\n{state.__name__}: time alone, 32 rows, 256 shells: q changes by {d[0]:.1e}, then {d[1]:.1e}: order {np.log2(d[0] / d[1]):.2f}   ({time.time() - t0:.0f} s)", flush=True)
