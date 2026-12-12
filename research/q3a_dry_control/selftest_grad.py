"""Algebra self-test for allowance.grad_G (no force, no step, no capture).

Every stage variable (q0, p0, a0, q1, a1, p1, S and D parts) is drawn independently
at random on a small tube (J = 6), so nothing here evolves anything. For each
variable x_k that B_update weights, the exact partial dG/dx_k is estimated by an
exact-rational central difference with t = 2^-100 (G is a polynomial, so the
difference differs from the partial by O(t^2) ~ 1e-60), and must lie in the
interval that grad_G encloses at the point box (widened by 1e-40 absolute).
"""
import random
import sys
import os
from fractions import Fraction as Q

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import allowance as al  # noqa: E402
from ivl import IV  # noqa: E402

KEYS = ("q0S", "q0D", "p0S", "p0D", "a0S", "a0D", "q1S", "q1D", "a1S", "a1D", "p1S", "p1D")
VARS = ("a0S", "a0D", "q1S", "q1D", "a1S", "a1D", "p1S", "p1D")


def main(seed=20261212, J=6):
    rng = random.Random(seed)
    X = {}
    for k in KEYS:
        base = float(al.CC) if k.endswith("D") and k[0] == "q" else 0.0
        X[k] = [Q(base + rng.uniform(-0.3, 0.3)) for _ in range(J + 1)]
    K = al.Consts(J)
    box = {k: IV([float(v) for v in X[k]]) for k in KEYS}
    gr = al.grad_G(J, K, box)
    t = Q(1, 2 ** 100)
    tol = Q(1, 10 ** 40)
    bad = 0
    checked = 0
    for v in VARS:
        for i in range(J + 1):
            Xp = {k: list(X[k]) for k in KEYS}
            Xm = {k: list(X[k]) for k in KEYS}
            Xp[v][i] += t
            Xm[v][i] -= t
            cd = (al.G_exact(J, Xp) - al.G_exact(J, Xm)) / (2 * t)
            lo, hi = Q(float(gr[v].lo[i])), Q(float(gr[v].hi[i]))
            checked += 1
            if not (lo - tol <= cd <= hi + tol):
                bad += 1
                print("MISS %s[%d]: cd=%.17g enclosure=[%.17g, %.17g]" % (v, i, float(cd), float(lo), float(hi)))
    print("selftest_grad: %d partials checked, %d outside the enclosure" % (checked, bad))
    return bad == 0


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
