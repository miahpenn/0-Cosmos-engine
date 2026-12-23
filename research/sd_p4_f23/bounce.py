"""A made-up wave sent into the solved wall with gravity on, by the engine's own step, against Finch's separate solver (modes and integrals, no engine code). Diagnostic. Contract, section 10.

    python -m research.sd_p4_f23.bounce [rows shells steps_per_unit end out.npz]

bounce_start.json defines the start: sums of the wall's own modes for q and for the canonical density P = X^-3 a, X(12) = 1. About 20 minutes at 256 rows.
"""
import json
from pathlib import Path
import sys

import numpy as np

from engine import sd_p4_constrained_step as S

START = json.loads(Path(__file__).with_name("bounce_start.json").read_text())
FINCH = {0.: dict(K=-0.0213929943297734, mass=0.0461084288231191),
         7.: dict(K=-0.0196032978125424, X_w=0.9530221012230531, A_w=-0.0003283554631987, mass=0.0405059146154959, work=-0.00560251424229658)}      # P4-2, Dec 23 2026
PRESSURE = 4.25, 8.57530223e-4                              # his highest wall pressure on the eighths


def start(s):
    """The exact dual of the density on this basis has no geometry in it; the velocity it means does. Through initialize() like any other start."""
    k = np.array([float.fromhex(v) for v in START["k"]])
    f = lambda name, r: (lambda c: c[0] + np.sinc(np.outer(r, k) / np.pi) @ c[1:])(np.array([float.fromhex(v) for v in START["table"][name]]))
    r, one = (np.arange(s.n) + .5) * S.R / s.n, np.ones(s.n)
    q = np.column_stack([f("qS", r), np.sqrt(2) + f("qD", r)])
    flat = S._grid(s.m, s.n, s.wall)["action"](S.R, one, one, one, one, np.zeros(s.m), s.beta, order=16)
    p = flat.P.T @ (flat.w[:, None] * np.column_stack([f("PS", flat.r), f("PD", flat.r)]))
    warm = np.zeros(3 * s.m + 2)
    warm[2 * s.m] = -.02
    x = S.initialize(s, q, np.array(S.solve_stage(s, q, p, 0., warm, "start").dq), enabled=True)
    assert np.abs(x.p - p).max() <= 1e-12 * np.abs(p).max()
    return x


def main(m=256, n=1024, per=128, end=7., out=None):
    s = S.Settings(m, n, 1 / per, 8 * np.pi * .001, 1., -.04, "made up, a wave off the wall", S.SOLVED)
    x, rows, work = start(s), [], 0.
    print("p agrees; start solved", flush=True)
    for i in range(int(round(end * per)) + 1):
        t = S.trial(s, x, enabled=True)
        g, w = t.stages[0], t.stages[0].wall
        rows.append([i / per, g.K, 1 + x.x_w, w["A"], w["mass"], work, w["p_r"], w["H_raw"], w["M_raw"], max(max(k.residual[j] / S.SOLVED_LIMITS[j] for j in k.residual) for k in t.stages)])
        if i % per == 0:
            print(f"t {i / per:.0f}: wall mass {w['mass']:.6e}, less its work {w['mass'] - rows[0][4] - work:+.1e}, raw H {w['H_raw']:+.1e}, worst residual over its limit {rows[-1][-1]:.2f}", flush=True)
        if i == int(round(end * per)):
            break
        k = t.stages
        work += s.dt / 6 * (k[0].wall["power"] + 2 * k[1].wall["power"] + 2 * k[2].wall["power"] + k[3].wall["power"])
        x = t.after
    a = np.array(rows)
    name = dict(K=1, X_w=2, A_w=3, mass=4, work=5)
    for at, want in FINCH.items():
        if at <= end:
            row = a[int(round(at * per))]
            print(f"t {at:.0f}, less Finch: " + ", ".join(f"{k} {row[name[k]] - v:+.1e}" for k, v in want.items()))
    e = a[::per // 8]
    j = e[:, 6].argmax()
    print(f"highest pressure on the eighths at t {e[j, 0]}, less Finch {e[j, 6] - PRESSURE[1]:+.1e}; mass less work, largest {np.abs(a[:, 4] - a[0, 4] - a[:, 5]).max():.1e}; raw H {np.abs(a[:, 7]).max():.1e}, raw M {a[:, 8].max():.1e}")
    if out:
        np.savez(out, rows=a, q=x.q, p=x.p)
    return a


if __name__ == "__main__":
    v = sys.argv[1:]
    main(*(int(k) for k in v[:3]), *(float(k) for k in v[3:4]), *v[4:])
