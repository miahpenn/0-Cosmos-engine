"""Q3a dry-control: independent update allowance B_update (r3 sec 5).

For each stored step start (q0, p0) compute one exact target KDK step on the affine
grid with the exact force and physical U (exact rationals), reset at every step:
a0 = F(q0), w = p0 + (h/2) a0, q1 = q0 + h w, a1 = F(q1), p1 = w + (h/2) a1.
eps_k = |stored - target| for the stages G uses (a0, q1, a1, p1; q0 and p0 are the
stored start, so their eps is 0). G = C_step - R_step is the complete one-step
functional (B6 identity, Drive 1-JizGNYg54c2tSqenbGbo0SLp67vkpepk4P0dnwWZZI D1):
  C_step = E*(q1,p1) - E*(q0,p0) - (h/2)(Phi(q0,p0) + Phi(q1,p1))
  R_step = (h^2/8)(|a1|^2 - |a0|^2) - (1/12) sum_{i<J} V_i U'''(m_i)[d_i^3] - (h^2/4)(Phi(q1,a1) - Phi(q0,a0))
b_n <= sum_k eps_k sup_X |dG/dx_k|, X the box between stored and target stages,
evaluated with outward-rounded binary64 intervals; B_update = upward sum of b_n.
The derivative expressions are fixed here, independent of either reader's output;
no measured G or C - R enters the allowance.
"""
import argparse
import math
import os
import sys
import time
from fractions import Fraction as Q

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as cm  # noqa: E402
import spec  # noqa: E402
from ivl import IV, up_float  # noqa: E402

DR, HH, CC, PI = Q(spec.DR), Q(spec.H), Q(spec.C), Q(spec.PI)
HALF = Q(1, 2)


def radii(n):
    return [(i + HALF) * DR for i in range(n)]


# ---------- exact target step ----------

def exact_force(S, D, r, n_out):
    """Exact affine-grid force on cells 0..n_out (needs S, D on 0..n_out+1)."""
    aS, aD = [], []
    for i in range(n_out + 1):
        inv = 1 / (DR * DR * r[i])
        uSm = -r[0] * S[0] if i == 0 else r[i - 1] * S[i - 1]
        uDm = -r[0] * D[0] if i == 0 else r[i - 1] * D[i - 1]
        lapS = (r[i + 1] * S[i + 1] - 2 * r[i] * S[i] + uSm) * inv
        lapD = (r[i + 1] * D[i + 1] - 2 * r[i] * D[i] + uDm) * inv
        s, d = S[i], D[i]
        aS.append(lapS - (s + s ** 3 / 2 + 3 * s * d * d / 2))
        aD.append(lapD - (-d + 3 * s * s * d / 2 + d ** 3 / 2))
    return aS, aD


def target_step(q0S, q0D, p0S, p0D, top):
    """Exact target stages. q0 and p0 on 0..top+1 (p0 used on 0..top). Returns stages on 0..top-1 (a1, p1) / 0..top."""
    r = radii(top + 2)
    a0S, a0D = exact_force(q0S, q0D, r, top)
    wS = [p + HH / 2 * a for p, a in zip(p0S[:top + 1], a0S)]
    wD = [p + HH / 2 * a for p, a in zip(p0D[:top + 1], a0D)]
    q1S = [q + HH * w for q, w in zip(q0S[:top + 1], wS)]
    q1D = [q + HH * w for q, w in zip(q0D[:top + 1], wD)]
    a1S, a1D = exact_force(q1S, q1D, r, top - 1)
    p1S = [w + HH / 2 * a for w, a in zip(wS, a1S)]
    p1D = [w + HH / 2 * a for w, a in zip(wD, a1D)]
    return {"a0S": a0S, "a0D": a0D, "q1S": q1S, "q1D": q1D,
            "a1S": a1S, "a1D": a1D, "p1S": p1S, "p1D": p1D}


# ---------- exact G (identity check and self-tests only; never sets the allowance) ----------

def G_exact(J, X):
    L = J - 1
    r = radii(J + 1)
    V = [4 * PI * x * x * DR for x in r]

    def g(D):
        return [x - CC for x in D]

    def U(s, gg):
        D = CC + gg
        w = gg * (D + CC) + (CC * CC - 2)
        return s * s / 2 + s ** 4 / 8 + 3 * s * s * D * D / 4 + w * w / 8

    def E(S, D, PS, PD):
        G_ = g(D)
        e = sum(V[i] * ((PS[i] ** 2 + PD[i] ** 2) / 2 + U(S[i], G_[i])) for i in range(J))
        e += sum(2 * PI * r[i] * r[i + 1] * ((S[i + 1] - S[i]) ** 2 + (G_[i + 1] - G_[i]) ** 2) for i in range(J - 1)) / DR
        e += PI * r[L] * r[J] * ((S[J] - S[L]) ** 2 + (G_[J] - G_[L]) ** 2) / DR
        e += PI * (r[L] * (S[L] ** 2 + G_[L] ** 2) + r[J] * (S[J] ** 2 + G_[J] ** 2))
        return e

    def Phi(S, D, vS, vD):
        G_ = g(D)
        return (4 * PI / DR) * ((r[J] * S[J] - r[L] * S[L]) * (r[L] * vS[L] + r[J] * vS[J])
                                + (r[J] * G_[J] - r[L] * G_[L]) * (r[L] * vD[L] + r[J] * vD[J])) / 2

    q0S, q0D, p0S, p0D = X["q0S"], X["q0D"], X["p0S"], X["p0D"]
    q1S, q1D, p1S, p1D = X["q1S"], X["q1D"], X["p1S"], X["p1D"]
    a0S, a0D, a1S, a1D = X["a0S"], X["a0D"], X["a1S"], X["a1D"]
    Cst = (E(q1S, q1D, p1S, p1D) - E(q0S, q0D, p0S, p0D)
           - HH / 2 * (Phi(q0S, q0D, p0S, p0D) + Phi(q1S, q1D, p1S, p1D)))
    n1 = sum(V[i] * (a1S[i] ** 2 + a1D[i] ** 2) for i in range(J))
    n0 = sum(V[i] * (a0S[i] ** 2 + a0D[i] ** 2) for i in range(J))
    cub = Q(0)
    for i in range(J):
        x = q1S[i] - q0S[i]; y = q1D[i] - q0D[i]
        Sm = (q0S[i] + q1S[i]) / 2; Dm = (q0D[i] + q1D[i]) / 2
        cub += V[i] * (3 * Sm * x ** 3 + 9 * Dm * x * x * y + 9 * Sm * x * y * y + 3 * Dm * y ** 3)
    Rst = HH * HH / 8 * (n1 - n0) - cub / 12 - HH * HH / 4 * (Phi(q1S, q1D, a1S, a1D) - Phi(q0S, q0D, a0S, a0D))
    return Cst - Rst


# ---------- interval derivative enclosure ----------

class Consts:
    def __init__(self, J):
        self.J = J
        L = J - 1
        r = radii(J + 1)
        self.r = IV.frac(r)
        self.V = IV.frac([4 * PI * x * x * DR for x in r])
        self.kap = IV.frac([4 * PI * r[k] * r[k + 1] / DR for k in range(J - 1)])
        self.kap_h = IV.frac(2 * PI * r[L] * r[J] / DR)
        self.face_L = IV.frac(2 * PI * r[L])
        self.face_J = IV.frac(2 * PI * r[J])
        self.K4 = IV.frac(4 * PI / DR)
        self.rL = IV.frac(r[L]); self.rJ = IV.frac(r[J])
        self.h = IV.frac(HH); self.h2 = IV.frac(HH * HH)
        self.c = IV.frac(CC)


def _tube(val_J, n):
    """Interval array on cells 0..n-1 from tube values on 0..n-2, zero at the face cell."""
    return IV(np.append(val_J.lo, 0.0), np.append(val_J.hi, 0.0))


def _addLJ(base, k, vL, vJ):
    lo = base.lo.copy(); hi = base.hi.copy()
    sL = IV(lo[k - 1], hi[k - 1]) + vL
    sJ = IV(lo[k], hi[k]) + vJ
    lo[k - 1], hi[k - 1] = sL.lo, sL.hi
    lo[k], hi[k] = sJ.lo, sJ.hi
    return IV(lo, hi)


def grad_G(J, K, B):
    """Interval enclosures of dG/dx on cells 0..J for x in a0, q1, a1, p1 (S and D components).

    B maps 'q0S','q0D','p0S','p0D','a0S','a0D','q1S','q1D','a1S','a1D','p1S','p1D' to IV arrays on 0..J.
    D components enter G through g = D - c, so dG/dD = dG/dg.
    """
    L = J - 1
    half = IV.of(0.5)
    t = slice(0, J)
    q0g = B["q0D"] - K.c
    q1g = B["q1D"] - K.c

    def phiv(qS, qg):
        dS = K.rJ * qS[J] - K.rL * qS[L]
        dg = K.rJ * qg[J] - K.rL * qg[L]
        return {"S": (K.K4 * dS * K.rL * half, K.K4 * dS * K.rJ * half),
                "D": (K.K4 * dg * K.rL * half, K.K4 * dg * K.rJ * half)}

    def phiq(vS, vD):
        sS = K.rL * vS[L] + K.rJ * vS[J]
        sD = K.rL * vD[L] + K.rJ * vD[J]
        return {"S": (-(K.K4 * K.rL * sS * half), K.K4 * K.rJ * sS * half),
                "D": (-(K.K4 * K.rL * sD * half), K.K4 * K.rJ * sD * half)}

    pv1 = phiv(B["q1S"], q1g)
    pv0 = phiv(B["q0S"], q0g)
    pq_p1 = phiq(B["p1S"], B["p1D"])
    pq_a1 = phiq(B["a1S"], B["a1D"])
    V = K.V[t]
    hh2 = K.h * half
    h24 = K.h2 * IV.of(0.25)
    out = {}
    for comp in ("S", "D"):
        p1 = B["p1" + comp][t]; a1 = B["a1" + comp][t]; a0 = B["a0" + comp][t]
        dp1 = _addLJ(_tube(V * p1, J + 1), J, -(hh2 * pv1[comp][0]), -(hh2 * pv1[comp][1]))
        da1 = _addLJ(_tube(-(h24 * V * a1), J + 1), J, h24 * pv1[comp][0], h24 * pv1[comp][1])
        da0 = _addLJ(_tube(h24 * V * a0, J + 1), J, -(h24 * pv0[comp][0]), -(h24 * pv0[comp][1]))
        out["p1" + comp], out["a1" + comp], out["a0" + comp] = dp1, da1, da0

    # dG/dq1 = dE*/dq(q1) - (h/2) Phi_q(p1) + (1/12) V (Km/2 + Kd) [tube] + (h^2/4) Phi_q(a1)
    S1, D1 = B["q1S"], B["q1D"]
    US = S1 + S1 * S1 * S1 * half + IV.of(1.5) * S1 * D1 * D1
    UD = IV.of(1.5) * S1 * S1 * D1 + (D1 * D1 - 2.0) * D1 * half
    x = B["q1S"] - B["q0S"]; y = B["q1D"] - B["q0D"]
    Sm = (B["q0S"] + B["q1S"]) * half; Dm = (B["q0D"] + B["q1D"]) * half
    Km = {"S": IV.of(3.0) * x * x * x + IV.of(9.0) * x * y * y,
          "D": IV.of(9.0) * x * x * y + IV.of(3.0) * y * y * y}
    Kd = {"S": IV.of(9.0) * Sm * x * x + IV.of(18.0) * Dm * x * y + IV.of(9.0) * Sm * y * y,
          "D": IV.of(9.0) * Dm * x * x + IV.of(18.0) * Sm * x * y + IV.of(9.0) * Dm * y * y}
    twelfth = IV.frac(Q(1, 12))
    for comp, field, Ucomp in (("S", S1, US), ("D", q1g, UD)):
        grad = _tube(V * Ucomp[t], J + 1)
        dlt = field[1:J] - field[0:J - 1]              # links k = 0..J-2
        kd = K.kap * dlt
        lo = grad.lo.copy(); hi = grad.hi.copy()
        a = IV(lo[0:J - 1], hi[0:J - 1]) - kd
        lo[0:J - 1], hi[0:J - 1] = a.lo, a.hi
        b = IV(lo[1:J], hi[1:J]) + kd
        lo[1:J], hi[1:J] = b.lo, b.hi
        grad = IV(lo, hi)
        hl = K.kap_h * (field[J] - field[L])
        grad = _addLJ(grad, J, -hl + K.face_L * field[L], hl + K.face_J * field[J])
        grad = _addLJ(grad, J, -(hh2 * pq_p1[comp][0]), -(hh2 * pq_p1[comp][1]))
        grad = _addLJ(grad, J, h24 * pq_a1[comp][0], h24 * pq_a1[comp][1])
        cubic = twelfth * V * (Km[comp][t] * half + Kd[comp][t])
        cub = _tube(cubic, J + 1)
        out["q1" + comp] = grad + cub
    return out


def fsum_up(vals):
    """Upper bound of the exact sum of non-negative binary64 values."""
    s = math.fsum(vals)
    return float(np.nextafter(s, np.inf))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    man, A = cm.load_capture(args.outdir)
    sc = cm.read_json(os.path.join(args.outdir, cm.STAGE_CHECKS))
    if not sc.get("pass"):
        cm.fail("stage checks did not pass; no allowance (INDETERMINATE)")
    t0 = time.time()
    Jmax = max(spec.FACES)
    top = Jmax + 1                       # target a0, q1 on 0..801; a1, p1 on 0..800
    nst = A["q0S"].shape[0]
    consts = {J: Consts(J) for J in spec.FACES}
    VARS = ("a0S", "a0D", "q1S", "q1D", "a1S", "a1D", "p1S", "p1D")
    b = {J: [] for J in spec.FACES}
    eps_max = {J: {v: 0.0 for v in VARS} for J in spec.FACES}
    identity = {}
    for n in range(nst):
        st = {k: [Q(float(v)) for v in A[k][n][:top + 2]] for k in ("q0S", "q0D", "p0S", "p0D")}
        tg = target_step(st["q0S"], st["q0D"], st["p0S"], st["p0D"], top)
        for J in spec.FACES:
            n_c = J + 1
            stored = {v: A[v][n][:n_c] for v in VARS}
            eps, box = {}, {}
            for v in VARS:
                xs = stored[v]
                xt = tg[v][:n_c]
                e_up, lo, hi = [], [], []
                for xh, xo in zip(xs, xt):
                    xq = Q(float(xh))
                    e_up.append(up_float(abs(xq - xo)))
                    tl, th = IV.frac(xo).lo, IV.frac(xo).hi
                    lo.append(min(float(xh), float(tl))); hi.append(max(float(xh), float(th)))
                eps[v] = np.array(e_up)
                box[v] = IV(lo, hi)
                eps_max[J][v] = max(eps_max[J][v], float(eps[v].max()))
            for k in ("q0S", "q0D", "p0S", "p0D"):
                box[k] = IV(A[k][n][:n_c])
            gr = grad_G(J, consts[J], box)
            terms = []
            for v in VARS:
                prod = np.nextafter(eps[v] * gr[v].mag(), np.inf)
                terms.extend(prod.tolist())
            b[J].append(fsum_up(terms))
        if n in (0, nst - 1):
            for J in spec.FACES:
                X = {k: st[k] for k in ("q0S", "q0D", "p0S", "p0D")}
                X.update(tg)
                identity["step%d_J%d" % (n, J)] = (G_exact(J, X) == 0)
    out = {"faces": {}, "capture_npz_sha256": man["npz_sha256"],
           "stage_checks_sha256": cm.sha256_file(os.path.join(args.outdir, cm.STAGE_CHECKS)),
           "identity_G_target_is_zero": identity,
           "method": "exact target step (rationals); eps rounded up; sup|dG/dx| by outward binary64 intervals; upward sums",
           "seconds": round(time.time() - t0, 1)}
    for J in spec.FACES:
        B_up = fsum_up(b[J])
        out["faces"][str(J)] = {"B_update": B_up, "B_update_hex": float.hex(B_up),
                                "b_n": b[J], "eps_max": eps_max[J]}
    out["valid"] = all(identity.values())
    cm.write_json(os.path.join(args.outdir, cm.B_OUT), out)
    print("B_update:", {J: out["faces"][str(J)]["B_update"] for J in spec.FACES}, "identity:", out["valid"])
    if not out["valid"]:
        raise SystemExit(4)


if __name__ == "__main__":
    main()
