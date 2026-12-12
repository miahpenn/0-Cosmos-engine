"""Q3a dry-control: C reader (r3 sec 4), exact rationals, point intervals.

C_J = E*_J(end) - E*_J(start) - sum_n (h/2) (Phi_J(q_n, p_n) + Phi_J(q_{n+1}, p_{n+1})).
E*_J = kinetic over i<J + U over i<J (physical U, shifted form) + interior links
2 pi r_i r_{i+1} |q_{i+1}-q_i|^2 / dr for i = 0..J-2 + half the straddling link
pi r_L r_J |q_J - q_L|^2 / dr + face storage pi (r_L |q_L|^2 + r_J |q_J|^2), q = (S, g), g = D - c.

The single declared reader change (A1 sec 1, A2 C3 item 3): with --omit-fs-end, the
S part of the face storage, pi (r_L S_L^2 + r_J S_J^2), is left out of E*_J(end) at each
scored face. Nothing else differs. Both reads require the seal written before either.
"""
import argparse
import os
import sys
from fractions import Fraction as Q

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as cm  # noqa: E402
import seal as sealmod  # noqa: E402
import spec  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--omit-fs-end", action="store_true")
    args = ap.parse_args()
    seal = sealmod.verify(args.outdir)          # stops unless every sealed file matches
    man, A = cm.load_capture(args.outdir)

    dr, h, c, pi = Q(spec.DR), Q(spec.H), Q(spec.C), Q(spec.PI)
    Jmax = max(spec.FACES)
    r = [(i + Q(1, 2)) * dr for i in range(Jmax + 1)]
    V = [4 * pi * ri * ri * dr for ri in r]
    nst = A["q0S"].shape[0]

    def state(k):
        """Boundary k state (S, g, P_S, P_D) on cells 0..Jmax as exact rationals."""
        if k < nst:
            names = ("q0S", "q0D", "p0S", "p0D"); n = k
        else:
            names = ("q1S", "q1D", "p1S", "p1D"); n = nst - 1
        S, D, PS, PD = ([Q(float(v)) for v in A[nm][n][:Jmax + 1]] for nm in names)
        return S, [x - c for x in D], PS, PD

    def U(S, g):
        D = c + g
        w = g * (D + c) + (c * c - 2)          # D^2 - 2 in shifted form
        return S * S / 2 + S ** 4 / 8 + 3 * S * S * D * D / 4 + w * w / 8

    def estar(J, st):
        S, g, PS, PD = st
        L = J - 1
        kin = sum(V[i] * (PS[i] * PS[i] + PD[i] * PD[i]) for i in range(J)) / 2
        pot = sum(V[i] * U(S[i], g[i]) for i in range(J))
        links = sum(2 * pi * r[i] * r[i + 1] * ((S[i + 1] - S[i]) ** 2 + (g[i + 1] - g[i]) ** 2)
                    for i in range(J - 1)) / dr
        half = pi * r[L] * r[J] * ((S[J] - S[L]) ** 2 + (g[J] - g[L]) ** 2) / dr
        face_S = pi * (r[L] * S[L] ** 2 + r[J] * S[J] ** 2)
        face_g = pi * (r[L] * g[L] ** 2 + r[J] * g[J] ** 2)
        return {"kinetic": kin, "U": pot, "links": links, "half_link": half,
                "face_S": face_S, "face_g": face_g}

    def phi(J, st):
        S, g, PS, PD = st
        L = J - 1
        return (4 * pi / dr) * ((r[J] * S[J] - r[L] * S[L]) * (r[L] * PS[L] + r[J] * PS[J])
                                + (r[J] * g[J] - r[L] * g[L]) * (r[L] * PD[L] + r[J] * PD[J])) / 2

    states = [state(k) for k in range(nst + 1)]
    out = {"omit_fs_end": bool(args.omit_fs_end), "faces": {}, "seal_sha256": seal["seal_sha256"],
           "arithmetic": "exact rationals (point intervals)"}
    for J in spec.FACES:
        Eb = estar(J, states[0])
        Ee = estar(J, states[nst])
        fl = [phi(J, s) for s in states]
        trap = sum(h / 2 * (fl[k] + fl[k + 1]) for k in range(nst))
        end_total = sum(Ee.values())
        omitted = Q(0)
        if args.omit_fs_end:
            omitted = Ee["face_S"]               # the one declared change
            end_total -= omitted
        Cval = end_total - sum(Eb.values()) - trap
        out["faces"][str(J)] = {
            "C": cm.frac_str(Cval), "C_float": float(Cval),
            "omitted_term": cm.frac_str(omitted), "omitted_term_float": float(omitted),
            "E_start_parts_float": {k: float(v) for k, v in Eb.items()},
            "E_end_parts_float": {k: float(v) for k, v in Ee.items()},
            "flux_trapezoid_float": float(trap)}
    path = os.path.join(args.outdir, cm.C_OMIT if args.omit_fs_end else cm.C_INTACT)
    cm.write_json(path, out)
    print("C written (%s):" % ("omit F_S,end" if args.omit_fs_end else "intact"),
          {J: out["faces"][str(J)]["C_float"] for J in spec.FACES})


if __name__ == "__main__":
    main()
