"""Q3a dry-control: R reader (r3 sec 4), exact rationals, point intervals.

R_J = h^2 (H_J,end - H_J,start) - (1/12) sum_n sum_{i<J} V_i (3 Sm x^3 + 9 Dm x^2 y + 9 Sm x y^2 + 3 Dm y^3),
H_J(q, a) = sum_{i<J} V_i |a_i|^2 / 8 - Phi_J(q, a) / 4, with the actual cached accelerations,
(x, y) = exact represented differences (dS, dg) and arithmetic midpoints Sm, Dm.
Affine target radii r_i = (i+1/2) dr, V_i = 4 pi r_i^2 dr. Written separately from reader C.
"""
import argparse
import os
import sys
from fractions import Fraction as Q

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as cm  # noqa: E402
import spec  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    man, A = cm.load_capture(args.outdir)
    sc = cm.read_json(os.path.join(args.outdir, cm.STAGE_CHECKS))
    if not sc.get("pass"):
        cm.fail("stage checks did not pass; update fidelity invalid (INDETERMINATE)")

    dr, h, c, pi = Q(spec.DR), Q(spec.H), Q(spec.C), Q(spec.PI)
    Jmax = max(spec.FACES)
    rad = [(i + Q(1, 2)) * dr for i in range(Jmax + 1)]
    vol = [4 * pi * x * x * dr for x in rad]
    nst = A["q0S"].shape[0]

    def col(name, n, upto):
        return [Q(float(v)) for v in A[name][n][:upto]]

    def H(J, qS, qD, aS, aD):
        L = J - 1
        kin = sum(vol[i] * (aS[i] * aS[i] + aD[i] * aD[i]) for i in range(J)) / 8
        gJ, gL = qD[J] - c, qD[L] - c
        flux = (4 * pi / dr) * ((rad[J] * qS[J] - rad[L] * qS[L]) * (rad[L] * aS[L] + rad[J] * aS[J])
                                + (rad[J] * gJ - rad[L] * gL) * (rad[L] * aD[L] + rad[J] * aD[J])) / 2
        return kin - flux / 4

    up = Jmax + 1
    b = {k: col(k, 0, up) for k in ("q0S", "q0D", "a0S", "a0D")}
    e = {k: col(k, nst - 1, up) for k in ("q1S", "q1D", "a1S", "a1D")}

    cub = {J: Q(0) for J in spec.FACES}
    cub_step = {J: [] for J in spec.FACES}
    for n in range(nst):
        S0, D0 = col("q0S", n, Jmax), col("q0D", n, Jmax)
        S1, D1 = col("q1S", n, Jmax), col("q1D", n, Jmax)
        run = Q(0)
        part = {}
        for i in range(Jmax):
            x = S1[i] - S0[i]
            y = D1[i] - D0[i]
            Sm = (S0[i] + S1[i]) / 2
            Dm = (D0[i] + D1[i]) / 2
            run += vol[i] * (3 * Sm * x ** 3 + 9 * Dm * x * x * y + 9 * Sm * x * y * y + 3 * Dm * y ** 3)
            if i + 1 in spec.FACES:
                part[i + 1] = run
        for J in spec.FACES:
            cub[J] += part[J]
            cub_step[J].append(part[J])

    out = {"faces": {}, "capture_npz_sha256": man["npz_sha256"],
           "stage_checks_sha256": cm.sha256_file(os.path.join(args.outdir, cm.STAGE_CHECKS)),
           "arithmetic": "exact rationals (point intervals)"}
    live = man.get("live_summaries_binary64", {})
    for J in spec.FACES:
        Hb = H(J, b["q0S"], b["q0D"], b["a0S"], b["a0D"])
        He = H(J, e["q1S"], e["q1D"], e["a1S"], e["a1D"])
        endpoint = h * h * (He - Hb)
        cubic = cub[J] / 12
        R = endpoint - cubic
        lv = live.get(str(J), {})
        recon = {}
        if lv:
            recon = {"H_start_abs_diff": abs(float(Hb) - lv["H_start"]),
                     "H_end_abs_diff": abs(float(He) - lv["H_end"]),
                     "cubic_max_abs_diff": max(abs(float(x) - y) for x, y in zip(cub_step[J], lv["cubic_tube_sum_per_step"])),
                     "note": "report-only: live binary64 summaries use runtime radii"}
        out["faces"][str(J)] = {
            "R": cm.frac_str(R), "R_float": float(R),
            "endpoint_term": cm.frac_str(endpoint), "endpoint_term_float": float(endpoint),
            "cubic_term": cm.frac_str(cubic), "cubic_term_float": float(cubic),
            "H_start_float": float(Hb), "H_end_float": float(He),
            "live_reconstruction_check": recon}
    cm.write_json(os.path.join(args.outdir, cm.R_OUT), out)
    print("R written:", {J: out["faces"][str(J)]["R_float"] for J in spec.FACES})


if __name__ == "__main__":
    main()
