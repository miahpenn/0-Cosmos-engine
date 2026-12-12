"""Q3a dry-control: scoring (A2 C3), read only after the seal and both C reads.

Per face J in (300, 800), with exact rationals (point intervals):
  intact:  Delta  = C  - R ; PASS if |Delta| <= B, FAIL otherwise (a point cannot straddle).
  omitted: Delta' = C' - R ; the one change drops F_S,end = pi (r_L S_L^2 + r_J S_J^2) at the
           end endpoint, so the predeclared direction is negative.
  Checks before reading the omitted case:
    - intact PASS at that face (otherwise the face is INDETERMINATE as a control);
    - C' - C == -F_S,end exactly, F_S,end recomputed here from the sealed end state;
    - F_S,end >= the A2 C1 floor for that face;
    - the end S at cells L, J lies in the declaration interval (paper bound, Sec 3).
  The omission is DETECTED at the face when sup[Delta'] + B < 0, i.e. Delta' < -B.
  Reported: sup[Delta'] + B (negative when detected), and F_S,end against the floor.
Overall: DETECTED at both faces with every check held -> CONTROL DETECTS;
any face FAIL on the intact read -> FIXTURE FAIL; anything else -> INDETERMINATE.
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
    args = ap.parse_args()
    seal = sealmod.verify(args.outdir)
    man, A = cm.load_capture(args.outdir)
    Rj = cm.read_json(os.path.join(args.outdir, cm.R_OUT))
    Bj = cm.read_json(os.path.join(args.outdir, cm.B_OUT))
    Ci = cm.read_json(os.path.join(args.outdir, cm.C_INTACT))
    Co = cm.read_json(os.path.join(args.outdir, cm.C_OMIT))
    for cj, flag in ((Ci, False), (Co, True)):
        if cj.get("seal_sha256") != seal["seal_sha256"] or bool(cj.get("omit_fs_end")) != flag:
            cm.fail("C read does not bind this seal or has the wrong mode")
    if not Bj.get("valid"):
        cm.fail("B_update not valid (INDETERMINATE)")

    dr, pi = Q(spec.DR), Q(spec.PI)
    nst = A["q0S"].shape[0]
    if nst != spec.N_STEPS:
        cm.fail("capture has %d steps, declared %d" % (nst, spec.N_STEPS))
    s_lo = Q(spec.S_END_LO) - Q(spec.S_ROUND)
    s_hi = Q(spec.S_END_HI) + Q(spec.S_ROUND)
    faces, labels = {}, []
    for J in spec.FACES:
        L = J - 1
        rL, rJ = (L + Q(1, 2)) * dr, (J + Q(1, 2)) * dr
        SL = Q(float(A["q1S"][nst - 1][L]))
        SJ = Q(float(A["q1S"][nst - 1][J]))
        F = pi * (rL * SL * SL + rJ * SJ * SJ)
        R = cm.frac_parse(Rj["faces"][str(J)]["R"])
        B = Q(Bj["faces"][str(J)]["B_update"])
        C = cm.frac_parse(Ci["faces"][str(J)]["C"])
        Cp = cm.frac_parse(Co["faces"][str(J)]["C"])
        d, dp = C - R, Cp - R
        intact = "PASS" if abs(d) <= B else "FAIL"
        shift_ok = (Cp - C == -F)
        floor_ok = F >= Q(spec.F_FLOOR[J])
        state_ok = all(s_lo <= s <= s_hi for s in (SL, SJ))
        margin = dp + B                                  # sup[Delta'] + B for a point
        if intact != "PASS":
            omit = "INDETERMINATE (intact read did not pass)"
        elif not (shift_ok and floor_ok and state_ok):
            omit = "INDETERMINATE (precondition failed)"
        else:
            omit = "DETECTED" if margin < 0 else ("NOT DETECTED" if dp > B else "INDETERMINATE")
        labels.append((intact, omit))
        faces[str(J)] = {
            "intact": intact, "Delta_float": float(d), "B_update": float(B),
            "abs_Delta_over_B": float(abs(d) / B) if B else None,
            "omitted": omit, "Delta_omit_float": float(dp), "sup_Delta_omit_plus_B": float(margin),
            "F_S_end": float(F), "F_floor": spec.F_FLOOR[J], "F_meets_floor": floor_ok,
            "shift_equals_minus_F": shift_ok, "S_end_L": float(SL), "S_end_J": float(SJ),
            "S_end_in_declared_interval": state_ok}
    if all(i == "PASS" and o == "DETECTED" for i, o in labels):
        overall = "CONTROL DETECTS"
    elif any(i == "FAIL" for i, _ in labels):
        overall = "FIXTURE FAIL"
    else:
        overall = "INDETERMINATE"
    out = {"overall": overall, "faces": faces, "seal_sha256": seal["seal_sha256"],
           "capture_npz_sha256": man["npz_sha256"]}
    cm.write_json(os.path.join(args.outdir, cm.VERDICT), out)
    print("verdict:", overall)
    for J in spec.FACES:
        f = faces[str(J)]
        print("  J%d intact %s, omitted %s, sup[D']+B %.6g, F_S,end %.6g (floor %s)"
              % (J, f["intact"], f["omitted"], f["sup_Delta_omit_plus_B"], f["F_S_end"], f["F_floor"]))


if __name__ == "__main__":
    main()
