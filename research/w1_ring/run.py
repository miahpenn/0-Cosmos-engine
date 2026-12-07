"""W1 ring convergence test at dr 0.025 with the G4' no-ring lanes: harness entry point (Wright, 2026-12-07).
Code only until Jeremiah's run go.

DESIGN r1 (Drive 16obhsj305ud3dQT2ELMxtB1pt766kb86) with AMENDMENT 1 (Drive 1yktTWGFRS90mGXU_h9PQJfnbeTUbOe3L);
G4' DRAFT r3 with its Amendment 1 (Drive 1-3Srr7DBrKrZKJ0ku8xhtARlOKWRhp11). Same import root, thread rules and
identity checks as the W1 harness (research/w1_lapse_confirm/run.py): engine/ and vendor/ from this harness tree,
whose engine/ and vendor/ equal PR #620 head c7a6e2a8 and vendor d6052d60.

Modes (python -I research/w1_ring/run.py MODE ..., threads set by the caller):
  dryload --out D                     zero time steps: host profile, trees, closure, inputs; the ring's t = 0
                                      state at dr 0.025 (check C against #591's dr 0.025 trace; as coded, U and F
                                      residuals; both must-fails under F; the alpha watch's band); the G4' t = 0
                                      state at dr 0.05 and the alpha = 1 flag's. Writes D/dryload.json and
                                      D/manifest.json.
  step --arm X --phase P --out D --manifest M
                                      X in R1f R2f B1 B2 B1c B2c; P = p10 (10 steps) or full.
                                      TAKES TIME STEPS: only on Jeremiah's run go.
  score --phase P --out D [--other D2]
                                      P = selfcheck (DESIGN r1 s5 hold 4), p10 (hold 3), flag (B2 against the
                                      stepping check's B2f in D2), onoff (the ring's p10 in D2 against D), full.
                                      Reads records only.
"""
import argparse
import json
import sys
import time
from pathlib import Path

HARNESS_ROOT = Path(__file__).resolve().parents[2]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=("dryload", "step", "score"))
    p.add_argument("--arm", choices=("R1f", "R2f", "B1", "B2", "B1c", "B2c"))
    p.add_argument("--phase", choices=("p10", "full", "selfcheck", "flag", "onoff"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--other", type=Path)
    args = p.parse_args()
    out = args.out.resolve()
    sys.path.insert(0, str(HARNESS_ROOT))
    from research.w1_lapse_confirm import run as w1run   # noqa: E402
    w1run.bootstrap(HARNESS_ROOT)
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "score":
        from research.w1_ring import score
        if args.phase == "selfcheck":
            rep = score.self_check()
            (out / "score-selfcheck.json").write_text(json.dumps(rep, indent=1) + "\n")
            print("scorer check", "PASS" if rep["pass"] else "HOLD", flush=True)
            sys.exit(score.EXIT_OK if rep["pass"] else score.EXIT_HOLD)
        if args.phase == "p10":
            sys.exit(score.score_p10(out))
        if args.phase in ("flag", "onoff"):
            if args.other is None:
                raise SystemExit("--other is required")
            other = args.other.resolve()
            sys.exit(score.score_flag(out, other) if args.phase == "flag" else score.score_onoff(other, out))
        if args.phase == "full":
            sys.exit(score.score_full(out))
        raise SystemExit("--phase is required")
    from research.w1_ring import arms   # noqa: E402  (after the import root exists)
    if args.mode == "dryload":
        sys.exit(0 if arms.dry_load(out) else 5)
    if args.arm is None or args.phase not in ("p10", "full") or args.manifest is None:
        raise SystemExit("--arm, --phase (p10 or full) and --manifest are required")
    arms.step_arm(args.arm, out, args.manifest.resolve(), args.phase)


if __name__ == "__main__":
    t0 = time.time()
    try:
        main()
    finally:
        print(f"wall {time.time() - t0:.1f} s", flush=True)
