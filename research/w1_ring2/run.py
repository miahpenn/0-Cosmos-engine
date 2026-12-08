"""DESIGN r2 FINAL (FROZEN): ring test of the connection term at dr 0.1 and 0.05 (Lumen, Drive
1OiCh4pM3mT8Su9Gr327RgrehVZcxjm1l, sha256 b90a970d...). Harness entry point, Wright, 2026-12-08. Code only until
Jeremiah's run go. Same import root, thread rules and identity checks as the W1 harness
(research/w1_lapse_confirm/run.py): engine/ and vendor/ from this harness tree (engine c7a6e2a8, vendor d6052d60).

Modes (python -I research/w1_ring2/run.py MODE ..., threads set by the caller):
  dryload --out D                     zero time steps, both grids: t = 0 checks, the engine's own centre lapse
                                      (report only), hold 2 (feeding, F residual, mf1, mf2, slice checksums), hold 3
                                      (the term is really on). Writes D/dryload.json and D/manifest.json.
  step --arm X --phase P --out D --manifest M [--no-wrap]
                                      X in K1 K2 T1 T2 K1x K2x T1x T2x, or A1n (hold 1: ten as-coded steps, no wrap).
                                      P = p10 (10 steps) or full. --no-wrap: hold 4 (K1, p10).
                                      TAKES TIME STEPS: only on Jeremiah's run go.
  score --phase P --out D             P = selfcheck (hold 6), host (hold 1), p10 (holds 4 and 5), full.
                                      Reads records only.
"""
import argparse
import json
import sys
import time
from pathlib import Path

HARNESS_ROOT = Path(__file__).resolve().parents[2]
STEP_ARMS = ("K1", "K2", "T1", "T2", "K1x", "K2x", "T1x", "T2x", "A1n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=("dryload", "step", "score"))
    p.add_argument("--arm", choices=STEP_ARMS)
    p.add_argument("--phase", choices=("p10", "full", "selfcheck", "host"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--no-wrap", action="store_true")
    args = p.parse_args()
    out = args.out.resolve()
    sys.path.insert(0, str(HARNESS_ROOT))
    from research.w1_lapse_confirm import run as w1run   # noqa: E402
    w1run.bootstrap(HARNESS_ROOT)
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "score":
        from research.w1_ring2 import score
        if args.phase == "selfcheck":
            rep = score.self_check()
            (out / "score-selfcheck.json").write_text(json.dumps(rep, indent=1) + "\n")
            print("scorer check", "PASS" if rep["pass"] else "HOLD", rep["checks"], flush=True)
            sys.exit(score.EXIT_OK if rep["pass"] else score.EXIT_HOLD)
        if args.phase == "host":
            sys.exit(score.score_host(out))
        from research.w1_ring2.arms import TERM_SITES   # noqa: E402
        if args.phase == "p10":
            sys.exit(score.score_p10(out, TERM_SITES))
        if args.phase == "full":
            sys.exit(score.score_full(out, TERM_SITES))
        raise SystemExit("--phase is required")
    from research.w1_ring2 import arms   # noqa: E402  (after the import root exists)
    if args.mode == "dryload":
        sys.exit(0 if arms.dry_load(out) else 5)
    if args.arm is None or args.phase not in ("p10", "full") or args.manifest is None:
        raise SystemExit("--arm, --phase (p10 or full) and --manifest are required")
    arms.step_arm(args.arm, out, args.manifest.resolve(), args.phase, wrap=not args.no_wrap and args.arm != "A1n")


if __name__ == "__main__":
    t0 = time.time()
    try:
        main()
    finally:
        print(f"wall {time.time() - t0:.1f} s", flush=True)
