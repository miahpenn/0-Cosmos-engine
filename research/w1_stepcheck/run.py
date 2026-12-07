"""W1 G4 stepping check: harness entry point (Wright, 2026-12-07). Code only until Jeremiah's run go.

DESIGN r2 (Drive 12TTpSNQZxM_sgyjuiLZPAIg9DBotmTDP) with AMENDMENT 1 (Drive 1piZmd4Iz11VdV7fE5UjhpbeH5Dgxmvqu)
and AMENDMENT 2 (Drive 1Jzg49ooQXHBOA1drOpeAnHqUdOjdvg3Q).
Same import root, thread rules and identity checks as the W1 harness (research/w1_lapse_confirm/run.py): engine/
and vendor/ from this harness tree, whose engine/ and vendor/ equal PR #620 head c7a6e2a8.

Modes (python -I research/w1_stepcheck/run.py MODE ..., threads set by the caller):
  dryload --out D                     zero time steps: host profile, trees, closure, inputs, t = 0 checks; the
                                      saved B2n t 0.8235 state loaded, written back and compared bit for bit
                                      before any solve; on t = 0 (H1) and the saved state: the as-coded, U and F
                                      residuals, the two must-fails, the alpha shift, the feeding log. Writes
                                      D/dryload.json and D/manifest.json.
  step --arm X --phase P --out D --manifest M
                                      P = p10 (B2f, B2n register-only: 10 steps) or full (to t 1.6455).
                                      TAKES TIME STEPS: only on Jeremiah's run go.
  score --phase P --out D             p10 or full. Reads records only.
"""
import argparse
import sys
import time
from pathlib import Path

HARNESS_ROOT = Path(__file__).resolve().parents[2]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=("dryload", "step", "score"))
    p.add_argument("--arm", choices=("B1u", "B2u", "B1f", "B2f", "B2n"))
    p.add_argument("--phase", choices=("p10", "full"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--manifest", type=Path)
    args = p.parse_args()
    out = args.out.resolve()
    sys.path.insert(0, str(HARNESS_ROOT))
    from research.w1_lapse_confirm import run as w1run   # noqa: E402
    w1run.bootstrap(HARNESS_ROOT)
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "score":
        from research.w1_stepcheck import score
        if args.phase is None:
            raise SystemExit("--phase is required")
        sys.exit(score.score(out, args.phase))
    from research.w1_stepcheck import arms   # noqa: E402  (after the import root exists)
    if args.mode == "dryload":
        sys.exit(0 if arms.dry_load(out) else 5)
    if args.arm is None or args.phase is None or args.manifest is None:
        raise SystemExit("--arm, --phase and --manifest are required")
    arms.step_arm(args.arm, out, args.manifest.resolve(), args.phase)


if __name__ == "__main__":
    t0 = time.time()
    try:
        main()
    finally:
        print(f"wall {time.time() - t0:.1f} s", flush=True)
