"""W1 lapse fourth-order confirming run: harness (Wright, 2026-12-06). Code only until each step's go.

Design 1Zp1Yxa45Hz14Hd4I_hdQIzqXratvYuFtbHAvLfxcvOE with AMENDMENTS 1-4 and PRERUN template r7. Gates: gates.py
(G4 with his option (b) floor). Identity and refuse-to-start checks: identity.py.

Arms (dr 0.05, open edge, eight-node start, KO off, PIRK, the A6 initial slices):
  A1n = A1'  new rows, ring,    dt 1.5e-3, 2194 steps     A1o  old rows, ring,    dt 1.5e-3, 10 steps (P2', G0')
  A2n = A2'  new rows, ring,    dt 7.5e-4, 4388 steps     B1o  old rows, control, dt 1.5e-3, 2194 steps
  B1n = B1'  new rows, control, dt 1.5e-3, 2194 steps     B2o  old rows, control, dt 7.5e-4, 4388 steps
  B2n = B2'  new rows, control, dt 7.5e-4, 4388 steps
New rows: engine/ and vendor/ from this harness tree (its engine/ and vendor/ equal PR #620 head c7a6e2a8).
Old rows: engine/ and vendor/ from a clean worktree of main 24891528 (--engine-tree). Research files always from
this harness tree (AMENDMENT-4 s3).

Modes (python -I research/w1_lapse_confirm/run.py MODE ..., cwd anywhere; threads set by the caller):
  dryload  --arm X --engine-tree T --out D   zero time steps: profile, trees, closure, inputs, t = 0 state,
                                             t = 0 lapse solve with both row sets, R5. Writes D/dryload-X.json.
  manifest --out D                           checks the seven dry-load files agree and are clean; writes
                                             D/manifest.json (harness commit, harness file sha256, H1 profile).
  step     --arm X --engine-tree T --out D --manifest M --phase P [--tag S]
           P = p2 (A1o, 10 steps), p3 (A1n, 10 steps), short (to t 0.03, scratch), full (the arm's span).
           --probe on|off is required. off (p2 only, AMENDMENT-5 s4) never attaches the lapse probe and writes
           A1o-p2[-S]-probeoff; P2' run1 (probe on) is the other half of that check.
           Refuses to start unless the manifest is clean and profile, boot_id, trees and harness file sha256
           are unchanged since the dry load. TAKES TIME STEPS: only on Jeremiah's go for that phase.
  score    --out D --phase P                 P = p2 (P2' and G0 legacy hold point), probe (AMENDMENT-5 s4: P2' run1
                                             against the probe-off run, bit for bit), p3 (G0'), full (G2, G3, G4
                                             and diagnostics). Reads records only.
"""
import argparse
import json
import os
import sys
import tempfile
import time
from pathlib import Path

HARNESS_ROOT = Path(__file__).resolve().parents[2]
THREADS = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
           "OPENBLAS_CORETYPE": None, "NPY_DISABLE_CPU_FEATURES": None}
DR, END, SHORT_END = 0.05, 3.291, 0.03
ARMS = {  # name: (rows, field, divisor, steps of its span)
    "A1n": ("new", "A", 1, 2194), "A2n": ("new", "A", 2, 4388), "B1n": ("new", "B", 1, 2194),
    "B2n": ("new", "B", 2, 4388), "A1o": ("old", "A", 1, 10), "B1o": ("old", "B", 1, 2194),
    "B2o": ("old", "B", 2, 4388),
}
PHASE_ARMS = {"p2": {"A1o"}, "p3": {"A1n"}, "short": set(ARMS) - {"A1o"}, "full": set(ARMS) - {"A1o"}}
DENSE_STRIDE = {1: 22, 2: 44}
DENSE_CELLS = 16
FAR_CELL = 600
CENTRE_FIELDS = ("K", "alpha", "X", "a", "b", "Aa", "Lambda")


def bootstrap(engine_tree):
    """Isolated interpreter, threads as recorded, engine from the arm's tree, research from this harness tree."""
    if not sys.flags.isolated:
        raise SystemExit("run with python -I")
    bad = {k: os.environ.get(k) for k, v in THREADS.items() if os.environ.get(k) != v}
    if bad:
        raise SystemExit(f"thread variables not as recorded: {bad}")
    engine_tree = Path(engine_tree).resolve()
    root = Path(tempfile.mkdtemp(prefix="w1-import-"))
    (root / "engine").symlink_to(engine_tree / "engine")
    sys.path[:0] = [str(root), str(HARNESS_ROOT)]
    os.chdir(HARNESS_ROOT)
    return engine_tree


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=("dryload", "manifest", "step", "score"))
    p.add_argument("--arm", choices=tuple(ARMS))
    p.add_argument("--engine-tree", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--phase", choices=("p2", "probe", "p3", "short", "full"))
    p.add_argument("--probe", choices=("on", "off"))
    p.add_argument("--tag", default="")
    args = p.parse_args()
    out = args.out.resolve()
    if args.mode in ("dryload", "step"):
        if args.arm is None or args.engine_tree is None:
            raise SystemExit("--arm and --engine-tree are required")
        engine_tree = bootstrap(args.engine_tree)
    else:
        bootstrap(HARNESS_ROOT)
        engine_tree = None
    from research.w1_lapse_confirm import arms  # noqa: E402  (after the import root exists)
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "dryload":
        arms.dry_load(args.arm, engine_tree, out)
    elif args.mode == "manifest":
        arms.make_manifest(out)
    elif args.mode == "step":
        if args.phase is None or args.manifest is None or args.probe is None:
            raise SystemExit("--phase, --manifest and --probe are required")
        if args.phase == "probe":
            raise SystemExit("probe is a score phase; step it as --phase p2 --probe off")
        if args.arm not in PHASE_ARMS[args.phase]:
            raise SystemExit(f"arm {args.arm} is not part of phase {args.phase}")
        arms.step_arm(args.arm, engine_tree, out, args.manifest.resolve(), args.phase, args.tag,
                      probe_on=args.probe == "on")
    else:
        from research.w1_lapse_confirm import score
        if args.phase is None:
            raise SystemExit("--phase is required")
        score.score(out, args.phase)


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"wall {time.time() - t0:.1f} s", flush=True)
