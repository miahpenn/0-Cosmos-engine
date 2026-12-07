"""W1 G4 stepping check: the one-job driver (AMENDMENT 1 s5 and s7). Wright, 2026-12-07. Runs in the workflow's
run step only after the host gate, the W1 seven-arm dry load and check C have passed in the same job. Every
piece is this harness's own research/w1_stepcheck/run.py; this file only orders the pieces, reads the reports
and stops. Uses no package outside the stdlib; the pieces run with the gated interpreter given as --python.

Order (a failure or hold at any point stops there and is reported; nothing restarts):
  1. Dry load (zero time steps): saved-state round trip, U and F residuals, must-fails, alpha shift, feeding log.
     Not clean: stop (exit 5).
  2. The 10-step F piece: B2f (feeding, per-caller log) and B2n (registering without substituting), at once;
     score p10. Not PASS: stop (exit 5).
  3. Speed hold point (carried over from W1's r4 s5): elapsed job time plus the slowest 10-step step_wall x 2194
     above 300 min stops before any full arm (exit 5).
  4. The five arms on four lanes: B2u, B2f and B2n each on one CPU; B1u then B1f in turn on the fourth.
  5. score full. Exit 0 = every arm complete and the control holds; 5 = a hold (control mismatch on the W1 CPU
     class, or a feeding hold); 1 = a piece failed or refused. The repair readings are reported either way.
Writes OUT/stepcheck-job.json after every stage.
"""
import argparse
import json
import subprocess
import sys
import threading
import time
from pathlib import Path

LANES = (("B2u",), ("B2f",), ("B2n",), ("B1u", "B1f"))
LONG_STEPS = 2194
HOLD_MIN = 300.0
STOP = 5


class Job:
    def __init__(self, args):
        self.a = args
        self.state = {"stages": [], "stop": None}

    def log(self, stage, **kw):
        self.state["stages"].append({"stage": stage, "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), **kw})
        (self.a.out / "stepcheck-job.json").write_text(json.dumps(self.state, indent=1) + "\n")
        print(stage, json.dumps(kw)[:2000], flush=True)

    def run_py(self, *args):
        return [str(self.a.python), "-I", str(self.a.harness / "research/w1_stepcheck/run.py"), *args]

    def piece(self, mode, out, log_name, *args):
        out.mkdir(parents=True, exist_ok=True)
        return subprocess.Popen(self.run_py(mode, "--out", str(out), *args),
                                stdout=open(out / f"{log_name}.log", "w"), stderr=subprocess.STDOUT)

    def step(self, arm, phase, out):
        return self.piece("step", out, f"{arm}-{phase}", "--arm", arm, "--phase", phase,
                          "--manifest", str(self.a.out / "dryload" / "manifest.json"))

    def lane(self, arms, phase, out, codes):
        for arm in arms:
            codes[f"{arm}-{phase}"] = self.step(arm, phase, out).wait()
            if codes[f"{arm}-{phase}"]:
                break

    def stop(self, code, reason):
        self.state["stop"] = reason
        self.log("stop", reason=reason, exit=code)
        return code

    def go(self):
        out = self.a.out
        # 1. Dry load.
        code = self.piece("dryload", out / "dryload", "dryload").wait()
        try:
            dry = json.loads((out / "dryload" / "dryload.json").read_text())
            summary = {"clean": dry["clean"], "holds": dry["holds"], "problems": dry["refuse_to_start_problems"]}
        except (OSError, ValueError, KeyError) as e:
            summary = {"unreadable": str(e)}
        self.log("dry_load", exit=code, **summary)
        if code != 0 or summary.get("clean") is not True:
            return self.stop(STOP if code == STOP else 1, "dry load not clean")
        # 2. The 10-step F piece.
        pieces = out / "p10"
        procs = {f"{a}-p10": self.step(a, "p10", pieces) for a in ("B2f", "B2n")}
        codes = {k: p.wait() for k, p in procs.items()}
        sc = subprocess.call(self.run_py("score", "--phase", "p10", "--out", str(pieces)),
                             stdout=open(pieces / "score-p10.log", "w"), stderr=subprocess.STDOUT)
        try:
            p10 = json.loads((pieces / "score-p10.json").read_text())
        except (OSError, ValueError):
            p10 = None
        self.log("ten_step_piece", exit_codes=codes, score_exit=sc,
                 verdict=None if p10 is None else p10.get("verdict"),
                 problems=None if p10 is None else p10.get("problems"))
        if any(codes.values()):
            return self.stop(1, "a 10-step piece failed or refused")
        if sc != 0 or p10 is None or p10.get("verdict") != "PASS":
            return self.stop(STOP, "10-step F piece not PASS")
        # 3. Speed hold point.
        walls = {a: p10[a]["step_wall"] for a in ("B2f", "B2n")}
        slowest = max(walls.values())
        elapsed = (time.time() - self.a.job_start) / 60
        projected = LONG_STEPS * slowest / 60
        self.log("speed_hold_point", step_wall_10_step_s=walls, projected_long_lane_min=projected,
                 elapsed_job_min=elapsed, hold_point_min=HOLD_MIN)
        if not elapsed + projected <= HOLD_MIN:
            return self.stop(STOP, f"speed hold point: {elapsed:.0f} + {projected:.0f} min > {HOLD_MIN:.0f}")
        # 4. Five arms on four lanes.
        full = out / "full"
        codes = {}
        threads = [threading.Thread(target=self.lane, args=(arms, "full", full, codes)) for arms in LANES]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.log("full_arms", exit_codes=codes)
        if len(codes) != 5 or any(codes.values()):
            return self.stop(1, "a full arm failed, refused, stopped on a feeding hold or did not start")
        # 5. Score.
        sc = subprocess.call(self.run_py("score", "--phase", "full", "--out", str(full)),
                             stdout=open(full / "score-full.log", "w"), stderr=subprocess.STDOUT)
        try:
            rep = json.loads((full / "score-full.json").read_text())
            self.log("score_full", score_exit=sc, status=rep["status"], problems=rep["problems"],
                     control=rep["control"]["reading"],
                     U=rep["repairs"]["U"]["verdict"], F=rep["repairs"]["F"]["verdict"],
                     F_clean=rep["repairs"]["F"]["CLEAN"], recommendation=rep["recommendation"])
        except (OSError, ValueError, KeyError) as e:
            self.log("score_full", score_exit=sc, readable=False, error=str(e))
            return self.stop(1, "score full missing or unreadable")
        if sc == STOP:
            return self.stop(STOP, "hold: " + "; ".join(rep["problems"]))
        if sc != 0:
            return self.stop(1, f"score full exit {sc}")
        self.state["stop"] = None
        self.log("complete")
        return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--python", type=Path, required=True, help="the gated interpreter")
    p.add_argument("--root", type=Path, required=True, help="directory holding the harness/ checkout")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--job-start", type=float, required=True, help="the job's start, Unix seconds")
    args = p.parse_args()
    args.root = args.root.resolve()
    args.harness = args.root / "harness"
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    sys.exit(Job(args).go())


if __name__ == "__main__":
    main()
