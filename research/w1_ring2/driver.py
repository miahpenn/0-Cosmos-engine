"""DESIGN r2 FINAL (FROZEN): ring test of the connection term at dr 0.1 and 0.05: the one-job driver. Wright,
2026-12-08. Runs in the workflow's run step only after the host gate, the W1 seven-arm dry load and check C have
passed in the same job. Every piece is research/w1_ring2/run.py; this file only orders the pieces, reads the reports
and stops. Stdlib only; the pieces run with the gated interpreter given as --python.

Order (s3: any miss stops the job before the arms; nothing restarts):
  1. Hold 6, scorer check on A1n and A2n.
  2. Dry load (zero steps, both grids): t = 0 checks, hold 2, hold 3, the engine's centre lapse (report only).
  3. Hold 1, host check: ten as-coded A1n steps against A1n-full.json rows 1-10, bit for bit.
  4. Holds 4 and 5: ten steps of every arm on the four lanes as in the full run, then K1 ten steps with no wrap;
     zero feeding holds, the term's call sites all on the named list, K1 wrap-off equal to no-wrap bit for bit.
  5. Speed hold (s1): elapsed job time plus the longest lane (each arm's steps x its 10-step step_wall, summed per
     lane) above 300 min stops before any full arm. The window is not shortened.
  6. Four lanes: K2 | T2 | K1, K2x, K1x | T1, T2x, T1x.
  7. Score full: every s2 line, the run reading.
The G4' arms are not part of this design and are not run (s5: Duet may allow them in the build read).
Exit 0 = every arm complete and scored; 5 = a hold or stop; 1 = a piece failed or refused.
Writes OUT/ring2-job.json after every stage.
"""
import argparse
import json
import subprocess
import sys
import threading
import time
from pathlib import Path

STEPS = {"K1": 1400, "K2": 2800, "T1": 1400, "T2": 2800, "K1x": 700, "K2x": 1400, "T1x": 700, "T2x": 1400}
LANES = (("K2",), ("T2",), ("K1", "K2x", "K1x"), ("T1", "T2x", "T1x"))
HOLD_MIN = 300.0
STOP = 5


class Job:
    def __init__(self, args):
        self.a = args
        self.state = {"stages": [], "stop": None}
        self.lock = threading.Lock()

    def log(self, stage, **kw):
        with self.lock:
            self.state["stages"].append({"stage": stage, "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                         "elapsed_min": round(self.elapsed(), 2), **kw})
            (self.a.out / "ring2-job.json").write_text(json.dumps(self.state, indent=1) + "\n")
        print(stage, json.dumps(kw)[:2000], flush=True)

    def elapsed(self):
        return (time.time() - self.a.job_start)/60

    def run_py(self, *args):
        return [str(self.a.python), "-I", str(self.a.harness / "research/w1_ring2/run.py"), *args]

    def piece(self, mode, out, log_name, *args):
        out.mkdir(parents=True, exist_ok=True)
        return subprocess.Popen(self.run_py(mode, "--out", str(out), *args),
                                stdout=open(out / f"{log_name}.log", "w"), stderr=subprocess.STDOUT)

    def step(self, arm, phase, out, *extra):
        tag = f"{arm}-{phase}" + ("-nowrap" if "--no-wrap" in extra else "")
        return self.piece("step", out, tag, "--arm", arm, "--phase", phase,
                          "--manifest", str(self.a.out / "dryload" / "manifest.json"), *extra)

    def score(self, phase, out):
        out.mkdir(parents=True, exist_ok=True)
        code = subprocess.call(self.run_py("score", "--phase", phase, "--out", str(out)),
                               stdout=open(out / f"score-{phase}.log", "w"), stderr=subprocess.STDOUT)
        try:
            rep = json.loads((out / f"score-{phase}.json").read_text())
        except (OSError, ValueError):
            rep = None
        return code, rep

    def stop(self, code, reason):
        self.state["stop"] = reason
        self.log("stop", reason=reason, exit=code)
        return code

    @staticmethod
    def wall(path):
        try:
            return json.loads(Path(path).read_text())["step_wall"]
        except (OSError, ValueError, KeyError):
            return None

    def lanes(self, phase, out):
        """Runs the four lanes at once, each lane's arms in turn; a failed arm ends its lane."""
        codes = {}

        def lane(arms):
            for arm in arms:
                codes[arm] = self.step(arm, phase, out).wait()
                if codes[arm]:
                    return
        threads = [threading.Thread(target=lane, args=(arms,)) for arms in LANES]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        return codes

    def go(self):
        out = self.a.out
        # 1. Hold 6.
        code, rep = self.score("selfcheck", out / "selfcheck")
        self.log("hold_6_scorer_check", exit=code, passed=None if rep is None else rep["pass"],
                 checks=None if rep is None else rep["checks"])
        if code != 0 or rep is None or rep["pass"] is not True:
            return self.stop(STOP, "hold 6: scorer check not as written")
        # 2. Dry load.
        code = self.piece("dryload", out / "dryload", "dryload").wait()
        try:
            d = json.loads((out / "dryload" / "dryload.json").read_text())
            summary = {"clean": d["clean"], "holds": d["holds"], "problems": d["refuse_to_start_problems"],
                       "engine_centre_lapse_report_only": {k: v["engine_centre_lapse_as_coded_t0_report_only"]
                                                           for k, v in d["grids"].items()}}
        except (OSError, ValueError, KeyError) as e:
            summary = {"unreadable": str(e)}
        self.log("dry_load_holds_2_3", exit=code, **summary)
        if code or summary.get("clean") is not True:
            return self.stop(STOP if code in (0, STOP) else 1, "dry load not clean")
        # 3. Hold 1.
        host = out / "host"
        code = self.step("A1n", "p10", host).wait()
        sc, rep = self.score("host", host)
        self.log("hold_1_host_check", exit=code, score_exit=sc, verdict=None if rep is None else rep["verdict"],
                 problems=None if rep is None else rep["problems"])
        if code:
            return self.stop(1, "the host-check piece failed or refused")
        if sc != 0 or rep is None or rep["verdict"] != "PASS":
            return self.stop(STOP, "hold 1: host check not bit for bit")
        # 4. Holds 4 and 5.
        p10 = out / "p10"
        codes = self.lanes("p10", p10)
        codes["K1-nowrap"] = self.step("K1", "p10", p10, "--no-wrap").wait()
        sc, rep = self.score("p10", p10)
        self.log("holds_4_5_ten_steps", exit_codes=codes, score_exit=sc,
                 verdict=None if rep is None else rep["verdict"], problems=None if rep is None else rep["problems"])
        if any(codes.values()) or len(codes) != len(STEPS) + 1:
            return self.stop(1, "a 10-step piece failed or refused")
        if sc != 0 or rep is None or rep["verdict"] != "PASS":
            return self.stop(STOP, "holds 4 and 5 not PASS")
        # 5. Speed hold.
        walls = {a: self.wall(p10 / f"{a}-p10.json") for a in STEPS}
        if None in walls.values():
            return self.stop(1, "a 10-step step_wall is missing")
        lane_min = {" ".join(arms): sum(STEPS[a]*walls[a] for a in arms)/60 for arms in LANES}
        elapsed = self.elapsed()
        self.log("speed_hold_point", step_wall_10_step_s=walls, projected_lane_min=lane_min,
                 elapsed_job_min=elapsed, hold_point_min=HOLD_MIN)
        if not elapsed + max(lane_min.values()) <= HOLD_MIN:
            return self.stop(STOP, f"speed hold point: {elapsed:.0f} + {max(lane_min.values()):.0f} min > "
                                   f"{HOLD_MIN:.0f}")
        # 6. Four lanes.
        full = out / "full"
        codes = self.lanes("full", full)
        self.log("full_arms", exit_codes=codes)
        # 7. Score (read even when an arm failed; the lines need all eight).
        sc, rep = self.score("full", full)
        if rep is None:
            self.log("score_full", score_exit=sc, readable=False)
            return self.stop(1, "score full missing or unreadable")
        lines = rep.get("lines", {})
        self.log("score_full", score_exit=sc, status=rep["status"], problems=rep["problems"],
                 run_reading=lines.get("run_reading"), lines_met=lines.get("lines_met"),
                 control=lines.get("control", {}).get("reading"), G3=lines.get("G3", {}).get("reading"),
                 E1_E0=lines.get("E1_E0", {}).get("T_reading"), Ebar=lines.get("Ebar_factor", {}).get("reading"),
                 C=lines.get("C", {}).get("reading"))
        if any(codes.values()) or len(codes) != len(STEPS):
            return self.stop(1, "a full arm failed, refused or stopped on a feeding hold")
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
