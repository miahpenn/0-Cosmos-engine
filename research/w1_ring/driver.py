"""W1 ring convergence test with the G4' lanes: the one-job driver. Wright, 2026-12-07. Runs in the workflow's run
step only after the host gate, the W1 seven-arm dry load and check C have passed in the same job. Every piece is
this harness's own research/w1_ring/run.py (and, for the flag check, research/w1_stepcheck/run.py as run on
2026-12-07); this file only orders the pieces, reads the reports and stops. Stdlib only; the pieces run with the
gated interpreter given as --python.

Order (a failure or hold at any point stops there and is reported; nothing restarts):
  1. Scorer check (DESIGN r1 s5 hold 4): the dr 0.05 arms read R = 1 and FAIL, and PASS divided by 16.
  2. Ring dry load at dr 0.025 (hold 1) and the stepping check's own dry load (for the flag check). Not clean: stop.
  3. Ten steps of R1f and R2f at once, the two ring lanes as in the full run (hold 3). Not PASS: stop.
  4. Flag check (G4' r3 s4): B2 (alpha = 1 flag present, off) and the stepping check's B2f, 10 steps each, at
     once; bit for bit. Not PASS: stop.
  5. Duet's on/off check: R1f and R2f 10 steps again, with the four G4' 10-step pieces running alongside; the ring
     pieces must equal step 3's bit for bit. Not PASS: stop.
  6. Speed hold (hold 5): elapsed job time plus the longer ring lane (R2f: 5600 x its 10-step step_wall; R1f:
     2800 x its own), measured in step 3, above 300 min stops before any full arm. The G4' arms are not part of
     this projection: they only run after R1f, in its lane, if they fit (step 7).
  7. Two lanes, so the ring arms run exactly as measured in step 3: R2f on one; R1f on the other, then the G4'
     arms B2, B2c, B1, B1c in turn. Before the first G4' arm the driver projects all four (their steps x B2's
     10-step step_wall from step 4); if elapsed plus that passes 300 min, none starts. Before each later one it
     checks again. The G4' arms never run beside both ring arms.
  8. Score full: the ring verdict, the second reading, G4' (NOT RUN unless all four arms completed).
Exit 0 = every started arm complete and no hold; 5 = a hold or stop; 1 = a piece failed or refused.
Writes OUT/ring-job.json after every stage.
"""
import argparse
import json
import subprocess
import sys
import threading
import time
from pathlib import Path

RING_STEPS = {"R1f": 2800, "R2f": 5600}
G4P_ORDER = ("B2", "B2c", "B1", "B1c")
G4P_STEPS = {"B1": 1097, "B2": 2194, "B1c": 1097, "B2c": 2194}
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
            (self.a.out / "ring-job.json").write_text(json.dumps(self.state, indent=1) + "\n")
        print(stage, json.dumps(kw)[:2000], flush=True)

    def elapsed(self):
        return (time.time() - self.a.job_start)/60

    def run_py(self, pkg, *args):
        return [str(self.a.python), "-I", str(self.a.harness / f"research/{pkg}/run.py"), *args]

    def piece(self, pkg, mode, out, log_name, *args):
        out.mkdir(parents=True, exist_ok=True)
        return subprocess.Popen(self.run_py(pkg, mode, "--out", str(out), *args),
                                stdout=open(out / f"{log_name}.log", "w"), stderr=subprocess.STDOUT)

    def step(self, arm, phase, out):
        return self.piece("w1_ring", "step", out, f"{arm}-{phase}", "--arm", arm, "--phase", phase,
                          "--manifest", str(self.a.out / "dryload" / "manifest.json"))

    def score(self, phase, out, other=None):
        args = ["score", "--phase", phase, "--out", str(out)] + ([] if other is None else ["--other", str(other)])
        code = subprocess.call(self.run_py("w1_ring", *args), stdout=open(out / f"score-{phase}.log", "w"),
                               stderr=subprocess.STDOUT)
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

    def lane_ring(self, arm, codes):
        codes[arm] = self.step(arm, "full", self.a.out / "full").wait()

    def lane_r1f_then_g4p(self, codes, g4p_wall):
        self.lane_ring("R1f", codes)
        if codes["R1f"]:
            self.log("g4p_lane", started=[], reason="R1f did not complete")
            return
        left = list(G4P_ORDER)
        projected = sum(G4P_STEPS[a] for a in left)*g4p_wall/60
        if not self.elapsed() + projected <= HOLD_MIN:
            self.log("g4p_lane", started=[], projected_min=projected,
                     reason=f"elapsed {self.elapsed():.0f} + {projected:.0f} min > {HOLD_MIN:.0f}: G4' arms come out")
            return
        started = []
        while left:
            projected = sum(G4P_STEPS[a] for a in left)*g4p_wall/60
            if not self.elapsed() + projected <= HOLD_MIN:
                self.log("g4p_lane", started=started, stopped_before=left[0], projected_min=projected,
                         reason="the remaining G4' arms no longer fit under the hold")
                return
            arm = left.pop(0)
            started.append(arm)
            codes[arm] = self.step(arm, "full", self.a.out / "full").wait()
            if codes[arm]:
                self.log("g4p_lane", started=started, reason=f"{arm} exit {codes[arm]}")
                return
        self.log("g4p_lane", started=started, reason="all four G4' arms ran")

    def go(self):
        out = self.a.out
        # 1. Scorer check.
        sc_dir = out / "selfcheck"
        sc_dir.mkdir(parents=True, exist_ok=True)
        code, rep = self.score("selfcheck", sc_dir)
        self.log("scorer_check", exit=code, passed=None if rep is None else rep["pass"],
                 R=None if rep is None else rep["dr_0.05_arms"]["R"],
                 verdicts=None if rep is None else [rep["dr_0.05_arms"]["verdict"],
                                                    rep["dr_0.05_arms_divided_by_16"]["verdict"]])
        if code != 0 or rep is None or rep["pass"] is not True:
            return self.stop(STOP, "scorer check not passed")
        # 2. Dry loads.
        procs = {"ring": self.piece("w1_ring", "dryload", out / "dryload", "dryload"),
                 "stepcheck": self.piece("w1_stepcheck", "dryload", out / "stepcheck-dryload", "dryload")}
        codes = {k: p.wait() for k, p in procs.items()}
        summary = {}
        for k, path in (("ring", out / "dryload" / "dryload.json"),
                        ("stepcheck", out / "stepcheck-dryload" / "dryload.json")):
            try:
                d = json.loads(path.read_text())
                summary[k] = {"clean": d["clean"], "holds": d["holds"], "problems": d["refuse_to_start_problems"]}
            except (OSError, ValueError, KeyError) as e:
                summary[k] = {"unreadable": str(e)}
        self.log("dry_load", exit=codes, **summary)
        if any(codes.values()) or any(s.get("clean") is not True for s in summary.values()):
            return self.stop(STOP if STOP in codes.values() else 1, "dry load not clean")
        # 3. Ring 10-step pieces, two lanes.
        p10 = out / "p10"
        procs = {a: self.step(a, "p10", p10) for a in ("R1f", "R2f")}
        codes = {a: p.wait() for a, p in procs.items()}
        sc, rep = self.score("p10", p10)
        self.log("ring_ten_steps", exit_codes=codes, score_exit=sc, verdict=None if rep is None else rep["verdict"],
                 problems=None if rep is None else rep["problems"])
        if any(codes.values()):
            return self.stop(1, "a ring 10-step piece failed or refused")
        if sc != 0 or rep is None or rep["verdict"] != "PASS":
            return self.stop(STOP, "ring 10-step pieces not PASS")
        # 4. Flag check.
        flag = out / "flag"
        procs = {"B2": self.step("B2", "p10", flag),
                 "stepcheck_B2f": self.piece("w1_stepcheck", "step", out / "flag-stepcheck", "B2f-p10",
                                             "--arm", "B2f", "--phase", "p10",
                                             "--manifest", str(out / "stepcheck-dryload" / "manifest.json"))}
        codes = {a: p.wait() for a, p in procs.items()}
        sc, rep = self.score("flag", flag, out / "flag-stepcheck")
        self.log("flag_check", exit_codes=codes, score_exit=sc, verdict=None if rep is None else rep["verdict"],
                 problems=None if rep is None else rep["problems"])
        if any(codes.values()):
            return self.stop(1, "a flag-check piece failed or refused")
        if sc != 0 or rep is None or rep["verdict"] != "PASS":
            return self.stop(STOP, "flag check not PASS")
        # 5. Ring on/off.
        on = out / "p10-on"
        procs = {a: self.step(a, "p10", on) for a in ("R1f", "R2f", "B1", "B2", "B1c", "B2c")}
        codes = {a: p.wait() for a, p in procs.items()}
        sc, rep = self.score("onoff", on, p10)
        self.log("ring_on_off", exit_codes=codes, score_exit=sc, verdict=None if rep is None else rep["verdict"],
                 problems=None if rep is None else rep["problems"])
        if any(codes.values()):
            return self.stop(1, "an on/off piece failed or refused")
        if sc != 0 or rep is None or rep["verdict"] != "PASS":
            return self.stop(STOP, "ring arms not bit for bit with the G4' lanes on")
        # 6. Speed hold.
        walls = {a: self.wall(p10 / f"{a}-p10.json") for a in ("R1f", "R2f")}
        g4p_wall = self.wall(flag / "B2-p10.json")
        if None in walls.values() or g4p_wall is None:
            return self.stop(1, "a 10-step step_wall is missing")
        ring_min = {a: RING_STEPS[a]*w/60 for a, w in walls.items()}
        g4p_min = sum(G4P_STEPS.values())*g4p_wall/60
        elapsed = self.elapsed()
        self.log("speed_hold_point", step_wall_10_step_s={**walls, "B2": g4p_wall}, projected_ring_lane_min=ring_min,
                 projected_lane_2_with_g4p_min=ring_min["R1f"] + g4p_min, elapsed_job_min=elapsed,
                 hold_point_min=HOLD_MIN)
        if not elapsed + max(ring_min.values()) <= HOLD_MIN:
            return self.stop(STOP, f"speed hold point: {elapsed:.0f} + {max(ring_min.values()):.0f} min > "
                                   f"{HOLD_MIN:.0f}")
        # 7. Two lanes.
        (out / "full").mkdir(parents=True, exist_ok=True)
        codes = {}
        threads = [threading.Thread(target=self.lane_ring, args=("R2f", codes)),
                   threading.Thread(target=self.lane_r1f_then_g4p, args=(codes, g4p_wall))]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.log("full_arms", exit_codes=codes)
        ring_failed = any(codes.get(a, 1) for a in ("R1f", "R2f"))
        # 8. Score (even if a G4' arm failed; the ring is read when both ring arms completed).
        sc, rep = self.score("full", out / "full")
        if rep is None:
            self.log("score_full", score_exit=sc, readable=False)
            return self.stop(1, "score full missing or unreadable")
        self.log("score_full", score_exit=sc, status=rep["status"], problems=rep["problems"],
                 ring=rep.get("ring", {}).get("verdict"), R=rep.get("ring", {}).get("R"),
                 max_abs_E=rep.get("ring", {}).get("max_abs_E"), g4_prime=rep["g4_prime"]["verdict"])
        if ring_failed or any(codes.values()):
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
