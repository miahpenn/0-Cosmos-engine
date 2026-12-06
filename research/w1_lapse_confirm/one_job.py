"""W1 lapse confirming run: the time-stepping part of the one job, AMENDMENT-6 r4 section 4 steps 4-9 (Drive
1MVja7vDiELlMv8GrkljTLNVCMXrs93u5tgusfuBrtwA, proposed, not adopted). Wright, 2026-12-06. Runs only after the host
gate and check C have passed in the same job. Every arm is this harness's own run.py; this file only orders the
pieces, reads the score reports and stops.

Order:
  1. A1o run1, A1o run2, A1o probe off and A1' 10 steps, four at once.
  2. Automatic stops, read from the score files (score p2, probe, p3): P2' not bitwise; probe on/off not bitwise;
     G0 legacy |diff| > 1e-11 (the harness's hold flag); G0' > 3e-11 (FAIL). A missing or unreadable score file,
     or any verdict other than PASS, is a stop too. Any of them: stop and report; nothing restarts.
  3. Short test to t 0.03: A2', B2', B2o and A1' at once (the four lanes), then B1', B1o on the fourth lane.
     Projection (r4 s5): the largest seconds per step among the four of the first block, x 6582 for the fourth
     lane and x 4388 for the other three; the longest lane sets it. Hold point: job time elapsed so far (from
     --job-start) plus the projection above 300 min stops before any full arm.
  4. The six full arms: A2', B2', B2o on three CPUs; A1', B1', B1o in turn on the fourth (r3 s4).
  5. score full, then read every verdict (score.py itself exits 0 on a FAIL). Per AMENDMENT-5 s3 (adopted), the
     harness's "UNNAMED (3(iii) STOP with E passing)" reads FAIL and "UNNAMED (D(A1') ...)" reads INCONCLUSIVE.
     A FAIL or INCONCLUSIVE is never success.
Writes OUT/one-job.json after every stage. Exit 0 = every piece ran and every verdict reads PASS; 5 = an automatic
stop or the speed hold point; 6 = a FAIL verdict; 7 = no FAIL, but a verdict that is not PASS (INCONCLUSIVE or
other); 1 = a piece failed or refused. Uses no package outside the stdlib; the arms run with the gated interpreter
given as --python.
"""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

LONG, SHORT_SPAN = ("A2n", "B2n", "B2o"), ("A1n", "B1n", "B1o")
TREE = {"A1n": "harness", "A2n": "harness", "B1n": "harness", "B2n": "harness", "A1o": "old", "B1o": "old",
        "B2o": "old"}
FULL_STEPS = {"long": 4388, "fourth": 3 * 2194}
HOLD_MIN = 300.0
STOP, FAIL, NOT_PASS = 5, 6, 7


class Job:
    def __init__(self, args):
        self.a = args
        self.state = {"stages": [], "stop": None}

    def log(self, stage, **kw):
        self.state["stages"].append({"stage": stage, "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), **kw})
        (self.a.out / "one-job.json").write_text(json.dumps(self.state, indent=1) + "\n")
        print(stage, json.dumps(kw)[:2000], flush=True)

    def run_py(self, *args):
        return [str(self.a.python), "-I", str(self.a.harness / "research/w1_lapse_confirm/run.py"), *args]

    def step(self, arm, phase, out, probe="on", tag=""):
        out.mkdir(parents=True, exist_ok=True)
        name = f"{arm}-{phase}" + (f"-{tag}" if tag else "") + ("-probeoff" if probe == "off" else "")
        cmd = self.run_py("step", "--arm", arm, "--engine-tree", str(self.a.root / TREE[arm]), "--phase", phase,
                          "--probe", probe, "--manifest", str(self.a.manifest), "--out", str(out))
        if tag:
            cmd += ["--tag", tag]
        return subprocess.Popen(cmd, stdout=open(out / f"{name}.log", "w"), stderr=subprocess.STDOUT), name

    def wait(self, procs):
        codes = {name: p.wait() for p, name in procs}
        return codes, all(c == 0 for c in codes.values())

    def chain(self, arms, phase, out):
        """Arms one after another on one CPU; stops at the first that fails."""
        codes = {}
        for arm in arms:
            p, name = self.step(arm, phase, out)
            codes[name] = p.wait()
            if codes[name]:
                break
        return codes

    def schedule(self, phase, out):
        """A2', B2', B2o at once on three CPUs; A1', B1', B1o in turn on the fourth."""
        import threading
        long_procs = [self.step(a, phase, out) for a in LONG]
        fourth = {}
        t = threading.Thread(target=lambda: fourth.update(self.chain(SHORT_SPAN, phase, out)))
        t.start()
        codes, _ = self.wait(long_procs)
        t.join()
        codes.update(fourth)
        ok = all(c == 0 for c in codes.values()) and len(codes) == 6
        return codes, ok

    def score(self, phase, out):
        code = subprocess.call(self.run_py("score", "--phase", phase, "--out", str(out)),
                               stdout=open(out / f"score-{phase}.log", "w"), stderr=subprocess.STDOUT)
        try:
            return json.loads((out / f"score-{phase}.json").read_text()) if code == 0 else None, code
        except (OSError, ValueError):
            return None, code

    def stop(self, code, reason):
        self.state["stop"] = reason
        self.log("stop", reason=reason, exit=code)
        return code

    def go(self):
        pieces = self.a.out / "pieces"
        # 1. Four pieces at once.
        procs = [self.step("A1o", "p2", pieces, tag="run1"), self.step("A1o", "p2", pieces, tag="run2"),
                 self.step("A1o", "p2", pieces, probe="off"), self.step("A1n", "p3", pieces)]
        codes, ok = self.wait(procs)
        self.log("ten_step_pieces", exit_codes=codes)
        if not ok:
            return self.stop(1, "a 10-step piece failed or refused")
        # 2. Automatic stops.
        p2, c2 = self.score("p2", pieces)
        probe, cp = self.score("probe", pieces)
        p3, c3 = self.score("p3", pieces)

        def read(report, *keys):
            try:
                for k in keys:
                    report = report[k]
                return report
            except (KeyError, TypeError):
                return None
        stops = {"P2_prime_bitwise": read(p2, "P2_prime", "pass") is True,
                 "probe_on_off_bitwise": read(probe, "probe_on_off", "verdict") == "PASS",
                 "G0_legacy_within_1e-11": read(p2, "G0_legacy", "hold") is False,
                 "G0_prime_within_3e-11": read(p3, "G0_prime", "verdict") == "PASS"}
        self.log("automatic_stops", checks=stops, score_exit={"p2": c2, "probe": cp, "p3": c3},
                 G0_legacy=read(p2, "G0_legacy"), G0_prime=read(p3, "G0_prime"))
        if not all(stops.values()):
            return self.stop(STOP, "automatic stop: " + ", ".join(k for k, v in stops.items() if not v))
        # 3. Short test, four at once, and the speed hold point.
        short = self.a.out / "short"
        codes, ok = self.schedule("short", short)
        if not ok:
            self.log("short_test", exit_codes=codes)
            return self.stop(1, "a short-test arm failed or refused")
        try:
            walls = {a: float(json.loads((short / f"{a}-short.json").read_text())["step_wall"])
                     for a in LONG + ("A1n",)}
        except (OSError, ValueError, KeyError, TypeError) as e:
            self.log("short_test", exit_codes=codes)
            return self.stop(STOP, f"speed hold point: a first-block step_wall is unreadable ({e})")
        slowest = max(walls.values())
        lanes = {k: n * slowest / 60 for k, n in FULL_STEPS.items()}
        elapsed = (time.time() - self.a.job_start) / 60
        total = elapsed + max(lanes.values())
        self.log("short_test", exit_codes=codes, step_wall_four_at_once_s=walls, projected_lanes_min=lanes,
                 elapsed_job_min=elapsed, elapsed_plus_projected_min=total, hold_point_min=HOLD_MIN)
        if not total <= HOLD_MIN:
            return self.stop(STOP, f"speed hold point: elapsed {elapsed:.0f} + projected {max(lanes.values()):.0f}"
                                   f" = {total:.0f} min > {HOLD_MIN:.0f}")
        # 4. Six full arms.
        codes, ok = self.schedule("full", pieces)
        self.log("full_arms", exit_codes=codes)
        if not ok:
            return self.stop(1, "a full arm failed, refused or did not start")
        # 5. Score and read every verdict.
        full, cf = self.score("full", pieces)
        try:
            verdicts = {"G2": full["G2"]["verdict"], "G3": full["G3"]["verdict"],
                        **{f"G4 {k}": v["verdict"] for k, v in full["G4"].items()}}
        except (KeyError, TypeError, AttributeError):
            self.log("verdicts", score_exit=cf, readable=False)
            return self.stop(NOT_PASS, f"score full missing or unreadable (exit {cf}): INCONCLUSIVE (A5 s3 default)")
        read = {k: ("FAIL" if v == "FAIL" or str(v).startswith("UNNAMED (3(iii) STOP")
                    else "INCONCLUSIVE" if str(v).startswith("UNNAMED") else v) for k, v in verdicts.items()}
        self.log("verdicts", as_written=verdicts, read_per_amendment_5=read)
        if "FAIL" in read.values():
            return self.stop(FAIL, "FAIL: " + ", ".join(k for k, v in read.items() if v == "FAIL"))
        if any(v != "PASS" for v in read.values()):
            return self.stop(NOT_PASS, "not PASS: " + ", ".join(f"{k} {v}" for k, v in read.items() if v != "PASS"))
        self.state["stop"] = None
        self.log("complete")
        return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--python", type=Path, required=True, help="the gated interpreter")
    p.add_argument("--root", type=Path, required=True, help="directory holding the harness/ and old/ checkouts")
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--job-start", type=float, required=True, help="the job's start, Unix seconds (r4 s5 hold point)")
    args = p.parse_args()
    args.root = args.root.resolve()
    args.harness = args.root / "harness"
    args.out.mkdir(parents=True, exist_ok=True)
    sys.exit(Job(args).go())


if __name__ == "__main__":
    main()
