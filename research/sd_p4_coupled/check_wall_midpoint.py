"""Passive rollback and fresh-process replay controls for the midpoint draft."""
from pathlib import Path
import subprocess
import sys

import one_step as core
import wall_midpoint as step
from engine import production_kernel as native


def _fresh_replay(first):
    folder=Path(__file__).resolve().parent
    code=(
        "import sys; sys.path.insert(0,sys.argv[1]); "
        "from engine import production_kernel as n, v55_pirk_adapter as a; "
        "import wall_midpoint as s; "
        "o,v,_=a.vendor_modules(); "
        "start=s.restore(sys.stdin.buffer.read(),tick=1,ops=o,vacuum=v); "
        "sys.stdout.buffer.write(s.checkpoint(s.advance(n.V55ProductionKernel(),start,enabled=True)))"
    )
    return subprocess.run([sys.executable,"-B","-c",code,str(folder)],
                          cwd=folder.parents[1],input=first,capture_output=True,
                          check=True,timeout=60).stdout


def check(ops,vacuum,*,enabled=False):
    if enabled is not True:
        raise ValueError("explicit reviewed midpoint control opt-in required")
    kernel=native.V55ProductionKernel()
    start=step.initial(ops,vacuum,enabled=True)
    before=step.checkpoint(start)
    staged=[]
    def veto(record):
        staged.append(record)
        return False  # Every non-None value vetoes.
    try:
        step.advance(kernel,start,enabled=True,veto=veto)
    except core.Refused as exc:
        if str(exc)!="bounded late veto":
            raise
    else:
        raise AssertionError("late veto was accepted")
    if len(staged)!=1 or step.checkpoint(start)!=before:
        raise AssertionError("late-veto rollback is vacuous or mutated the start")
    events=[p["event"] for p in staged[0]["packet_momentum"] if p["event"] is not None]
    if len(events)!=1 or (events[0]["from_cell"],events[0]["to_cell"])!=(5,6):
        raise AssertionError("late veto did not stage a real D face transfer")
    try:
        step._transaction(kernel,start,omit_scalar_credit=True)
    except core.Refused as exc:
        if str(exc)!="independent scalar energy leg mismatch":
            raise
    else:
        raise AssertionError("midpoint accepted suppressed resolved scalar credit")
    if step.checkpoint(start)!=before:
        raise AssertionError("scalar-credit fault mutated the accepted start")
    first=step.advance(kernel,start,enabled=True)
    if step.r2._json(staged[0])!=step.r2._json(first[3][0]):
        raise AssertionError("late-veto record differs from successful counterpart")
    saved=step.checkpoint(first)
    try:
        step.restore(saved,tick=2,ops=ops,vacuum=vacuum)
    except ValueError as exc:
        if "tick mismatch" not in str(exc):
            raise
    else:
        raise AssertionError("stale checkpoint tick accepted")
    second=step.advance(kernel,first,enabled=True)
    completed=step.checkpoint(second)
    # Prove nested rows detach, not just the outer history tuple.
    first_branch_clock=second[3][0]["clock"]
    old_mid=first_branch_clock["alpha_R_mid"]
    try:
        first_branch_clock["alpha_R_mid"]=-1.
        if step.checkpoint(first)!=saved:
            raise AssertionError("returned history aliases prior accepted ledger")
    finally:
        first_branch_clock["alpha_R_mid"]=old_mid
    if step.checkpoint(second)!=completed:
        raise AssertionError("branch isolation control did not restore its local row")
    if _fresh_replay(saved)!=completed or step.checkpoint(first)!=saved:
        raise AssertionError("fresh restart or accepted checkpoint bytes differ")
    return second[3]
