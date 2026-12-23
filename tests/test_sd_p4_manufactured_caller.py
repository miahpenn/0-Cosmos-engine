from dataclasses import asdict
import json
from pathlib import Path
import subprocess
import sys

import pytest
from engine import atomic_io, sd_p4_constrained_step as step
from research.sd_p4_f23 import manufactured_caller as c


def run(root, count):
    head = c.initialize(root)
    for _ in range(count):
        head = c.advance(root, head)
    return head


def test_moving_caller_and_fresh_restart(tmp_path):
    whole, split = tmp_path/"whole", tmp_path/"split"
    expected = run(whole, 4)
    halfway = run(split, 2)
    script = """
import json,sys
from dataclasses import asdict
from engine import sd_p4_constrained_step as step
from research.sd_p4_f23 import manufactured_caller as c
r=json.loads(sys.argv[2])
h=c.Head(step.Frontier(**r['frontier']),r['receipt_sha'])
for _ in range(2): h=c.advance(sys.argv[1],h)
print(json.dumps(asdict(h)))
"""
    result = subprocess.check_output([sys.executable, "-c", script, str(split),
                                      json.dumps(asdict(halfway))], text=True)
    assert json.loads(result) == asdict(expected)
    assert (whole/"checkpoint.json").read_bytes() == (split/"checkpoint.json").read_bytes()
    assert {p.name: p.read_bytes() for p in (whole/"evidence").iterdir()} == {
        p.name: p.read_bytes() for p in (split/"evidence").iterdir()}
    evidence = sorted((json.loads(p.read_bytes()) for p in (whole/"evidence").iterdir()),
                      key=lambda rec: rec["after"]["index"])
    assert len(evidence) == 5 and sum(len(r["checks"]) for r in evidence) == 21
    assert evidence[1]["checks"][0]["inputs_sha"] != evidence[1]["checks"][-1]["inputs_sha"]
    with pytest.raises(step.Refused, match="horizon"):
        c.advance(whole, expected)


def test_planted_midpoint_leaves_checkpoint_and_evidence_unchanged(tmp_path, monkeypatch):
    head = c.initialize(tmp_path)
    path = tmp_path/"checkpoint.json"
    raw = path.read_bytes()
    before = list((tmp_path/"evidence").iterdir())
    solved = []
    solve, measure = step.solve_stage, c._strip

    def traced(*args, **kwargs):
        solved.append(args[5])
        return solve(*args, **kwargs)

    def planted(s, q, v):
        if len(solved) == 2:
            q = q.copy()
            q[-1, 1] += 2e-11
        return measure(s, q, v)

    monkeypatch.setattr(step, "solve_stage", traced)
    monkeypatch.setattr(c, "_strip", planted)
    with pytest.raises(step.Refused, match="0:k2"):
        c.advance(tmp_path, head)
    assert solved == ["0:k1", "0:k2"]
    assert path.read_bytes() == raw and list((tmp_path/"evidence").iterdir()) == before
    entry, = (tmp_path/"refusals").iterdir()
    reads = json.loads(entry.read_bytes())["checks"]
    assert [(r["tag"], r["passed"]) for r in reads] == [("k1", True), ("k2", False)]


def test_missing_or_changed_receipt_stops_before_solving(tmp_path, monkeypatch):
    head = c.initialize(tmp_path)
    path = tmp_path/"checkpoint.json"
    raw = path.read_bytes()
    receipt = tmp_path/"evidence"/(head.receipt_sha + ".json")
    original = receipt.read_bytes()

    def no_solve(*args, **kwargs):
        pytest.fail("receipt must be checked before solving")

    monkeypatch.setattr(step, "solve_stage", no_solve)
    receipt.write_bytes(original + b"x")
    with pytest.raises(step.Refused, match="digest mismatch"):
        c.advance(tmp_path, head)
    receipt.unlink()
    with pytest.raises(step.Refused, match="missing"):
        c.advance(tmp_path, head)
    assert path.read_bytes() == raw


def test_failed_checkpoint_write_cannot_advance(tmp_path, monkeypatch):
    head = c.initialize(tmp_path)
    path = tmp_path/"checkpoint.json"
    raw = path.read_bytes()
    write = atomic_io.atomic_write_text

    def fail_checkpoint(target, *args, **kwargs):
        if Path(target) == path:
            raise OSError("planted checkpoint write failure")
        return write(target, *args, **kwargs)

    monkeypatch.setattr(atomic_io, "atomic_write_text", fail_checkpoint)
    with pytest.raises(OSError, match="planted checkpoint"):
        c.advance(tmp_path, head)
    assert path.read_bytes() == raw
    assert step.frontier(step.resume(c.settings(), raw, expected=head.frontier)) == head.frontier


def test_initial_wall_failure_never_seals(tmp_path, monkeypatch):
    monkeypatch.setattr(c, "_strip", lambda *_: 2e-11)
    with pytest.raises(step.Refused, match="initial strip"):
        c.initialize(tmp_path)
    assert not (tmp_path/"checkpoint.json").exists()
    assert not (tmp_path/"evidence").exists()
