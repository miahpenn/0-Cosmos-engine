"""I5 tests use real receipt persistence and stub out I3, I4 and attestation."""
import hashlib
import json

import numpy as np
import pytest

from engine import native_v1_research_runner as runner
from engine.native_v1_contract import SPECIES, V1AcceptedState, V1RunSpec
from tools import native_v1_runtime_preflight as preflight


def state(n=8, stride=2, tick=0):
    spec = V1RunSpec(n, stride)
    geometry = {k: np.full(shape, float(tick)) for k, shape in spec.geometry_shapes.items()}
    moments = {k: tuple(np.zeros(n) for _ in range(3)) for k in SPECIES}
    gauge = np.zeros(spec.gauge_shape)
    gauge[0], gauge[-1] = tick, 1.
    return V1AcceptedState(spec, tick, geometry, moments, [np.zeros(n) for _ in range(6)], gauge)


@pytest.fixture
def stub(monkeypatch):
    events = []
    fail = {}

    def attest(profile):
        events.append(("attest", profile))
        return dict(status="unsupported" if fail.get("runtime") else "profile-matched",
                    issues=["wrong profile"] if fail.get("runtime") else [])

    def advance(value, ref, stage_dir):
        assert ref == b"reference"
        events.append(("step", value.tick))
        stage_dir.mkdir()
        (stage_dir / "retained-evidence").write_text("step evidence")
        tick = value.tick + value.spec.stride
        if fail.get("step") == tick:
            raise ValueError("guard rejected")
        if fail.get("scope") == tick:
            return state(16, value.spec.stride, tick)
        return state(value.spec.resolution, value.spec.stride, tick)

    def save(value, ref, stage_dir, path):
        assert ref == b"reference" and (stage_dir / "retained-evidence").is_file()
        events.append(("save", value.tick))
        if fail.get("save") == value.tick:
            raise OSError("I4 checkpoint failed")
        raw = json.dumps([value.spec.resolution, value.spec.stride, value.tick]).encode()
        with path.open("xb") as stream:
            stream.write(raw)
        if fail.get("digest") == value.tick:
            return "not a digest"
        return hashlib.sha256(raw).hexdigest()

    def load(path, ref, *, expected_sha256):
        assert ref == b"reference"
        events.append(("load", path.name))
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected_sha256:
            raise ValueError("I4 file hash mismatch")
        args = json.loads(raw)
        if fail.get("load_tick"):
            args[2] = fail["load_tick"]
        return state(*args)

    monkeypatch.setattr(preflight, "inspect_runtime", attest)
    monkeypatch.setattr(runner, "advance_one", advance)
    monkeypatch.setattr(runner, "save_checkpoint", save)
    monkeypatch.setattr(runner, "load_checkpoint", load)
    return events, fail


def fresh(path, tick=8, accepted=None):
    return runner.run_fresh(state() if accepted is None else accepted, b"reference",
                            stop_tick=tick, output_directory=path)


def resume(prior, path, tick=8):
    return runner.resume(prior.checkpoint, prior.receipt, b"reference",
                         stop_tick=tick, output_directory=path)


def test_split_segment_uses_selected_pair_even_with_newer_receipt(tmp_path, stub):
    events, _ = stub
    first = fresh(tmp_path / "one", 6)
    assert first.state.tick == first.receipt.tick == 6
    pair = runner._read_receipt(tmp_path / "one/checkpoint-04.json", tmp_path / "one/receipt-04.json")
    receipt = json.loads(pair.receipt.read_bytes())
    assert receipt["tick"] == 4 and receipt["checkpoint"] == "checkpoint-04.json"
    assert pair.sha256 == receipt["sha256"] == hashlib.sha256(pair.checkpoint.read_bytes()).hexdigest()
    events.clear()
    second = resume(pair, tmp_path / "two")
    assert second.state.tick == second.receipt.tick == 8
    assert second.state.packed_gauge[0] == 8.
    assert events == [("load", "checkpoint-04.json"), ("step", 4), ("save", 6),
                      ("step", 6), ("save", 8)]
    assert first.receipt.receipt.is_file()


@pytest.mark.parametrize("n,stride", [(8, 1), (8, 2), (16, 1), (16, 2)])
def test_reaches_final_tick_without_extra_call(tmp_path, stub, n, stride):
    events, _ = stub
    result = fresh(tmp_path / "out", accepted=state(n, stride, 0))
    assert result.state.tick == 8
    assert events[0] == ("attest", "historical")
    assert [t for name, t in events if name == "step"] == list(range(0, 8, stride))
    assert len(list((tmp_path / "out").glob("receipt-*"))) == 8 // stride


@pytest.mark.parametrize("invalid", [True, None, 2.0, -2, 1, 3, 10])
def test_invalid_stop_rejects_before_creating_output(tmp_path, stub, invalid):
    events, _ = stub
    with pytest.raises(ValueError, match="stop tick must be reachable"):
        fresh(tmp_path / "out", invalid)
    assert not events and not (tmp_path / "out").exists()


def test_explicit_noop_resume_verifies_pair_but_makes_zero_i3_calls(tmp_path, stub):
    events, _ = stub
    first = fresh(tmp_path / "one", 4)
    events.clear()
    second = resume(first.receipt, tmp_path / "unused", 4)
    assert second.state.tick == 4 and second.receipt == first.receipt
    assert events == [("load", "checkpoint-04.json")] and not (tmp_path / "unused").exists()


def test_invalid_resume_stop_is_not_an_advance(tmp_path, stub):
    events, _ = stub
    first = fresh(tmp_path / "one", 4)
    events.clear()
    with pytest.raises(ValueError, match="stop tick must be reachable"):
        resume(first.receipt, tmp_path / "unused", 2)
    assert events == [("load", "checkpoint-04.json")]


@pytest.mark.parametrize("failure, phase", [
    ("step", "I3 step"), ("scope", "I3 step"), ("save", "I4 checkpoint"),
    ("digest", "I4 checkpoint"), ("receipt", "I5 receipt"),
])
def test_stop_retains_prior_recovery_point_without_retry(tmp_path, stub, monkeypatch, failure, phase):
    events, fail = stub
    out = tmp_path / "out"
    sync = runner._sync_directory
    pending = out / "receipt-04.json"

    def inject_directory_failure(directory):
        if directory == out and pending.is_file():
            raise OSError("receipt directory sync failure")
        sync(directory)

    if failure == "receipt":
        monkeypatch.setattr(runner, "_sync_directory", inject_directory_failure)
    else:
        fail[failure] = 4
    with pytest.raises(runner.SegmentStopped, match=phase) as stopped:
        fresh(out)
    exc = stopped.value
    assert exc.attempted_tick == 4 and exc.committed.state.tick == 2
    last = exc.committed.receipt
    assert last.tick == 2 and last.checkpoint.is_file() and last.receipt.is_file()
    assert not pending.exists()
    assert (out / "step-02-to-04/retained-evidence").is_file()
    assert [t for name, t in events if name == "step"] == [0, 2]
    if failure == "receipt":
        assert (out / "checkpoint-04.json").is_file()
        assert isinstance(exc.__cause__, OSError)
    if failure == "digest":
        assert (out / "checkpoint-04.json").is_file()
    assert resume(last, tmp_path / "unused", 2).state.tick == 2


def test_receipt_failure_in_resumed_segment_keeps_selected_recovery_pair(tmp_path, stub, monkeypatch):
    events, _ = stub
    first = fresh(tmp_path / "one", 4)
    events.clear()
    before = first.receipt.receipt.read_bytes()

    def no_publish(binding):
        assert binding.tick == 6
        raise OSError("receipt write failed")

    monkeypatch.setattr(runner, "_publish_receipt", no_publish)
    with pytest.raises(runner.SegmentStopped, match="I5 receipt") as stopped:
        resume(first.receipt, tmp_path / "two", 8)
    assert stopped.value.committed.receipt == first.receipt
    assert first.receipt.receipt.read_bytes() == before
    assert (tmp_path / "two/checkpoint-06.json").is_file()
    assert events == [("load", "checkpoint-04.json"), ("step", 4), ("save", 6)]


@pytest.mark.parametrize("fault", ["missing", "moved", "malformed", "wrong_hash", "wrong_tick"])
def test_resume_refuses_incompatible_pair_before_any_i3_call(tmp_path, stub, fault):
    events, fail = stub
    first = fresh(tmp_path / "one", 4)
    checkpoint, receipt = first.receipt.checkpoint, first.receipt.receipt
    events.clear()
    if fault == "missing":
        receipt.unlink()
    elif fault == "moved":
        checkpoint = checkpoint.rename(checkpoint.with_name("checkpoint-03.json"))
    elif fault == "malformed":
        raw = receipt.read_bytes()
        receipt.write_bytes(b'{"tick":4,' + raw[1:])
    elif fault == "wrong_hash":
        checkpoint.write_bytes(b"changed bytes")
    else:
        fail["load_tick"] = 2
    with pytest.raises((FileNotFoundError, ValueError)):
        runner.resume(checkpoint, receipt, b"reference", stop_tick=8,
                      output_directory=tmp_path / "two")
    assert all(name != "step" for name, _ in events)
    assert not (tmp_path / "two").exists()


def test_existing_output_never_overwritten(tmp_path, stub):
    events, _ = stub
    path = tmp_path / "out"
    path.mkdir()
    preserve = path / "existing"
    preserve.write_text("keep")
    with pytest.raises(FileExistsError):
        fresh(path)
    assert preserve.read_text() == "keep"
    assert events == [("attest", "historical")]


def test_unsupported_runtime_stops_before_any_numerical_step(tmp_path, stub):
    events, fail = stub
    fail["runtime"] = True
    with pytest.raises(ValueError, match="attested historical runtime"):
        fresh(tmp_path / "out")
    assert events == [("attest", "historical")] and not (tmp_path / "out").exists()


def test_fresh_requires_tick_zero_and_allows_zero_step(tmp_path, stub):
    events, _ = stub
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="tick-0"):
        fresh(out, accepted=state(tick=2))
    result = fresh(out, 0)
    assert result.state.tick == 0 and result.receipt is None
    assert not events and not out.exists()
