"""I5: opt-in bounded homogeneous research segments, not a production runner."""
from dataclasses import dataclass
import json
import os
from pathlib import Path
import re
import tempfile

from .native_v1_checkpoint import load_checkpoint, save_checkpoint
from .native_v1_contract import FINAL_TICK, V1AcceptedState
from .native_v1_step import advance_one

_RECEIPT_SCHEMA = "native-v1-i5-receipt/v1"


@dataclass(frozen=True)
class CommitReceipt:
    tick: int
    checkpoint: Path
    receipt: Path
    sha256: str


@dataclass(frozen=True)
class SegmentResult:
    state: V1AcceptedState
    receipt: CommitReceipt | None


class SegmentStopped(RuntimeError):
    """No later stride was attempted; committed is the last safe recovery point."""

    def __init__(self, phase, attempted_tick, committed, cause):
        self.phase = phase
        self.attempted_tick = attempted_tick
        self.committed = committed
        super().__init__(f"I5 stopped during {phase} at proposed tick {attempted_tick}; "
                         f"last committed tick {committed.state.tick}: {cause}")


def _check_stop(state, stop_tick):
    if (type(stop_tick) is not int or not state.tick <= stop_tick <= FINAL_TICK
            or (stop_tick - state.tick) % state.spec.stride):
        raise ValueError("stop tick must be reachable at the selected stride and at most 8")


def _checkpoint_name(tick):
    return f"checkpoint-{tick:02}.json"


def _receipt_name(tick):
    return f"receipt-{tick:02}.json"


def _valid_digest(digest):
    return type(digest) is str and re.fullmatch(r"[0-9a-f]{64}", digest) is not None


def _receipt_bytes(tick, checkpoint_name, digest):
    return (json.dumps(dict(schema=_RECEIPT_SCHEMA, tick=tick, checkpoint=checkpoint_name,
                            sha256=digest), sort_keys=True, separators=(",", ":")) + "\n").encode()


def _sync_directory(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _publish_receipt(receipt):
    target = receipt.receipt
    payload = _receipt_bytes(receipt.tick, receipt.checkpoint.name, receipt.sha256)
    linked = False
    try:
        with tempfile.TemporaryDirectory(prefix=".i5-receipt-", dir=target.parent) as tmp:
            staged = Path(tmp) / "receipt"
            with staged.open("xb") as stream:
                stream.write(payload)
                stream.flush()
                os.fsync(stream.fileno())
            if staged.read_bytes() != payload:
                raise OSError("I5 receipt staging readback mismatch")
            os.link(staged, target)
            linked = True
        _sync_directory(target.parent)
    except Exception as exc:
        if linked:
            # Output is exclusively owned by this runner. Undo a link made by
            # this call, never an existing receipt that caused link() to fail.
            try:
                target.unlink()
                _sync_directory(target.parent)
            except OSError as cleanup_error:
                exc.add_note(f"Uncommitted receipt cleanup may not be durable: {cleanup_error}")
        raise


def _read_receipt(checkpoint_path, receipt_path):
    checkpoint = Path(checkpoint_path).resolve(strict=True)
    receipt = Path(receipt_path).resolve(strict=True)
    with receipt.open("rb") as stream:
        raw = stream.read(1025)
    if len(raw) > 1024:
        raise ValueError("oversize I5 receipt")
    data = json.loads(raw)
    if type(data) is not dict or data.keys() != {"schema", "tick", "checkpoint", "sha256"}:
        raise ValueError("invalid I5 receipt fields")
    tick, digest = data["tick"], data["sha256"]
    if (data["schema"] != _RECEIPT_SCHEMA or type(tick) is not int
            or not 0 < tick <= FINAL_TICK or not _valid_digest(digest)
            or data["checkpoint"] != _checkpoint_name(tick)
            or raw != _receipt_bytes(tick, data["checkpoint"], digest)):
        raise ValueError("invalid I5 receipt content or encoding")
    if receipt.name != _receipt_name(tick) or checkpoint != receipt.parent / data["checkpoint"]:
        raise ValueError("selected I5 checkpoint and receipt paths do not match")
    return CommitReceipt(tick, checkpoint, receipt, digest)


def _require_historical_runtime():
    # I4 attestations already run on resume. A fresh segment needs the same
    # numerical runtime check *before* its first I3 call, not at its first save.
    from tools.native_v1_runtime_preflight import inspect_runtime

    runtime = inspect_runtime("historical")
    if runtime["status"] != "profile-matched" or runtime["issues"]:
        raise ValueError(f"I5 requires the attested historical runtime: {runtime['issues']}")


def _segment(committed, reference_bytes, stop_tick, output_directory):
    _check_stop(committed.state, stop_tick)
    if committed.state.tick == stop_tick:
        return committed

    output = Path(output_directory).absolute()
    output.mkdir(exist_ok=False)
    output = output.resolve(strict=True)
    _sync_directory(output.parent)  # Publish the new segment directory durably.
    while committed.state.tick < stop_tick:
        previous = committed.state
        tick = previous.tick + previous.spec.stride
        stage_dir = output / f"step-{previous.tick:02}-to-{tick:02}"
        phase = "I3 step"
        try:
            successor = advance_one(previous, reference_bytes, stage_dir)
            if (type(successor) is not V1AcceptedState or successor.tick != tick
                    or successor.spec != previous.spec):
                raise ValueError("I3 successor scope or tick mismatch")
            phase = "I4 checkpoint"
            checkpoint = output / _checkpoint_name(tick)
            digest = save_checkpoint(successor, reference_bytes, stage_dir, checkpoint)
            if not _valid_digest(digest):
                raise ValueError("I4 did not return a valid checkpoint SHA-256")
            phase = "I5 receipt publication"
            binding = CommitReceipt(tick, checkpoint, output / _receipt_name(tick), digest)
            _publish_receipt(binding)
        except Exception as exc:
            raise SegmentStopped(phase, tick, committed, exc) from exc
        # Never promote an in-memory successor or report a new recovery point
        # until the checkpoint and its separate receipt have both completed.
        committed = SegmentResult(successor, binding)
    return committed


def run_fresh(accepted, reference_bytes, *, stop_tick, output_directory):
    """Run a new segment from the caller's verified frozen tick-0 state."""
    if type(accepted) is not V1AcceptedState or accepted.tick != 0:
        raise ValueError("fresh I5 run requires an accepted tick-0 state")
    _check_stop(accepted, stop_tick)
    if stop_tick:
        _require_historical_runtime()
    return _segment(SegmentResult(accepted, None), reference_bytes, stop_tick, output_directory)


def resume(checkpoint_path, receipt_path, reference_bytes, *, stop_tick, output_directory):
    """Verify a caller-selected, trusted receipt/checkpoint pair and continue."""
    binding = _read_receipt(checkpoint_path, receipt_path)
    restored = load_checkpoint(binding.checkpoint, reference_bytes, expected_sha256=binding.sha256)
    if type(restored) is not V1AcceptedState or restored.tick != binding.tick:
        raise ValueError("I4 checkpoint tick differs from the selected I5 receipt")
    return _segment(SegmentResult(restored, binding), reference_bytes, stop_tick, output_directory)
