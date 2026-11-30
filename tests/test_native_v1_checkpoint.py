"""I4 persistence tests: synthetic stage evidence and stubbed runtime only."""
import json

import numpy as np
import pytest

from engine import native_v1_adapter as adapter
from engine import native_v1_checkpoint as cp
from engine.native_v1_contract import SPECIES, TICK_DT, V1AcceptedState, V1RunSpec
from tools import native_v1_runtime_preflight as preflight


def _dump(path, record):
    path.write_text(json.dumps(record, indent=2) + "\n")


def _change(path, edit):
    record = json.loads(path.read_bytes())
    edit(record)
    _dump(path, record)


def _gauge(spec, first):
    return [first, *([0.] * (spec.gauge_shape[0] - 2)), 1.]


def _case(root, n, stride, start_tick):
    spec = V1RunSpec(n, stride)
    geometry = {k: np.full(shape, -0. if k in ("w", "incoming") else 3.).tolist()
                for k, shape in spec.geometry_shapes.items()}
    matter = {key: [[-0., 5e-324] + [3.] * (n - 2) for _ in range(3)] for key in SPECIES}
    scalars = [[-0.] * n for _ in range(6)]
    state = V1AcceptedState(spec, start_tick + stride, geometry, matter, scalars, _gauge(spec, 10.))
    root.mkdir()
    for kind in cp._KINDS:
        (root / kind).mkdir()
        half_tick = adapter.stage_half_tick(spec, start_tick, kind)
        t = half_tick * (TICK_DT / 2)
        rec = dict(status="valid", kind=kind, t=t, input_digest="ab" * 32,
                   state=[geometry, matter, scalars],
                   incoming_z=_gauge(spec, 7. if kind == "endpoint_candidate" else 5.),
                   pre_solved_z=_gauge(spec, 10.), reference=[float(half_tick)] * 13)
        row = root / kind / f"{kind}.json"
        _dump(row, rec)
        binding = dict(status="valid", policy=adapter.POLICY, kind=kind, t=t, half_tick=half_tick,
                       resolution=n, stride=stride, radius=1., input_digest=rec["input_digest"],
                       reference_sha256=adapter.REFERENCE_SHA256,
                       checkpoint_sha256=adapter.CHECKPOINT_SHA256,
                       contract_sha256=adapter.CONTRACT_SHA256, native_sha256=dict(adapter._PINS),
                       record_sha256=cp._sha(row.read_bytes()), environment=preflight.EXPECTED_VERSIONS,
                       threads={"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
        _dump(root / kind / "binding.json", binding)
    quadratic = {k: dict.fromkeys(cp._QUADRATIC_TERMS, 0.25) for k in cp._QUADRATIC}
    quadratic["scalar_potential"] = dict.fromkeys(cp._POTENTIAL_TERMS, 0.25)
    dust = {k: dict.fromkeys(cp._DUST_TERMS, [0.25] * n) for k in SPECIES[:2]}
    _dump(root / "work.json", dict(status="valid", quadratic=quadratic, dust=dust))
    return state


@pytest.fixture
def context(tmp_path, monkeypatch):
    reference = b"I4 synthetic scheduled reference"
    monkeypatch.setattr(adapter, "REFERENCE_SHA256", cp._sha(reference))
    monkeypatch.setattr(adapter, "reference_sample", lambda b, t: np.full(13, float(t)))

    report = dict(
        status="profile-matched", profile="historical", issues=[], cpu_model="stub",
        numpy_avx512=["AVX512CD", "AVX512F"], numpy_avx2=True,
        python_build=("", ""), platform="stub",
        environment={"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
        openblas={lib: {"core": "SkylakeX", "threads": 1, "sha256": "c0" * 32, "path": "/stub"}
                  for lib in ("numpy", "scipy")},
        **preflight.EXPECTED_VERSIONS,
    )

    def runtime(profile):
        assert profile == "historical"
        return report

    def tripwire(*args, **kwargs):
        pytest.fail("I4 called the numerical engine")

    monkeypatch.setattr(preflight, "inspect_runtime", runtime)
    monkeypatch.setattr(adapter, "evaluate_initial", tripwire)
    monkeypatch.setattr(adapter, "evaluate_stage", tripwire)
    return reference, tmp_path / "i3", tmp_path / "checkpoint.json", report


@pytest.mark.parametrize("n", [8, 16])
@pytest.mark.parametrize("stride", [1, 2])
@pytest.mark.parametrize("final", [False, True])
def test_round_trip_all_blocks_and_exact_evidence(context, n, stride, final):
    reference, output, path, report = context
    start_tick = 8 - stride if final else 0
    original = _case(output, n, stride, start_tick)
    digest = cp.save_checkpoint(original, reference, output, path)
    saved = json.loads(path.read_bytes())
    assert digest == cp._sha(path.read_bytes())
    assert len(saved["state"]) == 27
    for name in cp._EVIDENCE:
        data = (output / name).read_bytes()
        assert saved["evidence"][name] == dict(bytes=cp._b64(data), sha256=cp._sha(data))
        (output / name).unlink()
    # Not dependent on the original I3 directory or the wheel install path.
    report["openblas"]["numpy"]["path"] = "/different/install/path"
    restored = cp.load_checkpoint(path, reference, expected_sha256=digest)
    assert restored is not original
    assert restored.tick == original.tick and restored.spec == original.spec
    assert [v.tobytes() for v in cp._arrays(restored)] == [v.tobytes() for v in cp._arrays(original)]
    assert restored.packed_gauge[0] == 10. and np.signbit(restored.geometry["w"])
    assert restored.matter["baryons"][0][1] == 5e-324


@pytest.mark.parametrize("fault, message", [
    ("wrong_outgoing", "outgoing gauge"), ("different_state", "physical state"),
    ("missing", "No such file"), ("stage_failed", "status or schedule"),
    ("swapped_binding", "binding mismatch"), ("wrong_mid_gauge", "use start gauge"),
    ("wrong_reference", "scheduled reference mismatch"), ("wrong_tick", "status or schedule"),
    ("work_attempted", "not valid"), ("nonfinite", "nonfinite JSON number"),
    ("string_nan", "non-finite"), ("dust_truncated", "shell values"), ("marker", "failure marker"),
])
def test_invalid_i3_evidence_does_not_publish(context, fault, message):
    reference, out, path, _ = context
    state = _case(out, 8, 2, 2)
    ep = "endpoint_candidate"
    mid = "midpoint_predictor"
    ep_row = out / ep / f"{ep}.json"
    work = out / "work.json"

    def rebind(kind, edit):
        row = out / kind / f"{kind}.json"
        _change(row, edit)
        _change(out / kind / "binding.json", lambda r: r.update(record_sha256=cp._sha(row.read_bytes())))

    if fault == "wrong_outgoing":
        rebind(ep, lambda r: r.update(pre_solved_z=r["incoming_z"]))
    elif fault == "different_state":
        rebind(ep, lambda r: r["state"][0].update(w=0.))  # Only the bit sign changes.
    elif fault == "missing":
        ep_row.unlink()
    elif fault == "stage_failed":
        rebind(ep, lambda r: r.update(status="failed"))
    elif fault == "swapped_binding":
        (out / ep / "binding.json").write_bytes((out / mid / "binding.json").read_bytes())
    elif fault == "wrong_mid_gauge":
        rebind(mid, lambda r: r.update(incoming_z=_gauge(state.spec, 7.)))
    elif fault == "wrong_reference":
        rebind(ep, lambda r: r.update(reference=[0.] * 13))
    elif fault == "wrong_tick":
        rebind(ep, lambda r: r.update(t=0.))
    elif fault == "work_attempted":
        _change(work, lambda r: r.update(status="attempted"))
    elif fault in ("nonfinite", "string_nan"):
        v = float("nan") if fault == "nonfinite" else "nan"
        _change(work, lambda r: r["quadratic"]["geometry_p"].update(delta=v))
    elif fault == "dust_truncated":
        _change(work, lambda r: r["dust"]["baryons"]["endpoint_defect"].pop())
    else:
        (out / "failure.json").touch()
    with pytest.raises((ValueError, FileNotFoundError), match=message):
        cp.save_checkpoint(state, reference, out, path)
    assert not path.exists()
    assert not list(path.parent.glob(".native-v1-i4-*"))


def test_refuses_to_replace_existing_file(context):
    reference, out, path, _ = context
    state = _case(out, 8, 2, 2)
    path.write_bytes(b"previous checkpoint")
    with pytest.raises(FileExistsError):
        cp.save_checkpoint(state, reference, out, path)
    assert path.read_bytes() == b"previous checkpoint"


def test_disk_write_failure_never_publishes(context, monkeypatch):
    reference, out, path, _ = context
    state = _case(out, 8, 2, 2)

    def fail(fd):
        raise OSError("injected file sync failure")

    monkeypatch.setattr(cp.os, "fsync", fail)
    with pytest.raises(OSError, match="file sync failure"):
        cp.save_checkpoint(state, reference, out, path)
    assert not path.exists()
    assert not list(path.parent.glob(".native-v1-i4-*"))


def test_directory_sync_failure_returns_no_receipt(context, monkeypatch):
    reference, out, path, _ = context
    state = _case(out, 8, 2, 2)
    real_sync = cp.os.fsync
    calls = []

    def fail_at_publish(fd):
        calls.append(fd)
        if len(calls) == 2:
            raise OSError("injected directory sync failure")
        real_sync(fd)

    monkeypatch.setattr(cp.os, "fsync", fail_at_publish)
    with pytest.raises(OSError, match="directory sync failure"):
        cp.save_checkpoint(state, reference, out, path)
    assert path.is_file()  # Visible atomically, but not a committed checkpoint without a receipt.
    with pytest.raises(ValueError, match="trusted checkpoint"):
        cp.load_checkpoint(path, reference, expected_sha256=None)


@pytest.mark.parametrize("fault, message", [
    ("truncate", "file hash mismatch"), ("wrong_digest", "file hash mismatch"),
    ("reference", "frozen reference hash mismatch"), ("runtime", "provenance mismatch"),
    ("unsupported", "attested historical"), ("source", "frozen source mismatch"),
])
def test_readback_provenance_and_content_rejection(context, monkeypatch, fault, message):
    reference, out, path, report = context
    state = _case(out, 8, 2, 2)
    digest = cp.save_checkpoint(state, reference, out, path)
    if fault == "truncate":
        path.write_bytes(path.read_bytes()[:-5])
    elif fault == "wrong_digest":
        digest = "a0" * 32
    elif fault == "reference":
        reference = b"wrong reference"
    elif fault == "runtime":
        report["openblas"]["numpy"]["sha256"] = "d0" * 32
    elif fault == "unsupported":
        report["issues"].append("wrong profile")
    elif fault == "source":
        path_name = next(iter(cp._SOURCE_PINS))
        monkeypatch.setitem(cp._SOURCE_PINS, path_name, "ef" * 32)
    with pytest.raises(ValueError, match=message):
        cp.load_checkpoint(path, reference, expected_sha256=digest)


@pytest.mark.parametrize("fault, message", [
    ("state", "wrong I4 block length"), ("tick", "accepted endpoint"),
    ("evidence", "evidence hash mismatch"), ("schema", "schema"),
    ("duplicate", "duplicate JSON"), ("wrong_bytes", "physical state or outgoing gauge"),
])
def test_rejects_internally_inconsistent_checkpoint(context, fault, message):
    reference, out, path, _ = context
    state = _case(out, 8, 2, 2)
    cp.save_checkpoint(state, reference, out, path)
    data = json.loads(path.read_bytes())
    if fault == "state":
        data["state"][0] = cp._b64(b"short")
    elif fault == "tick":
        data["tick"] = 3
    elif fault == "evidence":
        data["evidence"]["work.json"]["sha256"] = "a0" * 32
    elif fault == "schema":
        data["schema"] = "other"
    elif fault == "wrong_bytes":
        data["state"][-1] = cp._b64(np.asarray(_gauge(state.spec, 7.)).tobytes())
    raw = cp._encode(data)
    if fault == "duplicate":
        raw = b'{"tick":4,' + raw[1:]
    path.write_bytes(raw)
    # Deliberately pass the new hash to exercise payload checks beyond file integrity.
    with pytest.raises(ValueError, match=message):
        cp.load_checkpoint(path, reference, expected_sha256=cp._sha(raw))


def test_checkpoint_delivers_accepted_gauge_to_stubbed_i3_continuation(context, monkeypatch):
    from types import SimpleNamespace

    from engine import native_v1_step as step
    from engine.native_v1 import guards, witness

    reference, out, path, _ = context
    accepted = _case(out, 8, 2, 0)
    digest = cp.save_checkpoint(accepted, reference, out, path)
    restored = cp.load_checkpoint(path, reference, expected_sha256=digest)
    spec = restored.spec
    stages = []
    rate = dict(
        geometry_rates={},
        matter_rates={key: np.zeros((3, spec.resolution)) for key in SPECIES},
        weak={"scalar_rates": np.zeros((6, spec.resolution))},
    )

    def stage(value, kind, ref, output, *, candidate=None, endpoint_incoming_z=None):
        assert value is restored and value.tick == 2 and ref == reference
        assert value.packed_gauge[0] == 10.
        stages.append(kind)
        if kind == "endpoint_candidate":
            assert endpoint_incoming_z[0] == 12.  # 2*z_mid - accepted, not - the prior incoming gauge.
        result = dict(status="valid")
        output.mkdir()
        _dump(output / f"{kind}.json", result)
        return result, rate, np.asarray(_gauge(spec, 12. if len(stages) == 3 else 11.))

    def no_engine(*args, **kwargs):
        pytest.fail("unexpected real engine call")

    monkeypatch.setattr(step, "evaluate_stage", stage)
    monkeypatch.setattr(witness.C, "Integrated", lambda n: SimpleNamespace(
        n=n, R=1., Y=1., lapse=SimpleNamespace(dim=spec.gauge_shape[0] - 2)))
    monkeypatch.setattr(guards, "step_ledger", lambda *args: dict(quadratic={}, dust={}))
    monkeypatch.setattr(guards, "attempt", no_engine)
    monkeypatch.setattr(witness.R, "rate", no_engine)
    successor = step.advance_one(restored, reference, out.parent / "resumed")
    assert stages == list(cp._KINDS)
    assert (successor.tick, successor.packed_gauge[0]) == (4, 12.)
    assert (restored.tick, restored.packed_gauge[0]) == (2, 10.)
