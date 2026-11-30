"""I3 orchestration tests. No frozen rate, guard evaluation, or assembly runs."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from engine import native_v1_step as step
from engine.native_v1 import guards as G, witness as D
from engine.native_v1_contract import V1AcceptedState, V1RunSpec


KINDS = ("start", "midpoint_predictor", "endpoint_candidate")
REF = b"stub reference"


def packed(spec, first):
    result = np.zeros(spec.gauge_shape)
    result[0], result[-1] = first, 1.
    return result


def state(n=8, stride=1, tick=0):
    spec = V1RunSpec(n, stride)
    geometry = {k: np.full(shape, 5.) for k, shape in spec.geometry_shapes.items()}
    return V1AcceptedState(
        spec, tick, geometry,
        {k: (np.ones(n), np.ones(n), np.zeros(n))
         for k in ("dark_matter", "baryons", "radiation")},
        [np.ones(n) for _ in range(6)], packed(spec, 2.))


def state_bytes(v):
    return (
        v.tick,
        tuple(x.tobytes() for x in v.geometry.values()),
        tuple(x.tobytes() for row in v.matter.values() for x in row),
        tuple(x.tobytes() for x in v.scalars),
        v.packed_gauge.tobytes(),
    )


def read(path):
    return json.loads(path.read_text())


def install_stubs(monkeypatch, accepted, *, fail_phase=None):
    spec = accepted.spec
    n = spec.resolution
    h = spec.dt
    events = []
    rates = [
        dict(geometry_rates={"p": np.full(3*n+4, f), "K": f},
             matter_rates={k: [[f] * n] * 3 for k in accepted.matter},
             weak={"scalar_rates": [[f] * n] * 6})
        for f in (4., 12., 1000.)
    ]

    def stage(value, kind, reference, out, *, candidate=None, endpoint_incoming_z=None):
        events.append(kind)
        index = KINDS.index(kind)
        assert value is accepted and reference == REF
        assert value.packed_gauge.tobytes() == packed(spec, 2.).tobytes()
        if index == 0:
            assert candidate is None and endpoint_incoming_z is None
        else:
            x, matter, scalars = candidate
            inc = 2*h if index == 1 else 12*h
            np.testing.assert_array_equal(x["p"], 5. + inc)
            np.testing.assert_array_equal(x["incoming"], 5.)
            np.testing.assert_array_equal(x["K"], 5. + inc)
            np.testing.assert_array_equal(matter["baryons"][0], 1. + inc)
            np.testing.assert_array_equal(scalars[0], 1. + inc)
            if index == 1:
                assert endpoint_incoming_z is None
            else:
                np.testing.assert_array_equal(endpoint_incoming_z, packed(spec, 4.))
        out.mkdir()
        rec = {"status": "failed" if kind == fail_phase else "valid"}
        G.write(out / f"{kind}.json", rec)
        G.write(out / "binding.json", rec)
        if kind == fail_phase:
            raise G.Stop("injected stage guard")
        return rec, rates[index], packed(spec, (100., 3., 7.)[index])

    def assembly(requested_n):
        assert requested_n == n
        return SimpleNamespace(n=n, R=1., Y=1., lapse=SimpleNamespace(dim=2*n+2))

    def work(witness, assembly_obj, x0, r0, xm, rm, xp, rp, dt):
        events.append("ledger")
        assert witness is D and assembly_obj.n == n and dt == h
        assert r0 is rates[0] and rm is rates[1] and rp is rates[2]
        for x, value in zip((x0, xm, xp), (5., 5.+2*h, 5.+12*h), strict=True):
            np.testing.assert_array_equal(x[0]["p"], value)
        val = np.array([np.nan if fail_phase == "work" else 0.25])
        return {"quadratic": {"origin": {"delta": val}}, "dust": {}}

    monkeypatch.setattr(step, "evaluate_stage", stage)
    monkeypatch.setattr(D.C, "Integrated", assembly)
    monkeypatch.setattr(G, "step_ledger", work)
    # Tripwires: the stubs must never call the numerical engine.
    def no_engine(*args, **kwargs):
        pytest.fail("numerical engine unexpectedly called")
    monkeypatch.setattr(G, "attempt", no_engine)
    monkeypatch.setattr(D.R, "rate", no_engine)
    return events


@pytest.mark.parametrize("n", (8, 16))
@pytest.mark.parametrize("stride", (1, 2))
def test_accepts_exactly_one_step_after_valid_work(tmp_path, monkeypatch, n, stride):
    original = state(n, stride, tick=stride)
    before = state_bytes(original)
    events = install_stubs(monkeypatch, original)
    out = tmp_path / "step"
    result = step.advance_one(original, REF, out)
    assert events == [*KINDS, "ledger"]
    assert state_bytes(original) == before
    assert result.tick == 2*stride
    assert (result.spec.resolution, result.spec.stride) == (n, stride)
    assert result.packed_gauge.tobytes() == packed(original.spec, 7.).tobytes()
    assert result.geometry["p"].tobytes() == np.full(3*n+4, 5. + 12*original.spec.dt).tobytes()
    assert result.geometry["incoming"].tobytes() == original.geometry["incoming"].tobytes()
    assert read(out / "work.json") == {"status": "valid",
        "quadratic": {"origin": {"delta": [0.25]}}, "dust": {}}
    assert not (out / "failure.json").exists()
    for kind in KINDS:
        assert read(out / kind / f"{kind}.json")["status"] == "valid"
    with pytest.raises(FileExistsError):
        step.advance_one(original, REF, out)
    assert events == [*KINDS, "ledger"]


@pytest.mark.parametrize("kind", KINDS)
def test_stage_failure_stops_and_preserves_records(tmp_path, monkeypatch, kind):
    original = state()
    before = state_bytes(original)
    events = install_stubs(monkeypatch, original, fail_phase=kind)
    out = tmp_path / "step"
    with pytest.raises(G.Stop, match="injected stage guard"):
        step.advance_one(original, REF, out)
    assert events == list(KINDS[:KINDS.index(kind)+1])
    assert state_bytes(original) == before
    for attempted in events:
        expected = "failed" if attempted == kind else "valid"
        assert read(out / attempted / f"{attempted}.json")["status"] == expected
        assert read(out / attempted / "binding.json")["status"] == expected
    assert not (out / "work.json").exists()
    assert read(out / "failure.json")["phase"] == kind


def test_nonfinite_ledger_rejects_after_all_stages(tmp_path, monkeypatch):
    original = state(stride=2)
    before = state_bytes(original)
    events = install_stubs(monkeypatch, original, fail_phase="work")
    out = tmp_path / "step"
    with pytest.raises(G.Stop, match="nonfinite finite-step ledger"):
        step.advance_one(original, REF, out)
    assert events == [*KINDS, "ledger"]
    assert state_bytes(original) == before
    for kind in KINDS:
        assert read(out / kind / f"{kind}.json")["status"] == "valid"
    assert read(out / "work.json")["status"] == "failed"
    assert read(out / "failure.json")["phase"] == "work"


def test_work_write_failure_does_not_accept_step(tmp_path, monkeypatch):
    original = state()
    before = state_bytes(original)
    events = install_stubs(monkeypatch, original)
    out = tmp_path / "step"
    write = G.write

    def write_with_failure(path, data):
        if path.name == "work.json" and data["status"] == "valid":
            raise OSError("injected write failure")
        write(path, data)

    monkeypatch.setattr(G, "write", write_with_failure)
    with pytest.raises(OSError, match="injected write failure"):
        step.advance_one(original, REF, out)
    assert events == [*KINDS, "ledger"]
    assert state_bytes(original) == before
    assert read(out / "work.json")["status"] == "failed"


@pytest.mark.parametrize("original", (object(), state(stride=2, tick=8)))
def test_invalid_or_exhausted_input_never_calls_stage(tmp_path, monkeypatch, original):
    def no_stage(*args, **kwargs):
        pytest.fail("stage called after invalid input")
    monkeypatch.setattr(step, "evaluate_stage", no_stage)
    out = tmp_path / "step"
    with pytest.raises(ValueError):
        step.advance_one(original, REF, out)
    assert not out.exists()
