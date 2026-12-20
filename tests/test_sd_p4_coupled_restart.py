"""F22 tests on a fixed manufactured four-step case, not an owner physics tape."""
from dataclasses import asdict, replace
import json
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import numpy as np
import pytest

from engine import sd_p4_coupled_restart as f22
from research.sd_p4_f21.composition_controls import manufacture

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "research/sd_p4_f22/fixed_four.json"


def manufactured_tape(energy=.125, momentum=-.03125, fault=None):
    """Artificial, separately cancelling owner legs, never a physical score."""
    def build(stages):
        stage = stages[-1]
        common = (stage.stage_id, stage.producer.digest, "manifested-pair")
        left = f22.Leg(*common, "field", -energy, momentum)
        right = f22.Leg(*common, "geometry", energy, -momentum)
        if fault == "momentum":
            right = replace(right, momentum=2 * right.momentum)
        elif fault == "energy":
            right = replace(right, energy=2 * right.energy)
        elif fault == "receipt":
            right = replace(right, producer_sha="0" * 64)
        elif fault == "missing":
            return f22.ManufacturedTape((left,))
        elif fault == "duplicate":
            return f22.ManufacturedTape((left, left, right))
        return f22.ManufacturedTape((left, right))
    return build


def advance(config, path, state, stop, expected, tape):
    """Use the frontier returned by each accepted transaction, not the file."""
    accepted = []
    while state.index < stop:
        result = f22.prepare(config, state, artificial_tape=tape, enabled=True)
        expected = f22.accept(config, path, result, expected=expected, enabled=True)
        state = result.post
        accepted.append(asdict(expected))
    return state, accepted


@pytest.fixture(scope="module")
def seed():
    _, geo, q, p = manufacture(24)
    config = f22.Fixed(n=24, n_fine=96, radius=6., dt=.006, medium=1.,
                       source_scale=.001, lambda_m=1.25, seed_sha=f22.seed_sha(geo, q, p),
                       scope="manufactured:F21-detached-fixed-four")
    return config, f22.initialize(config, geo, q, p)


def build(path, seed, stop, tape=None):
    config, initial = seed
    anchor = f22.seal_initial(config, path, initial, enabled=True)
    return advance(config, path, initial, stop, anchor,
                   manufactured_tape() if tape is None else tape)


@pytest.fixture(scope="module")
def clean(seed, tmp_path_factory):
    path = tmp_path_factory.mktemp("f22-clean") / "state.json"
    state, receipts = build(path, seed, 4)
    return path.read_bytes(), state, receipts


def worker(folder):
    folder = Path(folder)
    config = f22.Fixed(**json.loads((folder / "config.json").read_text()))
    expected = f22.Frontier(**json.loads((folder / "trusted.json").read_text()))
    p = folder / "restart.json"
    raw = p.read_bytes()
    with (
        patch.object(f22.f21, "evaluate_stage", side_effect=AssertionError("stage on reload")),
        patch.object(f22.f21, "coupled_trial", side_effect=AssertionError("step on reload")),
    ):
        restored = f22.resume(config, raw, expected=expected)
    assert f22.encode(config, restored) == raw
    assert all(not a.flags.writeable for a in restored.state.values())
    _, outputs = advance(config, p, restored, 4, expected, manufactured_tape())
    print(json.dumps(dict(pid=os.getpid(), resumed=asdict(expected), successors=outputs)))


def test_f22_fresh_process_restart(seed, clean, tmp_path):
    config, _ = seed
    known_bytes, known_state, known_receipts = clean
    path = tmp_path / "restart.json"
    mid, receipts = build(path, seed, 2)
    assert receipts == known_receipts[:2]
    # Pass the prior accepted receipt separately; never parse it from the checkpoint.
    (tmp_path / "config.json").write_text(json.dumps(asdict(config)))
    (tmp_path / "trusted.json").write_text(json.dumps(receipts[-1]))
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(
        filter(None, (str(ROOT), os.environ.get("PYTHONPATH")))))
    result = json.loads(subprocess.check_output(
        [sys.executable, "-B", str(Path(__file__).resolve()), "worker", str(tmp_path)],
        env=env, cwd=ROOT, text=True, timeout=60,
    ))
    assert result["pid"] != os.getpid()
    assert result["resumed"] == receipts[-1] == asdict(f22.frontier(mid))
    assert result["successors"] == known_receipts[2:]
    assert path.read_bytes() == known_bytes
    final = f22.resume(config, path.read_bytes(), expected=f22.Frontier(**known_receipts[-1]))
    assert all(final.state[k].tobytes() == known_state.state[k].tobytes() for k in f22.FIELDS)
    assert final.ledger == known_state.ledger and final.head == known_state.head
    assert final.tau == 4 * config.dt


def test_f22_wrong_arm_and_noncanonical_checkpoint_rejected(seed, tmp_path):
    config, _ = seed
    path = tmp_path / "state.json"
    _, receipts = build(path, seed, 2)
    raw = path.read_bytes()
    expected = f22.Frontier(**receipts[-1])
    with pytest.raises(f22.Refused, match="checkpoint identity, arm or index mismatch"):
        f22.resume(replace(config, arm="mirror"), raw, expected=expected)
    with pytest.raises(f22.Refused, match="checkpoint payload or representation differs"):
        f22.resume(config, raw + b"\n", expected=expected)


def rehash(data):
    return f22._canon(dict(data=data, sha256=f22._sha(f22._canon(data))))


def test_f22_equal_tick_frontier_swap_rejected(seed, clean, tmp_path):
    config, _ = seed
    primary, alternate = tmp_path / "primary.json", tmp_path / "alternate.json"
    orig, orig_receipts = build(primary, seed, 2)
    alt, alt_receipts = build(alternate, seed, 2, manufactured_tape(energy=.25))
    expected = f22.Frontier(**orig_receipts[-1])
    other = f22.Frontier(**alt_receipts[-1])
    assert alt.index == orig.index and other.state_sha == expected.state_sha
    assert other.head != expected.head
    b = json.loads(alternate.read_bytes())["data"]
    a = json.loads(primary.read_bytes())["data"]
    a.update(ledger=b["ledger"], head=b["head"])
    hybrid = rehash(a)
    # This is a fully valid same-state alternate chain, not malformed input.
    assert f22.frontier(f22.resume(config, hybrid, expected=other)) == other
    with pytest.raises(f22.Refused, match="checkpoint differs from independently trusted frontier"):
        f22.resume(config, hybrid, expected=expected)

    a = json.loads(primary.read_bytes())["data"]
    final = json.loads(clean[0])["data"]
    a["arrays"]["p"] = final["arrays"]["p"]
    a["state_sha"] = final["state_sha"]
    with pytest.raises(f22.Refused, match="ledger frontier does not bind checkpoint payload"):
        f22.resume(config, rehash(a), expected=expected)


def test_f22_stage_and_late_veto_atomicity(seed, clean, tmp_path):
    config, s0 = seed
    path = tmp_path / "state.json"
    mid, receipts = build(path, seed, 2)
    expected = f22.Frontier(**receipts[-1])
    before = path.read_bytes()
    apply_stage = f22.f21.evaluate_stage
    for fail in ("pirk1-primary", "pirk2-primary"):
        def stopper(*args, **kw):
            if kw["stage_id"].rsplit(":", 1)[-1] == fail:
                raise f22.Refused(f"manufactured veto at {fail}")
            return apply_stage(*args, **kw)

        with (
            patch.object(f22.f21, "evaluate_stage", side_effect=stopper),
            patch.object(f22.atomic_io, "atomic_write_text", side_effect=AssertionError("stage wrote")),
            pytest.raises(f22.Refused, match=f"manufactured veto at {fail}"),
        ):
            f22.prepare(config, mid, artificial_tape=manufactured_tape(), enabled=True)
        assert path.read_bytes() == before == f22.encode(config, mid)

    pending = f22.prepare(config, mid, artificial_tape=manufactured_tape(), enabled=True)

    def veto(post):
        exchange = json.loads(post.ledger[-1])["owner_exchange"]
        assert exchange["status"] == "manufactured-transaction-fixture"
        assert len(exchange["legs"]) == 2
        assert {leg["owner"] for leg in exchange["legs"]} == {"field", "geometry"}
        assert post.index == 3 and post.tau == 3 * config.dt and post.head != mid.head
        assert path.read_bytes() == before
        return False

    with (
        patch.object(f22.atomic_io, "atomic_write_text", side_effect=AssertionError("write before veto")),
        pytest.raises(f22.Refused, match="late veto after both posting legs staged"),
    ):
        f22.accept(config, path, pending, expected=expected, veto=veto, enabled=True)
    assert path.read_bytes() == before == f22.encode(config, mid)
    existing = set(tmp_path.iterdir())
    with (
        patch.object(f22.atomic_io.os, "replace", side_effect=OSError("pre-replace interruption")),
        pytest.raises(OSError, match="pre-replace interruption"),
    ):
        f22.accept(config, path, pending, expected=expected, enabled=True)
    assert path.read_bytes() == before == f22.encode(config, mid)
    assert set(tmp_path.iterdir()) == existing

    for fault, reason in {
        "momentum": "owner pair must cancel separately",
        "energy": "owner pair must cancel separately",
        "receipt": "owner leg does not bind",
        "missing": "unpaired posting",
        "duplicate": "duplicate owner leg",
    }.items():
        with pytest.raises(f22.Refused, match=reason):
            f22.prepare(config, mid, artificial_tape=manufactured_tape(fault=fault), enabled=True)
    assert path.read_bytes() == before
    recovered, _ = advance(config, path, mid, 4, expected, manufactured_tape())
    assert path.read_bytes() == clean[0] and recovered.ledger == clean[1].ledger
    with pytest.raises(f22.Refused, match="index mismatch"):
        f22.accept(config, path, pending, expected=expected, enabled=True)
    with pytest.raises(f22.Refused, match="refusing to replace"):
        f22.seal_initial(config, path, s0, enabled=True)
    assert path.read_bytes() == clean[0]


def test_f22_fixed_four_step_pinned_regression(seed, clean):
    config, initial = seed
    fixture = json.loads(FIXTURE.read_text())
    raw, end, receipts = clean
    with pytest.raises(f22.Refused, match="explicit manufactured C trial required"):
        f22.prepare(config, initial)
    bare = json.loads(f22.prepare(config, initial, enabled=True).post.ledger[-1])
    assert bare["owner_exchange"] == {"status": "unavailable", "legs": []}
    assert bare["wall"]["status"] == "fixed-wall-no-displacement"
    assert f22._wire_number(bare["wall"]["work"]) == 0.
    assert any(f22._wire_number(x) != 0. for x in bare["wall"]["traction"])
    assert bare["medium"] == {"status": "prescribed-frozen", "work": 0.0.hex()}

    assert end.index == 4 and end.tau.hex() == fixture["tau"]
    ledger = [json.loads(row) for row in end.ledger]
    assert [r["tick"] for r in ledger] == [1, 2, 3, 4]
    for row in ledger:
        actual = {v["id"]: v["producer_sha"] for v in row["stages"]}
        predictor = {v["id"] for v in row["predictors"]}
        exchange = row["owner_exchange"]
        assert exchange["status"] == "manufactured-transaction-fixture"
        assert len(actual) == 8 and len(predictor) == 2 and not actual.keys() & predictor
        legs = exchange["legs"]
        assert len(legs) == 2 and [leg["owner"] for leg in legs] == ["field", "geometry"]
        assert all(actual[leg["stage_id"]] == leg["producer_sha"] for leg in legs)
        assert [f22._wire_number(x["energy"]) for x in legs] == [-.125, .125]
        assert [f22._wire_number(x["momentum"]) for x in legs] == [-.03125, .03125]
    assert len({row["owner_exchange"]["legs"][0]["producer_sha"] for row in ledger}) == 4

    # Always compare ALL arrays to the archived, pre-rebase physical endpoint.
    # Ordinary CI may use a different CPU/BLAS; allow 64 binary64 eps per
    # max(1, magnitude), exclusively for this independent reference comparison.
    # Restart-vs-clean in this suite stays byte-exact on every runtime.
    assert set(fixture["arrays"]) == set(f22.FIELDS)
    assert f22._sha(f22._canon(fixture["arrays"])) == fixture["state_arrays_sha"]
    for key, got in end.state.items():
        want = np.frombuffer(bytes.fromhex(fixture["arrays"][key]), dtype="<f8").reshape(got.shape)
        scale = np.maximum(1., abs(want))
        np.testing.assert_allclose((got - want) / scale, np.zeros_like(want), rtol=0.,
            atol=64 * np.finfo(np.float64).eps, err_msg=f"pinned four-step reference: {key}")
    if os.environ.get("P4_F22_EXACT_READBACK") == "1":
        # Deliberate opt-in for the reported recorded runtime. Never swap the
        # fixture or silently skip when an exact comparison is requested.
        assert config.spec()["runtime"] == fixture["exact_runtime"]
        assert f22._wire(end.state) == fixture["arrays"]
        assert receipts[-1] == fixture["rebased_frontier"] == asdict(f22.frontier(end))
        assert f22._sha(raw) == fixture["rebased_checkpoint_sha"]


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "worker":
        raise SystemExit("Run through pytest; worker mode is private to the test.")
    worker(sys.argv[2])
