"""Explicit pytest checks for the solver-free caller on the two saved endpoints.

Set P4_SAVED_WALL_EVIDENCE to the directory containing the three pinned ZIPs
and pass this file to pytest explicitly from the repository root.
"""
from dataclasses import replace
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest

from engine import lattice_wall
from engine.sd_p4_wall_install import PAIR, WallCheckpoint, reload
from engine.sd_p4_zero_step import Stream, prepare_bound_wall_source
from engine.stress_energy import assemble_total_stress_energy

from research.sd_p4_coupled import saved_wall_source


def _archive(name, expected):
    directory = Path(os.environ["P4_SAVED_WALL_EVIDENCE"])
    payload = (directory / name).read_bytes()
    assert sha256(payload).hexdigest() == expected
    return ZipFile(BytesIO(payload))


@pytest.fixture(scope="module")
def evidence():
    with (
        _archive("P4-wall-midpoint-R2-first-run.zip",
                 "abc3cab390b6ea2c220937ec1c43fcda10a5ebf522074c9f5f96fc87a299f298") as saved,
        _archive("P4-native-wall-install-R3-first-receipt.zip",
                 "b0db64471294a8eec635b5c878868e73848d9d85467143878f78ad075ddd658e") as native,
        _archive("P4-bound-wall-source-guard-R2-review.zip",
                 "16c6cf52931be1ce3bb3916936dd3ee44332900150cf9a9956eb4a644a944dc0") as guard,
    ):
        expected = {row["tick"]: row["rows"] for row in json.loads(guard.read("oracle.json"))}
        projection = {case["tick"]: case["projection"] for case in json.loads(guard.read("result.json"))}
        return {
            tick: (WallCheckpoint(native.read(stem + ".npz"), native.read(stem + ".companion.json")),
                   saved.read(PAIR[tick - 1] + ".checkpoint"), expected[tick], projection[tick])
            for tick, stem in ((1, "post-branch-sibling"), (2, "published-reload"))
        }


@pytest.mark.parametrize("tick", (1, 2))
def test_saved_readback_matches_oracle_and_is_detached(evidence, tick, monkeypatch):
    bundle, saved, rows, projection = evidence[tick]
    before = (sha256(bundle.native_npz).digest(), sha256(bundle.companion).digest())
    view = reload(bundle, saved, tick=tick, enabled=True)
    ledger_before = json.dumps(view.ledger, sort_keys=True)
    real_mint = saved_wall_source.prepare_bound_wall_source
    minted = []

    def mint(*args, **kwargs):
        assert type(args[4]) is tuple
        minted.append(args[:4])
        return real_mint(*args, **kwargs)

    monkeypatch.setattr(saved_wall_source, "prepare_bound_wall_source", mint)
    observer = saved_wall_source.observe
    result = observer(bundle, saved, tick=tick, enabled=True)
    assert len(minted) == 1
    assert (result.wall_tick, result.tau_wall, result.checkpoint_sha256) == (
        tick, tick * 2**-11, PAIR[tick - 1]
    )
    stress = result.stress
    assert set(stress) == {"rho", "j", "pr", "pt"}
    delta_q = 4 * np.pi * (stress["rho"] + stress["pr"] + 2 * stress["pt"])
    stream_ids = {row["species"]: row["ident"] for row in view.roster}
    for expected, measured, leg in zip(rows, projection, result.exchange, strict=True):
        cell = expected["node"]
        assert (leg.cell, leg.stream_id) == (cell, stream_ids[expected["species"]])
        assert (cell, expected["species"]) == (measured["node"], measured["species"])
        np.testing.assert_allclose(
            [values[cell] for values in stress.values()],
            [measured["delta_stress"][name] for name in stress], rtol=2e-12, atol=2e-15,
        )
        np.testing.assert_allclose(
            [delta_q[cell], result.scalar_charge[cell], leg.matter_energy, leg.matter_momentum,
             leg.scalar_energy, leg.scalar_momentum],
            [expected["delta_Q"], expected["charge"], expected["matter_E"], expected["matter_p"],
             -expected["matter_E"], -expected["matter_p"]], rtol=2e-12, atol=2e-15,
        )
    outside = np.ones(result.scalar_charge.shape, dtype=bool)
    outside[[row["node"] for row in rows]] = False
    assert all(not np.any(values[outside]) for values in (*stress.values(), result.scalar_charge))

    copied_stress = {name: values.copy() for name, values in stress.items()}
    copied_charge = result.scalar_charge.copy()
    copied_total = {name: values.copy() for name, values in vars(result.total_stress).items()}
    copied_pi = result.scalar_pi_source.copy()
    for values in (*stress.values(), result.scalar_charge, result.scalar_pi_source,
                   *vars(result.total_stress).values()):
        values[:] = 0
    stress.clear()
    replay = observer(bundle, saved, tick=tick, enabled=True)
    assert len(minted) == 2 and minted[0][0] is not minted[1][0]
    assert set(replay.stress) == set(copied_stress)
    for name, expected in copied_stress.items():
        assert replay.stress[name].tobytes() == expected.tobytes()
    assert replay.scalar_charge.tobytes() == copied_charge.tobytes()
    assert replay.scalar_pi_source.tobytes() == copied_pi.tobytes()
    for name, values in vars(replay.total_stress).items():
        assert values.tobytes() == copied_total[name].tobytes()
    assert result.exchange == replay.exchange
    assert (sha256(bundle.native_npz).digest(), sha256(bundle.companion).digest()) == before
    assert json.dumps(reload(bundle, saved, tick=tick, enabled=True).ledger,
                      sort_keys=True) == ledger_before


@pytest.mark.parametrize("tick", (1, 2))
def test_saved_source_enters_stress_once_and_closes_signed_legs(evidence, tick):
    bundle, saved, rows, _ = evidence[tick]
    state = reload(bundle, saved, tick=tick, enabled=True).state
    g, q, f, m = state.grid, state.geometry, state.scalars, state.matter
    result = saved_wall_source.observe(bundle, saved, tick=tick, enabled=True)
    empty, empty_legs = prepare_bound_wall_source(g, q, f, m, (), enabled=True)
    assert not empty_legs
    background = assemble_total_stress_energy(g, q, f, m, p4_zero_step=empty)
    for name, values in vars(background).items():
        resolved = result.stress.get(name)
        expected = values if resolved is None else values + resolved
        assert getattr(result.total_stress, name).tobytes() == expected.tobytes(), name

    cells = [row["node"] for row in rows]
    assert len(set(cells)) == len(cells)
    oracle_pi = np.zeros(g.n)
    oracle_pi[cells] = q.alpha[cells] * [row["charge"] for row in rows]
    assert any(q.alpha[cell] != 1.0 for cell in cells)
    np.testing.assert_allclose(result.scalar_pi_source, oracle_pi, rtol=2e-12, atol=2e-15)

    for cell, leg in zip(cells, result.exchange, strict=True):
        phi = f.phi
        gradient = (phi[cell - 2] - 8 * phi[cell - 1] + 8 * phi[cell + 1] - phi[cell + 2]) / (12 * g.dr)
        volume_density = np.sqrt(q.a[cell]) * q.b[cell] * g.centers[cell]**2 / q.X[cell]**3
        scalar_energy = volume_density * oracle_pi[cell] * f.Pi[cell]
        scalar_momentum = -volume_density * oracle_pi[cell] * gradient
        np.testing.assert_allclose(
            [leg.matter_energy, leg.matter_momentum, leg.scalar_energy, leg.scalar_momentum],
            [-scalar_energy, -scalar_momentum, scalar_energy, scalar_momentum],
            rtol=2e-12, atol=2e-15,
        )


def test_disabled_source_refuses_before_reload(monkeypatch):
    def touched(*args, **kwargs):
        pytest.fail("reload reached without explicit opt-in")

    monkeypatch.setattr(saved_wall_source, "reload", touched)
    for options in ({}, {"enabled": False}, {"enabled": 1}):
        with pytest.raises(ValueError, match="explicit P4 saved wall source opt-in"):
            saved_wall_source.observe(None, None, tick=1, **options)


@pytest.mark.parametrize("tick", (1, 2))
def test_mixed_endpoint_and_forged_roster_refuse_before_mint(evidence, tick, monkeypatch):
    bundle, saved, *_ = evidence[tick]
    other_bundle, other_saved, *_ = evidence[3 - tick]

    def touched(*args, **kwargs):
        pytest.fail("mint reached with mismatched endpoint provenance")

    monkeypatch.setattr(saved_wall_source, "prepare_bound_wall_source", touched)
    observer = saved_wall_source.observe
    with pytest.raises(ValueError, match="wrong trusted wall endpoint"):
        observer(bundle, other_saved, tick=tick, enabled=True)
    with pytest.raises(ValueError, match="wrong trusted wall endpoint"):
        observer(bundle, saved, tick=3 - tick, enabled=True)
    with pytest.raises(ValueError, match="native checkpoint field mismatch|wall companion mismatch"):
        observer(other_bundle, saved, tick=tick, enabled=True)
    for key in ("roster", "tick"):
        companion = json.loads(bundle.companion)
        companion[key] = json.loads(other_bundle.companion)[key]
        forged = replace(bundle, companion=json.dumps(companion, sort_keys=True,
                                                      separators=(",", ":")).encode())
        with pytest.raises(ValueError, match="wall companion mismatch"):
            observer(forged, saved, tick=tick, enabled=True)


def test_rehashed_native_value_and_companion_metadata_refuse_before_mint(evidence, monkeypatch):
    bundle, saved, *_ = evidence[2]

    def touched(*args, **kwargs):
        pytest.fail("mint reached with altered native fields or wall metadata")

    monkeypatch.setattr(saved_wall_source, "prepare_bound_wall_source", touched)
    observer = saved_wall_source.observe
    encode = {"sort_keys": True, "separators": (",", ":")}
    with np.load(BytesIO(bundle.native_npz), allow_pickle=False) as original:
        arrays = {name: original[name] for name in original.files}
    arrays["alpha"][5] = np.nextafter(arrays["alpha"][5], np.inf)
    stream = BytesIO()
    np.savez(stream, **arrays)
    payload = stream.getvalue()
    meta = json.loads(bundle.companion)
    meta["native_sha"] = sha256(payload).hexdigest()
    rehashed = WallCheckpoint(payload, json.dumps(meta, **encode).encode())
    with pytest.raises(ValueError, match="native checkpoint field mismatch: alpha"):
        observer(rehashed, saved, tick=2, enabled=True)

    for key, different in (("accepted_kdot", 0.0.hex()), ("tau_wall", 0.0.hex()),
                           ("ledger", []), ("held", "00"), ("trusted_sha", PAIR[0])):
        meta = json.loads(bundle.companion)
        assert meta[key] != different
        meta[key] = different
        altered = replace(bundle, companion=json.dumps(meta, **encode).encode())
        with pytest.raises(ValueError, match="wall companion mismatch"):
            observer(altered, saved, tick=2, enabled=True)


@pytest.mark.parametrize("name", ("a", "b", "Aa", "Lambda"))
@pytest.mark.parametrize("tick", (1, 2))
def test_saved_token_refuses_equal_copy_and_expires_on_rebind(evidence, tick, name):
    bundle, saved, *_ = evidence[tick]
    state = reload(bundle, saved, tick=tick, enabled=True).state
    g, q, f, m = state.grid, state.geometry, state.scalars, state.matter
    rows = (Stream(5, "probe", "d", 0.01, 0.3, 0.0),)
    mint = prepare_bound_wall_source
    token, legs = mint(g, q, f, m, rows, enabled=True)
    before = token.stress(g, q, f, m), token.scalar_charge(g, q, f, None)
    original = getattr(q, name)
    duplicate = original.copy()
    wrong = replace(g, tensor_fields=replace(g.tensor_fields, **{name: duplicate}))
    with pytest.raises(ValueError, match=f"stale tensor reference: {name}"):
        mint(wrong, q, f, m, rows, enabled=True)
    setattr(q, name, duplicate)
    assert getattr(g.tensor_fields, name) is original and duplicate.tobytes() == original.tobytes()
    for check in (lambda: mint(g, q, f, m, rows, enabled=True),
                  lambda: token.stress(g, q, f, m), lambda: token.scalar_charge(g, q, f, None)):
        with pytest.raises(ValueError, match=f"stale tensor reference: {name}"):
            check()
    rebound = lattice_wall.bind(g, q)
    with pytest.raises(ValueError, match="different frozen slice"):
        token.stress(rebound, q, f, m)
    with pytest.raises(ValueError, match="different frozen slice"):
        token.scalar_charge(rebound, q, f, None)
    fresh, fresh_legs = mint(rebound, q, f, m, rows, enabled=True)
    assert fresh_legs == legs
    for name, values in fresh.stress(rebound, q, f, m).items():
        assert values.tobytes() == before[0][name].tobytes()
    assert fresh.scalar_charge(rebound, q, f, None).tobytes() == before[1].tobytes()


def test_token_refuses_charged_dust_and_legacy_scalar_charge(evidence):
    bundle, saved, *_ = evidence[1]
    state = reload(bundle, saved, tick=1, enabled=True).state
    g, q, f, m = state.grid, state.geometry, state.scalars, state.matter
    rows = (Stream(5, "probe", "d", 0.01, 0.3, 0.0),)
    charged = replace(m, charged_dust=m.dark_matter)
    with pytest.raises(ValueError, match="does not accept charged dust"):
        prepare_bound_wall_source(g, q, f, charged, rows, enabled=True)
    token, _ = prepare_bound_wall_source(g, q, f, m, rows, enabled=True)
    rho_dm = np.zeros(g.n)
    rho_dm[5] = 1e-10
    with pytest.raises(ValueError, match="legacy scalar charge overlap"):
        token.scalar_charge(g, q, f, rho_dm)
