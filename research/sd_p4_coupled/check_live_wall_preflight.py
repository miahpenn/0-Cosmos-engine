"""Explicit controls with a recorded lapse substituted for the direct solve."""
from dataclasses import replace
from hashlib import sha256
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest

from engine.handoff import HandoffPoint
from engine.sd_p4_wall_install import PAIR, reload

from research.sd_p4_coupled import legacy_step_parity as parity, live_wall_stage as stage
from research.sd_p4_coupled import live_wall_receipt as receipt
from research.sd_p4_coupled.check_saved_wall_source import _archive, evidence


def test_conditioning_routes_to_one_direct_solve_and_rebinds(evidence, monkeypatch):
    bundle, saved, *_ = evidence[1]
    saved_view = reload(bundle, saved, tick=1, enabled=True)
    alpha = saved_view.state.geometry.alpha.copy()
    alpha[5] = np.nextafter(alpha[5], np.inf)
    solve = Mock(return_value=(alpha, saved_view.kdot))
    monkeypatch.setattr(stage.reference, "direct", solve)

    bound = []
    real_bind = stage._bound_projection

    def bind(state, packets):
        operands = state.grid, state.geometry, state.scalars, state.matter
        if bound:
            with pytest.raises(ValueError, match="different frozen slice"):
                bound[0].stress(*operands)
            with pytest.raises(ValueError, match="different frozen slice"):
                bound[0].scalar_charge(*operands[:3], None)
        binding = real_bind(state, packets)
        bound.append(binding[0])
        return binding

    monkeypatch.setattr(stage, "_bound_projection", bind)
    result = stage.condition_tick_one(bundle, saved, enabled=True)
    solve.assert_called_once()
    assert len(bound) == 2 and bound[0] is not bound[1]
    np.testing.assert_array_equal(result.alpha, alpha)
    assert result.alpha_last_centre == alpha[-1] == 1.0
    assert result.alpha_face != result.alpha_last_centre
    assert max(result.native_row_max, result.assembled_row_max) <= result.row_cap
    assert result.kdot == saved_view.kdot and len(result.exchange) == 4
    assert not result.alpha_bytes_match and result.kdot_bytes_match and result.alpha_face_bytes_match
    assert np.count_nonzero(result.alpha_delta) == 1 and result.alpha_delta[5] > 0
    assert result.kdot_delta == result.alpha_face_delta == 0.0
    assert (result.checkpoint_sha256, result.wall_tick, result.tau_wall, result.coordinate_time) == (
        PAIR[0], 1, saved_view.tau_wall, saved_view.state.t
    )
    reloaded = reload(bundle, saved, tick=1, enabled=True)
    assert reloaded.state.geometry.alpha.tobytes() == saved_view.state.geometry.alpha.tobytes()
    assert reloaded.ledger == saved_view.ledger


def test_conditioning_refuses_disabled_and_wrong_tick_before_solve(evidence, monkeypatch):
    solve = Mock(side_effect=AssertionError("direct stage was entered"))
    monkeypatch.setattr(stage.reference, "direct", solve)
    for options in ({}, {"enabled": False}, {"enabled": 1}):
        with pytest.raises(ValueError, match="explicit P4 live wall conditioning opt-in"):
            stage.condition_tick_one(None, None, **options)
    bundle, saved, *_ = evidence[2]
    with pytest.raises(ValueError, match="wrong trusted wall endpoint"):
        stage.condition_tick_one(bundle, saved, enabled=True)
    solve.assert_not_called()


@pytest.mark.parametrize("fault", ("nonpositive", "invalid_row"))
def test_trial_refuses_invalid_lapse(evidence, monkeypatch, fault):
    bundle, saved, *_ = evidence[1]
    archived = reload(bundle, saved, tick=1, enabled=True)
    alpha = archived.state.geometry.alpha.copy()
    alpha[6] = -1.0 if fault == "nonpositive" else alpha[6] + 1e-6
    monkeypatch.setattr(stage.reference, "direct", Mock(return_value=(alpha, archived.kdot)))
    with pytest.raises(ValueError, match="invalid P4 direct wall lapse|P4 direct wall row"):
        stage.condition_tick_one(bundle, saved, enabled=True)


def test_pinned_trial_refuses_a_wrong_runtime_before_conditioning(monkeypatch):
    attest = Mock(return_value="actual-runtime")
    solver_entry = Mock(side_effect=AssertionError("wall condition entered"))
    monkeypatch.setattr(receipt.provenance, "_attest", attest)
    monkeypatch.setattr(receipt.stage, "condition_tick_one", solver_entry)
    # Test the runtime boundary without replacing the session's solver-free guard.
    monkeypatch.setattr(receipt.sys, "getprofile", lambda: None)
    with pytest.raises(ValueError, match="runtime differs"):
        receipt.record(None, None, expected_head=parity.BASELINE, expected_runtime_sha256="other",
                       enabled=True)
    solver_entry.assert_not_called()


def test_direct_solve_counter_rejects_extra_solves_and_legacy_calls():
    def frame(code, module, parent=None):
        return SimpleNamespace(f_code=code, f_globals={"__name__": module}, f_back=parent)

    direct = SimpleNamespace(co_name="direct")
    solve = SimpleNamespace(co_name="solve")
    direct_frame = frame(direct, "check_wall_direct_comparison")
    dense_frame = frame(solve, "numpy.linalg", direct_frame)
    counts = [0, 0]
    receipt._profile(direct_frame, counts, direct, solve)
    receipt._profile(dense_frame, counts, direct, solve)
    assert counts == [1, 1]
    with pytest.raises(AssertionError, match="outside the sole direct call"):
        receipt._profile(dense_frame, counts, direct, solve)
    with pytest.raises(AssertionError, match="outside the sole direct call"):
        receipt._profile(frame(solve, "numpy.linalg"), [0, 0], direct, solve)
    for name in ("solve_banded", "scalar_rhs_arrays", "step", "install", "write_checkpoint_npz"):
        with pytest.raises(AssertionError, match=name):
            receipt._profile(frame(SimpleNamespace(co_name=name), "engine.test"), [1, 1], direct, solve)


def _legacy_bytes():
    with _archive("P4-native-wall-install-R3-first-receipt.zip",
                  "b0db64471294a8eec635b5c878868e73848d9d85467143878f78ad075ddd658e") as archive:
        return archive.read("legacy-before.npz")


def test_legacy_input_and_receipt_comparison():
    raw = _legacy_bytes()
    state = parity.prepare_input(raw)
    restore = parity.prepare_input(raw)
    assert parity._state_bytes(state) == parity._state_bytes(restore)
    assert np.all(state.matter.dark_matter.rest > 0)
    assert state.grid is not restore.grid and state.ln_proper_volume_initial is None
    assert state.grid.tensor_fields.Aa is state.geometry.Aa
    with pytest.raises(ValueError, match="wrong G4 legacy checkpoint bytes"):
        parity.prepare_input(raw[:-1])

    snapshot = parity._state_bytes(state)
    baseline = parity.ParityArm(parity.BASELINE, parity.VENDOR, "a" * 64, "b" * 64,
                                sha256(raw).hexdigest(), parity.DT.hex(), snapshot, snapshot,
                                snapshot, raw, ("step", "_solve_lapse_for_state", "_wall_rhs"))
    candidate = replace(baseline, head="c" * 40)
    assert parity.decode_receipt(parity.encode_receipt(candidate)) == candidate
    parity.require_parity(baseline, candidate, expected_candidate_head=candidate.head)
    for field in ("runtime_sha256", "harness_sha256", "input_state", "retained_input",
                  "accepted_state", "checkpoint", "trace"):
        with pytest.raises(ValueError, match=field):
            parity.require_parity(baseline, replace(candidate, **{field: None}),
                                  expected_candidate_head=candidate.head)
    with pytest.raises(ValueError, match="baseline trace"):
        parity.require_parity(replace(baseline, trace=()), replace(candidate, trace=()),
                              expected_candidate_head=candidate.head)


def test_legacy_arm_requires_opt_in_and_pinned_runtime(monkeypatch):
    attest = Mock(return_value="actual-runtime")
    input_loader = Mock(side_effect=AssertionError("legacy input was opened"))
    monkeypatch.setattr(parity, "_attest", attest)
    monkeypatch.setattr(parity, "prepare_input", input_loader)
    with pytest.raises(ValueError, match="explicit legacy stepping parity opt-in"):
        parity.record(None, expected_head=parity.BASELINE, expected_runtime_sha256="other")
    attest.assert_not_called()
    with pytest.raises(ValueError, match="runtime differs"):
        parity.record(None, expected_head=parity.BASELINE, expected_runtime_sha256="other", enabled=True)
    input_loader.assert_not_called()


def test_legacy_arm_records_both_checkpoints_with_one_step_seam(monkeypatch):
    raw = _legacy_bytes()
    runtime = "a" * 64
    monkeypatch.setattr(parity, "_attest", Mock(return_value=runtime))
    calls = []

    def step_stub(kernel, state):
        calls.append(("legacy seam", state.t.hex()))
        t = state.t + parity.DT
        handoff = HandoffPoint(t, state.tau, H_eff=0.0, phi=0.0, theta_D=0.0, theta_S=0.0,
                               radius=0.0, misner_sharp_mass=0.0, chi=0.0, flux_T=0.0, work_pR=0.0)
        return (replace(state, t=t, history=[{"t": t}], handoffs=[handoff]),
                ("step", "_solve_lapse_for_state", "_wall_rhs"))

    def checkpoint_stub(kernel, state, path):
        calls.append(("checkpoint", state.t.hex()))
        path.write_bytes(raw if not state.history else b"candidate checkpoint sentinel")

    monkeypatch.setattr(parity, "_step", step_stub)
    monkeypatch.setattr(parity.native.V55ProductionKernel, "checkpoint", checkpoint_stub)
    arm = parity.record(raw, expected_head=parity.BASELINE, expected_runtime_sha256=runtime,
                        enabled=True)
    assert calls == [("checkpoint", 0.0.hex()), ("legacy seam", 0.0.hex()),
                     ("checkpoint", parity.DT.hex())]
    assert arm.input_state == arm.retained_input and arm.accepted_state != arm.input_state
    assert arm.checkpoint == b"candidate checkpoint sentinel"
