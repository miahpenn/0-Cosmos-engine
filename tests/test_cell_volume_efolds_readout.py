"""GEAR G-1 readout: cell volume e-folds and H_cell beside the local H_eff.

On a CMC slice with zero shift the cell's proper volume grows at
(1/3) d ln V_p/dt = H_eff <alpha>_p. The ledger's e_folds integrates H_eff
alone, so where the lapse is not uniform it exceeds the volume e-folds by
int H_eff (1 - <alpha>_p) dt. These tests check the new, additive fields:
volume_efolds = (1/3) ln(V_p/V_p0) and H_cell = H_eff <alpha>_p.
"""
import numpy as np
import pytest

from engine.cosmology_observables import (
    cell_hubble,
    proper_volume_mean_lapse,
    volume_efolds,
)
from engine.production_kernel import ProductionState, V55ProductionKernel

R_MAX = 40.0
CFL = 0.06
T_END = 2.0


def _trapezoid_cumulative(t, rate):
    return float(np.sum(0.5 * np.diff(t) * (rate[1:] + rate[:-1])))


def _run(structure, resolution, **kwargs):
    kernel = V55ProductionKernel()
    state = kernel.initialize(
        resolution=resolution, r_max=R_MAX, initial_structure=structure, **kwargs
    )
    rows = [kernel.diagnostics(state)]
    dt = CFL * float(state.grid.dr)
    for _ in range(int(round(T_END / dt))):
        state = kernel.step(state, dt)
        rows.append(state.history[-1])
    t = np.asarray([0.0] + [row["t"] for row in rows[1:]])
    H_eff = np.asarray([row["H_eff"] for row in rows])
    H_cell = np.asarray([row["H_cell"] for row in rows])
    lapse = np.asarray([row["lapse_mean_proper"] for row in rows])
    return {
        "state": state,
        "rows": rows,
        "volume_efolds": rows[-1]["volume_efolds"],
        "code_efolds": rows[-1]["e_folds"],
        "int_H_cell": _trapezoid_cumulative(t, H_cell),
        "int_bias": _trapezoid_cumulative(t, H_eff * (1.0 - lapse)),
        "lapse": lapse,
    }


def test_helpers_follow_their_definitions():
    weights = np.array([1.0, 2.0, 3.0])
    alpha = np.array([0.5, 1.0, 1.0])
    mean = proper_volume_mean_lapse(weights, alpha)
    assert mean == pytest.approx((0.5 + 2.0 + 3.0) / 6.0, rel=1e-15)
    assert cell_hubble(0.02, mean) == pytest.approx(0.02 * mean, rel=1e-15)
    assert volume_efolds(np.log(8.0), 0.0) == pytest.approx(np.log(2.0), rel=1e-15)


def test_initial_row_carries_zero_volume_efolds_and_consistent_cell_rate():
    kernel = V55ProductionKernel()
    state = kernel.initialize(resolution=40, r_max=R_MAX)
    row = kernel.diagnostics(state)
    assert row["volume_efolds"] == 0.0
    assert row["H_cell"] == row["H_eff"] * row["lapse_mean_proper"]
    assert np.isfinite(row["ln_proper_volume"])


def test_state_built_outside_initialize_omits_volume_efolds():
    kernel = V55ProductionKernel()
    state = kernel.initialize(resolution=40, r_max=R_MAX)
    bare = ProductionState(
        grid=state.grid, geometry=state.geometry, scalars=state.scalars,
        matter=state.matter, electromagnetic=state.electromagnetic,
    )
    row = kernel.diagnostics(bare)
    assert "volume_efolds" not in row
    assert "H_cell" in row and "ln_proper_volume" in row


def test_background_control_volume_and_code_efolds_agree():
    """Background alone: the lapse is uniform, so both readouts agree to discretisation."""
    out = _run("none", 40)
    assert np.max(np.abs(out["lapse"] - 1.0)) < 1e-12
    assert out["volume_efolds"] > 0.01
    assert abs(out["code_efolds"] - out["volume_efolds"]) < 2e-9
    assert abs(out["int_bias"]) < 1e-14


@pytest.mark.parametrize("resolution", [40, 80])
def test_pocket_volume_efolds_match_integrated_cell_rate(resolution):
    """Rescaled pocket x = 2 (fixture) on the wall, clock "i"."""
    out = _run("rescaled_pocket", resolution, pocket_x=2.0)
    assert out["lapse"].min() < 1.0 - 1e-5
    residual = abs(out["volume_efolds"] - out["int_H_cell"])
    gap = out["code_efolds"] - out["volume_efolds"]
    assert residual < 2e-9
    # The ledger's e_folds exceed the volume e-folds by int H_eff (1 - <alpha>_p) dt.
    assert gap == pytest.approx(out["int_bias"], rel=0.05)
    assert gap > 30.0 * residual
    for row in out["rows"]:
        assert row["H_cell"] == row["H_eff"] * row["lapse_mean_proper"]


def test_campaign_ledger_records_volume_reference(tmp_path):
    """run_production keeps V_p0 in ledgers.json, not in the checkpoint npz."""
    import json

    from engine.campaign import CampaignConfig
    from engine.run_production import run_campaign

    config = CampaignConfig(
        resolutions=(40,), r_max=40.0, cfl=0.03, final_time=0.2,
        checkpoint_interval=0.05, output_dir=str(tmp_path),
    )
    run_campaign(kernel=V55ProductionKernel(), config=config)
    ledger = json.loads((tmp_path / "N40" / "ledgers.json").read_text())
    reference = ledger["volume_reference"]["ln_proper_volume_initial"]
    history = ledger["history"]
    assert reference == history[0]["ln_proper_volume"]
    assert history[0]["volume_efolds"] == 0.0
    last = history[-1]
    assert last["volume_efolds"] == volume_efolds(last["ln_proper_volume"], reference)
    checkpoints = sorted(tmp_path.glob("N40/*.npz"))
    assert checkpoints
    for checkpoint in checkpoints:
        with np.load(checkpoint) as data:
            assert "ln_proper_volume_initial" not in data.files
