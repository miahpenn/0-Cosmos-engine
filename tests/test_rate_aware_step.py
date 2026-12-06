"""Rate-aware step (GEAR G-8): dt also obeys omega_max * dt <= omega_courant."""
from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
import pytest

import engine.run_production as runner
from engine import scalar_system as ss
from engine.adaptive_step import rate_limited_dt, sd_potential_omega_max
from engine.campaign import CampaignConfig
from engine.production_kernel import V55ProductionKernel


def _state(S, D, phi, alpha):
    arr = lambda v: np.asarray(v, dtype=float)  # noqa: E731
    return SimpleNamespace(
        scalars=SimpleNamespace(S=arr(S), D=arr(D), phi=arr(phi)),
        geometry=SimpleNamespace(alpha=arr(alpha)),
    )


def _expected(S, D, phi, alpha):
    lam = ss.SD_QUARTIC_LAMBDA
    eS, eD = math.exp(-2 * ss.BETA_S * phi), math.exp(-2 * ss.BETA_D * phi)
    vss = eS + 1.5 * lam * (S * S + D * D)
    vdd = -eD + 1.5 * lam * (S * S + D * D)
    vsd = 3 * lam * S * D
    return alpha * math.sqrt(max(abs(vss), abs(vdd)) + abs(vsd))


def test_omega_max_matches_gershgorin_bound_cell_by_cell():
    cells = [(0.0, 0.0, 0.0, 1.0), (1e-2, 0.0, 0.1, 0.6), (3e-3, 2e-3, -0.2, 1.4), (-5e-3, 1e-4, 0.0, 0.9)]
    state = _state(*zip(*cells))
    assert sd_potential_omega_max(state) == pytest.approx(max(_expected(*c) for c in cells), rel=1e-14)


def test_empty_sea_rate_is_the_bare_mass_times_lapse():
    state = _state([0.0, 0.0], [0.0, 0.0], [0.0, 0.0], [0.7, 1.3])
    assert sd_potential_omega_max(state) == pytest.approx(1.3, rel=1e-15)


def test_rate_limited_dt_takes_the_smaller_step_and_none_disables():
    state = _state([1e-2], [0.0], [0.0], [1.0])
    omega = _expected(1e-2, 0.0, 0.0, 1.0)
    assert rate_limited_dt(state, 1.0, None) == (1.0, None)
    dt, w = rate_limited_dt(state, 1.0, 0.05)
    assert w == pytest.approx(omega) and dt == pytest.approx(0.05 / omega)
    assert rate_limited_dt(state, 1e-9, 0.05)[0] == 1e-9


def test_non_finite_rate_fails_closed():
    with pytest.raises(FloatingPointError):
        sd_potential_omega_max(_state([np.nan], [0.0], [0.0], [1.0]))


@pytest.mark.parametrize("value", [0.0, -0.01, float("nan"), float("inf"), 1.5])
def test_config_rejects_bad_omega_courant(value, tmp_path):
    with pytest.raises(ValueError, match="omega_courant"):
        CampaignConfig(resolutions=(40,), r_max=40.0, final_time=0.06, checkpoint_interval=0.1,
                       output_dir=str(tmp_path), omega_courant=value)


def test_config_default_is_on_and_none_is_allowed(tmp_path):
    assert CampaignConfig(output_dir=str(tmp_path)).omega_courant == 0.05
    assert CampaignConfig(output_dir=str(tmp_path), omega_courant=None).omega_courant is None


def test_campaign_steps_obey_the_rate_bound_and_record_it(tmp_path):
    kernel = V55ProductionKernel()
    real_step = kernel.step
    seen = []

    def record(state, dt):
        seen.append((sd_potential_omega_max(state), float(dt)))
        return real_step(state, dt)

    kernel.step = record
    config = CampaignConfig(resolutions=(40,), r_max=40.0, cfl=0.03, final_time=0.06, checkpoint_interval=0.1,
                            output_dir=str(tmp_path), omega_courant=1e-3)
    result = runner.run_campaign(kernel=kernel, config=config)[0]
    assert result.status == "completed"
    assert all(w * dt <= 1e-3 * (1 + 1e-12) for w, dt in seen)
    assert result.rate_limited_steps == len(seen) - 1 or result.rate_limited_steps == len(seen)
    assert result.sd_omega_max == pytest.approx(max(w for w, _ in seen))
    assert len(seen) > 0.06 / (0.03 * 1.0)


def test_rate_bound_scales_with_h_across_the_campaign_grids(tmp_path):
    kernel = V55ProductionKernel()
    real_step = kernel.step
    seen = {}

    def record(state, dt):
        seen.setdefault(state.grid.n, []).append(sd_potential_omega_max(state) * float(dt))
        return real_step(state, dt)

    kernel.step = record
    config = CampaignConfig(resolutions=(40, 80), r_max=40.0, cfl=0.03, final_time=0.03, checkpoint_interval=0.1,
                            output_dir=str(tmp_path), omega_courant=1e-3)
    runner.run_campaign(kernel=kernel, config=config)
    assert max(seen[40]) <= 1e-3 * (1 + 1e-12)
    assert max(seen[80]) <= 0.5e-3 * (1 + 1e-12)
    assert max(seen[80]) == pytest.approx(0.5e-3, rel=1e-9)
