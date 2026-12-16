"""One direct wall-lapse trial on a detached, authenticated tick-1 slice."""
from dataclasses import dataclass
from math import isfinite, ulp
from pathlib import Path

import numpy as np

import check_wall_bounded as bounded
import check_wall_direct_comparison as reference
import check_wall_gate0 as gate
import wall_midpoint

from engine.sd_p4_wall_install import PAIR, WallCheckpoint, reload
from engine.sd_p4_zero_step import ExchangeLeg

from .saved_wall_source import _bound_projection, _packets


@dataclass(frozen=True)
class WallLapseTrial:
    checkpoint_sha256: str
    wall_tick: int
    tau_wall: float
    coordinate_time: float
    alpha: np.ndarray
    alpha_last_centre: float
    alpha_face: float
    kdot: float
    exchange: tuple[ExchangeLeg, ...]
    native_row_max: float
    assembled_row_max: float
    row_cap: float
    native_volume_defect: float
    carried_alpha: np.ndarray
    carried_kdot: float
    carried_alpha_face: float
    alpha_delta: np.ndarray
    kdot_delta: float
    alpha_face_delta: float
    alpha_bytes_match: bool
    kdot_bytes_match: bool
    alpha_face_bytes_match: bool


def _coefficients_and_raw(state, packets, binding):
    coefficients, total = bounded._coefficients(state, packets, binding)
    grid, geometry = state.grid, state.geometry
    token = binding[0]
    charge = token.scalar_charge(grid, geometry, state.scalars, None)
    stress = token.stress(grid, geometry, state.scalars, state.matter)
    raw = (coefficients[1].tobytes(), charge.tobytes(),
           *(stress[k].tobytes() for k in ("rho", "j", "pr", "pt")),
           *(getattr(total, k).tobytes() for k in ("rho", "j", "pr", "pt")))
    return coefficients, raw


def condition_tick_one(bundle: WallCheckpoint, saved: bytes, *,
                       enabled: bool = False) -> WallLapseTrial:
    """Condition a disposable copy and return the direct-solve witness.

    The accepted checkpoint retains its original lapse, clock and ledger.
    The last-centre normalization and physical-face lapse are reported separately.
    """
    if enabled is not True:
        raise ValueError("explicit P4 live wall conditioning opt-in required")
    here = Path(__file__).resolve().parent
    if any(Path(module.__file__).resolve().parent != here
           for module in (bounded, reference, gate, wall_midpoint)):
        raise ValueError("P4 wall operator imports differ from the selected checkout")
    view = reload(bundle, saved, tick=1, enabled=True)
    state = view.state
    packets = _packets(view.roster)
    wall_midpoint._guard(state, packets, "saved tick 1", installed=True)
    carried_alpha = state.geometry.alpha.copy()
    carried_face = bounded.face_alpha(state)
    before = _bound_projection(state, packets)
    coefficients, raw = _coefficients_and_raw(state, packets, before)
    alpha, kdot = reference.direct(coefficients)
    if (alpha.shape != state.geometry.alpha.shape or not np.all(np.isfinite(alpha))
            or np.min(alpha) <= 0 or not isfinite(kdot) or kdot <= 0):
        raise ValueError("invalid P4 direct wall lapse or Kdot")

    state.geometry.alpha[:] = alpha
    after = _bound_projection(state, packets)
    post_coefficients, post_raw = _coefficients_and_raw(state, packets, after)
    if raw != post_raw:
        raise ValueError("P4 raw source changed after lapse installation")
    wall_midpoint._guard(state, packets, "conditioned tick 1", installed=True)
    installed_alpha = state.geometry.alpha
    rows = reference.read_rows(state.grid, state.geometry, installed_alpha, kdot, post_coefficients)
    cap = min(reference.PRIOR_CAP, gate.ROW_REL * abs(kdot))
    native, assembled = rows["max_native"], rows["max_assembled"]
    if (not all(isfinite(x) for x in (native, assembled)) or max(native, assembled) > cap
            or abs(float(installed_alpha[-1]) - 1.0) > 2 * ulp(1.0)):
        raise ValueError("P4 direct wall row or clock-i normalization failed")
    wall_midpoint._signed_node_rates(state, packets, after)
    alpha_face = bounded.face_alpha(state)

    return WallLapseTrial(
        checkpoint_sha256=PAIR[0], wall_tick=view.wall_tick, tau_wall=view.tau_wall,
        coordinate_time=state.t, alpha=installed_alpha.copy(),
        alpha_last_centre=float(installed_alpha[-1]), alpha_face=alpha_face,
        kdot=kdot, exchange=after[3], native_row_max=native, assembled_row_max=assembled,
        row_cap=cap, native_volume_defect=rows["volume_defect"], carried_alpha=carried_alpha,
        carried_kdot=view.kdot, carried_alpha_face=carried_face,
        alpha_delta=installed_alpha - carried_alpha, kdot_delta=kdot - view.kdot,
        alpha_face_delta=alpha_face - carried_face,
        alpha_bytes_match=installed_alpha.tobytes() == carried_alpha.tobytes(),
        kdot_bytes_match=kdot.hex() == view.kdot.hex(),
        alpha_face_bytes_match=alpha_face.hex() == carried_face.hex(),
    )
