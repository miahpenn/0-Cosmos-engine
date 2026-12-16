"""Passive P4 wall-stage draft, restricted to the #671 fixture.

No midpoint, transport, production entry point, or executable CLI.
"""
from copy import deepcopy
from dataclasses import dataclass, replace
from math import isfinite, ulp

import check_wall_bounded as bounded
import check_wall_direct_comparison as reference
import check_wall_gate0 as gate
from engine import lattice_wall as wall


@dataclass(frozen=True)
class ConditionedStage:
    state: object
    packets: tuple
    binding: tuple
    kdot: float
    raw: tuple
    diagnostics: dict
    alpha_face: float


def raw_projection(state, binding, coefficients, total):
    """Lapse-independent observables only; exclude signed exchange rates."""
    src = binding[0]
    src._check(state.grid, state.geometry, state.scalars, state.matter)
    return (coefficients[1].tobytes(), src.projection, src.charge,
            *(getattr(total, name).tobytes() for name in ("rho", "j", "pr", "pt")))


def condition(state, packets, *, enabled=False):
    if enabled is not True:
        raise ValueError("explicit reviewed P4 wall-stage opt-in required")
    if (not wall.is_lattice_wall(state.grid) or state.electromagnetic is not None
            or state.grid.n != 24 or state.grid.dr != .5 or state.grid.clock != "i"):
        raise ValueError("unsupported P4 wall-stage fixture")
    if state.matter.charged_dust is not None:
        raise ValueError("charged dust is unsupported for the P4 wall-stage fixture")
    if type(packets) is not tuple or len(packets) != 2:
        raise ValueError("expected the exact two-packet wall fixture")
    for packet, (ident, species, w, r, p) in zip(packets, gate.PACKETS, strict=True):
        if (packet.ident, packet.species, packet.w, packet.r, packet.p) != (ident, species, w, r, p):
            raise ValueError("unexpected packet in wall-stage fixture")
    bounded.require_zero_shift(state)
    bounded._check_stencils(state, packets)
    stage = deepcopy(state)
    stage = replace(stage, grid=wall.bind(stage.grid, stage.geometry))
    before = bounded._binding(stage, packets)
    coef, total = bounded._coefficients(stage, packets, before)
    raw = raw_projection(stage, before, coef, total)

    alpha, kdot = reference.direct(coef)
    # read_rows guards against _kind's value-based scalar/tensor alias.
    diag = reference.read_rows(stage.grid, stage.geometry, alpha, kdot, coef)
    cap = min(reference.PRIOR_CAP, gate.ROW_REL * abs(kdot))
    if (not all(isfinite(value) for name, value in diag.items() if name != "native_rows")
            or not all(map(isfinite, diag["native_rows"]))
            or diag["max_native"] > cap or diag["max_assembled"] > cap
            or diag["alpha_min"] <= 0 or abs(diag["alpha_wall"] - 1) > 2 * ulp(1.)):
        raise ValueError("direct wall-stage row, positivity or clock-i failure")

    stage.geometry.alpha[:] = alpha
    after = bounded._binding(stage, packets)
    installed_coef, installed_total = bounded._coefficients(stage, packets, after)
    if raw_projection(stage, after, installed_coef, installed_total) != raw:
        raise ValueError("raw source projection changed with the lapse")
    return ConditionedStage(stage, packets, after, kdot, raw, {**diag, "cap": cap},
                            bounded.face_alpha(stage))
