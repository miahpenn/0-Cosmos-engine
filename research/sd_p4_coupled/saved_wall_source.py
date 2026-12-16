"""Observe instantaneous P4 sources on one authenticated saved wall endpoint."""
from dataclasses import dataclass

import numpy as np

from engine.model_constants import BETA_DM
from engine.sd_p4_wall_install import PAIR, WallCheckpoint, reload
from engine.sd_p4_zero_step import ExchangeLeg, Stream, prepare_bound_wall_source
from engine.stress_energy import TotalStressEnergy, assemble_total_stress_energy

from .one_step import Packet, _support, _volume


@dataclass(frozen=True)
class SavedWallSource:
    wall_tick: int
    tau_wall: float
    checkpoint_sha256: str
    stress: dict[str, np.ndarray]
    scalar_charge: np.ndarray
    exchange: tuple[ExchangeLeg, ...]
    total_stress: TotalStressEnergy
    scalar_pi_source: np.ndarray


def _packets(roster):
    return tuple(
        Packet(row["ident"], row["species"], float.fromhex(row["w"]),
               float.fromhex(row["r"]), float.fromhex(row["p"]), row["cell"])
        for row in roster
    )


def _bound_projection(state, packets):
    grid, geometry = state.grid, state.geometry
    volume = _volume(grid, geometry)
    streams = tuple(
        Stream(cell, packet.ident, packet.species,
               packet.w * weight / volume[cell], packet.p, 0.0)
        for packet in packets
        for cell, weight, _ in _support(grid, packet)
        if weight > 0.0
    )
    source, exchange = prepare_bound_wall_source(
        grid, geometry, state.scalars, state.matter, streams, beta=BETA_DM, enabled=True
    )
    return source, volume, streams, exchange


def observe(bundle: WallCheckpoint, saved: bytes, *, tick: int,
            enabled: bool = False) -> SavedWallSource:
    """Read the resolved sources and their canonical stress and Pi contributions.

    Reload authenticates the tick, roster and native fields together and binds
    its newly constructed wall grid to the detached geometry. The returned
    arrays are copies. Exchange entries are instantaneous nodal rates.
    The scalar Pi contribution is the saved lapse times the raw charge.
    """
    if enabled is not True:
        raise ValueError("explicit P4 saved wall source opt-in required")

    view = reload(bundle, saved, tick=tick, enabled=True)
    state = view.state
    grid, geometry = state.grid, state.geometry
    source, _, _, exchange = _bound_projection(state, _packets(view.roster))
    stress = source.stress(grid, geometry, state.scalars, state.matter)
    charge = source.scalar_charge(grid, geometry, state.scalars, None)
    total_stress = assemble_total_stress_energy(
        grid, geometry, state.scalars, state.matter, p4_zero_step=source
    )
    return SavedWallSource(
        wall_tick=view.wall_tick,
        tau_wall=view.tau_wall,
        checkpoint_sha256=PAIR[tick - 1],
        stress={name: values.copy() for name, values in stress.items()},
        scalar_charge=charge.copy(),
        exchange=exchange,
        total_stress=total_stress,
        scalar_pi_source=geometry.alpha * charge,
    )
