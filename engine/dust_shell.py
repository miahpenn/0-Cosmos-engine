"""Dust at the regular centre on the true shell measure (F32; found by Aster, Dec 8 2026). A bridge until Native V1.

The stored fluid variables are densitized values at the cell midpoint r_i. Near the centre a dust rest or energy flux
grows as r^3 and a dust momentum flux as r^4, so ``matter_rhs.species_rhs``'s face-flux difference over dr equals their
derivative at r_i times the cell average of r^2 (or r^3) over its midpoint value: 1 + dr^2/(12 r_i^2), or
1 + dr^2/(4 r_i^2). Those factors are 4/3 and 2 in the first cell at every resolution. Its first interior face also
takes the first cell's centre velocity, half the true face velocity of a regular flow. ``dust_rhs`` removes both.

Sources and exchange terms are midpoint values already and are not rescaled, so a pointwise partner (the scalar's
exchange term) still cancels in every cell. Exchange is booked on this shell measure for both partners at the same
stage: averages of r^2 for energy and of r^3 for momentum. ``book_exchange`` does so at every stage of a shell run, from
the dust sources and the scalar rate that the step consumes, refuses a stage whose two sides do not cancel at every cut,
and gives the ledger row. The row also bounds what weighing the scalar's side by dr instead would leave.

Rest mass is conserved on the exact shells: sum(rest_i dr (1 + dr^2/(12 r_i^2))) changes only by the outer flux and the
exchange. A pressure flux grows as r^2 and must not be rescaled, so a fluid with pressure is refused. Nothing in
matter_system, matter_rhs or lattice_wall changes.

Opt-in per run: ``kernel.dust_measure = "shell"`` before ``initialize()``. A checkpoint of such a run says so and stores
its dust under other names, because sum(rest * dr) is not its rest mass: a reader that does not know the measure fails
on the missing name instead of continuing the run on the other one.
"""
import math

import numpy as np

from . import matter_rhs, matter_system
from .matter_system import ConservedSpecies, FluidPrimitive, Species


MIDPOINT, SHELL = "midpoint", "shell"
_DUST_KEYS = tuple(f"{lane}_{part}" for lane in ("dm", "baryon") for part in ("rest", "energy_t", "momentum_r"))


def require_dust_measure(found, wanted):
    """Return the common measure; refuse an unknown one or a mismatch between a state or checkpoint and its kernel."""
    for name in (found, wanted):
        if type(name) is not str or name not in (MIDPOINT, SHELL):
            raise ValueError(f"unknown dust measure {name!r}")
    if found != wanted:
        raise ValueError(f"dust measure mismatch: the state is {found!r}, the run asks for {wanted!r}")
    return found


def shell_checkpoint_arrays(arrays, measure):
    """The checkpoint arrays for a measure; for the earlier one, the same mapping, unchanged."""
    if require_dust_measure(measure, measure) == MIDPOINT:
        return arrays
    out = {(f"{k}_{SHELL}" if k in _DUST_KEYS else k): v for k, v in arrays.items()}
    return {**out, "dust_measure": np.asarray(SHELL)}


def restart_dust_arrays(checkpoint, wanted):
    """The six dust arrays of a checkpoint under their ordinary names, for a restart on ``wanted``.

    A checkpoint without the marker is on the earlier measure. Anything mixed, unknown or mismatched refuses."""
    keys = set(checkpoint.keys())
    found = str(np.asarray(checkpoint["dust_measure"])[()]) if "dust_measure" in keys else MIDPOINT
    require_dust_measure(found, wanted)
    suffix = "" if found == MIDPOINT else f"_{SHELL}"
    other = f"_{SHELL}" if found == MIDPOINT else ""
    if any(k + suffix not in keys or k + other in keys for k in _DUST_KEYS):
        raise ValueError("checkpoint dust arrays do not match its dust measure")
    return {k: np.asarray(checkpoint[k + suffix]) for k in _DUST_KEYS}


def shell_factors(r):
    """(rest and energy, momentum): cell averages of r^2 and of r^3 over their midpoint values."""
    r = np.asarray(r, dtype=float)
    q = ((r[1] - r[0]) / r) ** 2
    return 1.0 + q / 12.0, 1.0 + q / 4.0


def book_exchange(r, dust, scalar, scalar_scale):
    """One stage's dark-matter/scalar exchange on the shell measure; the row for the run ledger.

    ``dust``: the densitized (q_E, q_S) the dust consumed. ``scalar``: the scalar's side of the same exchange, from the
    rate it consumed. ``scalar_scale``: the size of the terms that rate was subtracted from, which sets its rounding."""
    dr = float(r[1] - r[0])
    row = {}
    for name, q, partner, scale, factor in zip(("energy", "momentum"), dust, scalar, scalar_scale, shell_factors(r)):
        if not all(np.isfinite(x).all() for x in (q, partner, scale)):
            raise FloatingPointError("nonfinite shell exchange input")
        weight = dr * factor
        size = float(np.sum(weight * np.abs(q)))
        net = np.cumsum(weight * (q + partner))
        cut = int(np.argmax(np.abs(net)))
        residual = float(np.max(np.abs(net)))
        with np.errstate(over="raise", invalid="raise"):
            scale_sum = float(np.sum(weight * np.abs(scale)))
        if not math.isfinite(scale_sum):
            raise FloatingPointError("nonfinite shell scale sum")
        allowed = 1e-12 * size + 16.0 * np.finfo(float).eps * scale_sum
        if not (all(map(math.isfinite, (size, residual, allowed))) and residual <= allowed):
            raise FloatingPointError(
                f"dust-scalar {name} exchange does not cancel on the shell measure: {residual:.3e} > {allowed:.3e}")
        row[name] = {
            "dust": float(np.sum(weight * q)), "scalar": float(np.sum(weight * partner)), "size": size,
            "residual": residual, "worst_cut_signed": float(net[cut]), "worst_cut": cut + 1, "allowed": allowed,
            "dr_weight_bound": float(np.sum((weight - dr) * np.abs(q))),
        }
        if not all(math.isfinite(v) for v in row[name].values()):
            raise FloatingPointError("nonfinite shell booking")
    return row


def step_exchange(dt, start, predictor):
    """The ledger entry of one accepted step: both stages, and what the step's trapezoid moved (Aster)."""
    for stage in (start, predictor):
        for channel in ("energy", "momentum"):
            if not all(math.isfinite(v) for v in stage[channel].values()):
                raise FloatingPointError("nonfinite shell stage posting")
    moved = {name: {key: 0.5 * dt * (start[name][key] + predictor[name][key])
                    for key in ("dust", "scalar", "size", "dr_weight_bound")} for name in ("energy", "momentum")}
    if not all(math.isfinite(value) for entry in moved.values() for value in entry.values()):
        raise FloatingPointError("the step's dust-scalar exchange is not finite")
    return {"dt": float(dt), "start": start, "predictor": predictor, "step": moved}


def _first_face_flux(metric, state, species):
    """The first interior face's flux with the first cell's v_r slope taken against its odd mirror at the centre."""
    head = matter_system.BSSNMetricSlice(*(np.asarray(getattr(metric, name))[:3]
                                           for name in matter_system.BSSNMetricSlice.__dataclass_fields__))
    cells = ConservedSpecies(*(np.asarray(getattr(state, k))[:3] for k in ("rest", "energy_t", "momentum_r")))
    prim = matter_system.primitives(matter_system._metric_arrays(head), cells, species)
    mid = lambda name: 0.5 * (float(getattr(head, name)[0]) + float(getattr(head, name)[1]))  # noqa: E731
    face = matter_system.spherical_metric_from_bssn(*(mid(k) for k in ("r", "a", "b", "X", "alpha", "beta")))
    left = matter_system._reconstructed_primitive(prim, 0, "right", face.gamma_rr)
    right = matter_system._reconstructed_primitive(prim, 1, "left", face.gamma_rr)
    v = float(prim[0].v_r)
    slope = matter_system._minmod(2.0 * v, float(prim[1].v_r) - v)
    vmax = (1.0 - 1.0e-12) / math.sqrt(face.gamma_rr)
    left = FluidPrimitive(rho=left.rho, pressure=left.pressure, v_r=max(-vmax, min(vmax, v + 0.5 * slope)),
                          gamma_rr=left.gamma_rr)
    return matter_system._hll_flux(face, left, right, species)


def dust_rhs(metric, metric_derivatives, state, species, dphi_t=None, dphi_r=None, beta_dm=-0.04, wall_faces=None,
             exchange=None):
    """``matter_rhs.species_rhs`` for pressureless matter on the true shell measure.

    ``wall_faces``: ``lattice_wall.wall_face_fluxes`` on a wall grid (it overwrites the last two faces, W2).
    ``exchange``: a dict that receives the exchange sources (q_E, q_S) used here, under "dust"."""
    if species is Species.RADIATION:
        raise ValueError("the dust shell measure does not apply to a fluid with pressure")
    if len(metric.r) < 4:
        raise ValueError("the dust shell measure needs at least four cells")
    face_flux, source_e, source_s, q_e, q_s, q_rest = matter_rhs._species_rhs_components(
        metric, metric_derivatives, state, species, dphi_t=dphi_t, dphi_r=dphi_r, beta_dm=beta_dm,
    )
    if exchange is not None:
        exchange["dust"] = (q_e, q_s)
    if wall_faces is not None:
        wall_faces(metric, state, species, face_flux)
    face_flux[1] = _first_face_flux(metric, state, species)
    mass, momentum = shell_factors(metric.r)
    divergence = (face_flux[1:] - face_flux[:-1]) / (metric.r[1] - metric.r[0])
    return ConservedSpecies(
        rest=-divergence[:, 0] / mass + q_rest,
        energy_t=-divergence[:, 1] / mass + (source_e + q_e),
        momentum_r=-divergence[:, 2] / momentum + (source_s + q_s),
    )
