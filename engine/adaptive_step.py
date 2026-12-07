"""Fail-closed timestep reduction for radiation-admissibility rejections.

This module changes only the numerical step size. It does not modify a
candidate state, and it never retries unrelated geometry, CMC, or physics
errors.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np

from .matter_system import RadiationAdmissibilityError


class RadiationStepSizeUnderflow(ValueError):
    """The invariant still rejects the step when dt cannot advance coordinate t."""

    def __init__(
        self,
        *,
        coordinate_time: float,
        requested_dt: float,
        smallest_attempted_dt: float | None,
        attempts: tuple[dict[str, Any], ...],
        last_error: str,
    ) -> None:
        self.coordinate_time = float(coordinate_time)
        self.requested_dt = float(requested_dt)
        self.smallest_attempted_dt = (
            None if smallest_attempted_dt is None
            else float(smallest_attempted_dt)
        )
        self.attempts = attempts
        self.last_error = last_error
        super().__init__(
            "radiation admissibility remained unsatisfied before coordinate-time "
            "advance reached floating-point resolution: "
            f"t={self.coordinate_time:.17e}, "
            f"requested_dt={self.requested_dt:.17e}, "
            f"smallest_attempted_dt={self.smallest_attempted_dt}, "
            f"attempts={len(self.attempts)}, last_error={last_error}"
        )


@dataclass(frozen=True)
class AdaptiveStepOutcome:
    """Accepted state plus an auditable log of numerical step attempts."""

    state: Any
    requested_dt: float
    accepted_dt: float
    attempts: tuple[dict[str, Any], ...]

    @property
    def retry_count(self) -> int:
        return sum(
            item["status"] == "rejected_radiation_admissibility"
            for item in self.attempts
        )


def advance_with_radiation_admissibility_retries(
    kernel,
    state,
    dt: float,
) -> AdaptiveStepOutcome:
    """Advance once, halving dt only after radiation-cone rejection.

    The kernel is always called with the same accepted input state. Only a
    RadiationAdmissibilityError permits retry. Other exceptions propagate
    immediately. No conserved variables are clipped or projected; the cone
    criterion, sources, and geometry equations remain unchanged.

    Retry stops only when a step succeeds or halving dt no longer advances the
    stored coordinate time in the active floating-point representation; no
    fixed multiple of ULP is imposed as an independent minimum timestep.
    """
    requested_dt = float(dt)
    if not math.isfinite(requested_dt) or requested_dt <= 0.0:
        raise ValueError("dt must be finite and positive")

    coordinate_time = float(state.t)
    if not math.isfinite(coordinate_time):
        raise ValueError("coordinate time must be finite")
    trial_dt = requested_dt
    retryable_stages = {"explicit-predictor", "primary-predictor", "final"}
    attempts: list[dict[str, Any]] = []
    last_error = "no radiation admissibility failure was attempted"
    smallest_attempted_dt: float | None = None

    while True:
        if (
            trial_dt <= 0.0
            or not math.isfinite(trial_dt)
            or coordinate_time + trial_dt <= coordinate_time
        ):
            raise RadiationStepSizeUnderflow(
                coordinate_time=coordinate_time,
                requested_dt=requested_dt,
                smallest_attempted_dt=smallest_attempted_dt,
                attempts=tuple(attempts),
                last_error=last_error,
            )

        smallest_attempted_dt = trial_dt
        try:
            advanced = kernel.step(state, trial_dt)
        except RadiationAdmissibilityError as exc:
            # The accepted input state is identical on each attempt. If it is
            # itself inadmissible (or recovery raised an unscoped error), dt
            # cannot repair it. Retry only candidate stages built using trial_dt.
            if exc.stage not in retryable_stages:
                raise
            last_error = f"{type(exc).__name__}: {exc}"
            attempts.append({
                "dt": float(trial_dt),
                "status": "rejected_radiation_admissibility",
                "exception_class": type(exc).__name__,
                "exception_message": str(exc),
            })
            next_dt = 0.5 * trial_dt
            if (
                next_dt <= 0.0
                or not math.isfinite(next_dt)
                or coordinate_time + next_dt <= coordinate_time
            ):
                raise RadiationStepSizeUnderflow(
                    coordinate_time=coordinate_time,
                    requested_dt=requested_dt,
                    smallest_attempted_dt=smallest_attempted_dt,
                    attempts=tuple(attempts),
                    last_error=last_error,
                ) from exc
            trial_dt = next_dt
            continue

        accepted_time = float(advanced.t)
        expected_time = coordinate_time + trial_dt
        if accepted_time != expected_time:
            raise RuntimeError(
                "kernel returned a state at an unexpected coordinate time: "
                f"expected {expected_time:.17e}, got {accepted_time:.17e}"
            )
        attempts.append({
            "dt": float(trial_dt),
            "status": "accepted",
            "coordinate_time_before": coordinate_time,
            "coordinate_time_after": accepted_time,
        })
        return AdaptiveStepOutcome(
            state=advanced,
            requested_dt=requested_dt,
            accepted_dt=float(trial_dt),
            attempts=tuple(attempts),
        )


# ------------------------------------------------------------------------------------------------ rate-aware step
# GEAR G-7/G-8 (G lane): at the production quartic (SD_QUARTIC_LAMBDA ~ 1.57e6) the S-D sea oscillates in place at
# omega ~ alpha * sqrt(V''), far above anything the light-crossing (CFL) step sees: omega_max * dt reached ~0.43 at
# N=160, CFL 0.06, and about 82% of the centre constraint residual was time-stepping error. The CFL step is tied to h,
# so that error masqueraded as resolution error. This bound ties the step to the fastest local oscillation instead.
# It changes only the step size; no field, source or equation is touched.

def sd_potential_omega_max(state) -> float:
    """Largest local oscillation rate of the scalar sector in coordinate time: max over cells of
    alpha * sqrt(lambda_max), with lambda_max a Gershgorin bound on |eigenvalues| of the (S, D, phi) frequency
    matrix: the S-D rows from the Hessian of V_SD (coupled GEAR-91 form); phi's row from its own equation,
    phi_tt = -(V_cos' + KAPPA dV_SD/dphi), so its diagonal is V_cos'' + KAPPA V_SD,phiphi and the S-phi, D-phi couplings
    enter scaled by sqrt(KAPPA) in the symmetrised form (Duet's review item 4: bounded, not dropped). Uses the scalar module's live
    constants, so research overrides apply."""
    from . import scalar_system as ss

    S = np.asarray(state.scalars.S, dtype=float)
    D = np.asarray(state.scalars.D, dtype=float)
    phi = np.asarray(state.scalars.phi, dtype=float)
    lam = float(ss.SD_QUARTIC_LAMBDA)
    eS = np.exp(-2.0 * float(ss.BETA_S) * phi)
    eD = np.exp(-2.0 * float(ss.BETA_D) * phi)
    v_ss = eS + 1.5 * lam * S**2 + 1.5 * lam * D**2
    v_dd = -eD + 1.5 * lam * D**2 + 1.5 * lam * S**2
    v_sd = 3.0 * lam * S * D
    bS, bD = float(ss.BETA_S), float(ss.BETA_D)
    v_sphi = -2.0 * bS * eS * S
    v_dphi = 2.0 * bD * eD * D
    kap = float(ss.KAPPA); rk = math.sqrt(kap)
    # phi's equation is phi_tt = -(V_cos' + KAPPA dV_SD/dphi) (scalar_system.scalar_rhs_arrays), so its frequency entry
    # is V_cos'' + KAPPA * V_SD,phiphi: KAPPA multiplies only the S-D part (Duet's second read).
    v_cos_pp = float(ss.V0) * float(ss.LAMBDA) ** 2 * np.exp(-float(ss.LAMBDA) * phi)
    v_sd_phiphi = 2.0 * bS * bS * eS * S**2 - 2.0 * bD * bD * eD * D**2
    w_phiphi = v_cos_pp + kap * v_sd_phiphi
    bound = np.maximum.reduce([
        np.abs(v_ss) + np.abs(v_sd) + rk * np.abs(v_sphi),
        np.abs(v_dd) + np.abs(v_sd) + rk * np.abs(v_dphi),
        np.abs(w_phiphi) + rk * (np.abs(v_sphi) + np.abs(v_dphi)),
    ])
    omega = np.asarray(state.geometry.alpha, dtype=float) * np.sqrt(bound)
    value = float(np.max(omega))
    if not math.isfinite(value) or value <= 0.0:
        raise FloatingPointError(f"non-finite or non-positive S-D oscillation rate: {value!r}")
    return value


def rate_limited_dt(state, nominal_dt: float, omega_courant: float | None) -> tuple[float, float | None]:
    """Return (dt, omega_max): dt = min(nominal_dt, omega_courant / omega_max). omega_courant None disables the bound
    and returns (nominal_dt, None)."""
    nominal_dt = float(nominal_dt)
    if omega_courant is None:
        return nominal_dt, None
    omega = sd_potential_omega_max(state)
    return min(nominal_dt, float(omega_courant) / omega), omega
