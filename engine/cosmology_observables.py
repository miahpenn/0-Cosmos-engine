"""Derived COSMOS/cycle observables from the unified spacetime."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class UnifiedCosmosObservables:
    H_eff: float
    e_folds: float
    phi_outer: float
    Pi_outer: float
    rho_outer: float
    rho_dm_outer: float
    rho_b_outer: float
    rho_r_outer: float


def effective_hubble(geometry, volumes) -> float:
    """Local expansion rate H_eff = -<K>/3 per unit coordinate time.

    This is the LOCAL rate: on a CMC slice it is the expansion seen by a normal
    observer whose lapse is one. The lapse does not enter it. The cell's volume
    expansion per unit coordinate time is cell_hubble(H_eff, <alpha>_p), not
    H_eff (GEAR G-1). Turnaround detection uses only the sign of H_eff, which
    the mean lapse cannot change because <alpha>_p > 0.
    """
    return -float(
        np.sum(volumes * geometry.K) / np.sum(volumes)
    ) / 3.0


def integrate_rate_trapezoid(
    old_value: float,
    rate_start: float,
    rate_end: float,
    dt: float,
) -> float:
    """Advance an accumulated observable using endpoint rates over one step."""
    return old_value + 0.5 * dt * (rate_start + rate_end)


def append_efolds(
    old_efolds: float,
    H_eff: float,
    dt: float,
    *,
    H_eff_start: float | None = None,
) -> float:
    """Integrate d ln a_eff / dt = H_eff without prescribing a scale factor.

    This integrates the LOCAL rate H_eff over coordinate time. Where the
    lapse is not uniform it differs from the cell's volume e-folds by
    int H_eff (1 - <alpha>_p) dt (GEAR G-1); see volume_efolds().

    Supplying H_eff_start uses a trapezoidal update. Omitting it preserves the
    historical one-endpoint update for callers that do not have a start rate.
    """
    start = H_eff if H_eff_start is None else H_eff_start
    return integrate_rate_trapezoid(old_efolds, start, H_eff, dt)


def proper_volume_mean_lapse(proper_volume_weights, alpha) -> float:
    """Proper-volume-weighted mean lapse <alpha>_p = sum(w alpha) / sum(w)."""
    weights = np.asarray(proper_volume_weights, dtype=float)
    return float(np.sum(weights * np.asarray(alpha, dtype=float)) / np.sum(weights))


def cell_hubble(H_eff: float, mean_lapse_proper: float) -> float:
    """Cell volume expansion rate H_cell = H_eff * <alpha>_p (GEAR G-1).

    With zero shift, d ln sqrt(gamma)/dt = -alpha K at every point, so the
    cell's proper volume obeys (1/3) d ln V_p/dt = -<alpha K>_p / 3. On a CMC
    slice K is uniform, which gives H_eff * <alpha>_p.
    """
    return float(H_eff) * float(mean_lapse_proper)


def volume_efolds(ln_proper_volume: float, ln_proper_volume_initial: float) -> float:
    """Read e-folds directly from the cell volume: (1/3) ln(V_p / V_p0)."""
    return (float(ln_proper_volume) - float(ln_proper_volume_initial)) / 3.0


def outer_observables(grid, geometry, scalars, total_stress,
                      dm_density, baryon_density, radiation_density,
                      e_folds: float) -> UnifiedCosmosObservables:
    outer = grid.centers >= 0.8 * grid.r_max
    return UnifiedCosmosObservables(
        H_eff=effective_hubble(geometry, grid.volumes),
        e_folds=float(e_folds),
        phi_outer=float(np.mean(scalars.phi[outer])),
        Pi_outer=float(np.mean(scalars.Pi[outer])),
        rho_outer=float(np.mean(total_stress.rho[outer])),
        rho_dm_outer=float(np.mean(dm_density[outer])),
        rho_b_outer=float(np.mean(baryon_density[outer])),
        rho_r_outer=float(np.mean(radiation_density[outer])),
    )
