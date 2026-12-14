"""V5.5 matter bundle connecting scalar and fluid sectors.

The bundle keeps the physical roles distinct:
- local S and inverted D are archive scalar fields;
- COSMOS phi is the corrected normalized scalar;
- dark matter and baryons are conservative fluids;
- radiation is a p=rho/3 fluid;
- homogeneous Bianchi-I shear is represented only in the homogeneous
  cosmology lane and is absent from the exact spherical local geometry.

No D-to-matter identification or phenomenological interface source exists.
"""
from dataclasses import dataclass
import numpy as np

from .matter_system import (
    BSSNMetricSlice,
    ConservedSpecies,
    Species,
    primitives,
    project_species,
    initialize_dust,
    initialize_radiation,
)
from .scalar_system import scalar_projection, ScalarFields
from .valencia import spherical_metric_from_bssn


RHO_TOTAL_PRESENT = 9.64116e-5
RHO_DM_PRESENT = 2.5857e-5
RHO_B_PRESENT = 4.0306e-6
OMEGA_R_PRESENT = 9.2e-5
OMEGA_SHEAR_PRESENT = 1.745e-8
RHO_R_PRESENT = OMEGA_R_PRESENT * RHO_TOTAL_PRESENT
RHO_SHEAR_PRESENT = OMEGA_SHEAR_PRESENT * RHO_TOTAL_PRESENT


@dataclass
class V55MatterState:
    dark_matter: ConservedSpecies
    baryons: ConservedSpecies
    radiation: ConservedSpecies
    # Separate, opt-in conventional carrier. None means the original GEAR state.
    charged_dust: ConservedSpecies | None = None

    def copy(self) -> "V55MatterState":
        return V55MatterState(
            self.dark_matter.copy(),
            self.baryons.copy(),
            self.radiation.copy(),
            None if self.charged_dust is None else self.charged_dust.copy(),
        )


def metric_slice_from_q(g, s) -> BSSNMetricSlice:
    return BSSNMetricSlice(
        r=np.asarray(g.centers),
        a=np.asarray(s.a),
        b=np.asarray(s.b),
        X=np.asarray(s.X),
        alpha=np.asarray(s.alpha),
        beta=np.asarray(s.beta),
        Aa=np.asarray(s.Aa),
        K=np.asarray(s.K),
        Lambda=np.asarray(s.Lambda),
        B=np.asarray(s.B),
    )


def _metrics(g, s):
    return [
        spherical_metric_from_bssn(
            float(r), float(a), float(b), float(X),
            float(alpha), float(beta)
        )
        for r, a, b, X, alpha, beta in zip(
            g.centers, s.a, s.b, s.X, s.alpha, s.beta
        )
    ]


def initialize_from_archive(
    g, s, include_radiation=True, *, charged_dust_density=None
) -> V55MatterState:
    """Initialize archive matter and an optional separate charged-dust carrier."""
    metrics = _metrics(g, s)
    dm = initialize_dust(
        metrics, np.full(g.n, RHO_DM_PRESENT, dtype=float)
    )
    baryons = initialize_dust(
        metrics, np.full(g.n, RHO_B_PRESENT, dtype=float)
    )
    radiation = initialize_radiation(
        metrics,
        np.full(g.n, RHO_R_PRESENT if include_radiation else 0.0, dtype=float),
    )
    charged_dust = None
    if charged_dust_density is not None:
        density = np.asarray(charged_dust_density)
        if density.dtype.kind not in "iuf" or density.shape != (g.n,):
            raise ValueError("charged_dust_density must be a real profile matching the grid")
        density = np.asarray(density, dtype=float)
        if not np.all(np.isfinite(density)) or np.any(density < 0.0):
            raise ValueError("charged_dust_density must be finite and nonnegative")
        # The first runtime experiment starts at rest so the added initial
        # momentum density is exactly zero and the radial momentum constraint
        # remains consistent with the existing initializer.
        charged_dust = initialize_dust(metrics, density)
    return V55MatterState(dm, baryons, radiation, charged_dust)


def normalized_fluid_densities(
    metric: BSSNMetricSlice,
    state: V55MatterState,
) -> tuple[np.ndarray, np.ndarray]:
    metrics = _metrics_from_slice(metric)
    dm = primitives(metrics, state.dark_matter, Species.DARK_MATTER)
    baryons = primitives(metrics, state.baryons, Species.BARYON)
    return (
        np.asarray([q.rho for q in dm]),
        np.asarray([q.rho for q in baryons]),
    )


def _metrics_from_slice(metric: BSSNMetricSlice):
    return [
        spherical_metric_from_bssn(
            float(r), float(a), float(b), float(X),
            float(alpha), float(beta)
        )
        for r, a, b, X, alpha, beta in zip(
            metric.r, metric.a, metric.b, metric.X,
            metric.alpha, metric.beta
        )
    ]


def total_fluid_projection(
    metric: BSSNMetricSlice,
    state: V55MatterState,
) -> dict[str, np.ndarray]:
    pieces = [
        project_species(metric, state.dark_matter, Species.DARK_MATTER),
        project_species(metric, state.baryons, Species.BARYON),
        project_species(metric, state.radiation, Species.RADIATION),
    ]
    if state.charged_dust is not None:
        # The added carrier is a separate pressureless dust species, not an
        # alias for the archive baryon/DM/radiation or real scalar sectors.
        pieces.append(
            project_species(metric, state.charged_dust, Species.BARYON)
        )
    return {
        key: sum(piece[key] for piece in pieces)
        for key in ("rho", "pr", "pt", "j")
    }


def _electromagnetic_projection_or_zero(
    projection: dict[str, np.ndarray] | None,
    shape: tuple[int, ...],
) -> dict[str, np.ndarray]:
    """Validate an optional already-normalized radial-EM source projection.

    Values must already be in the active Einstein/CMC consumer-array units.
    This helper does not accept a raw electric field or choose its physical
    normalization. None means exactly zero EM contribution.
    """
    required = {"rho", "pr", "pt", "j"}
    if projection is None:
        return {key: np.zeros(shape, dtype=float) for key in required}
    if not isinstance(projection, dict) or set(projection) != required:
        raise ValueError(
            "electromagnetic_projection must contain exactly rho, pr, pt, j"
        )
    out: dict[str, np.ndarray] = {}
    for key in ("rho", "pr", "pt", "j"):
        try:
            value = np.asarray(projection[key], dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"electromagnetic projection {key} must be a finite grid array"
            ) from exc
        if value.shape != shape or not np.all(np.isfinite(value)):
            raise ValueError(
                f"electromagnetic projection {key} must be finite with shape {shape}"
            )
        out[key] = np.array(value, copy=True)
    return out


def total_matter_projection(
    g,
    s,
    scalar_fields: ScalarFields,
    matter: V55MatterState,
    *,
    electromagnetic_projection: dict[str, np.ndarray] | None = None,
    p4_zero_step=None,
) -> dict[str, np.ndarray]:
    """Combine canonical scalar/fluid stress with an optional normalized EM term.

    The optional EM projection must already use the same consumer units as the
    returned Einstein/CMC arrays. It is absent by default. Charge, field
    normalization, matter current and Maxwell evolution remain separate gates.
    """
    metric = metric_slice_from_q(g, s)
    scalar_e, scalar_pr, scalar_pt, scalar_j = scalar_projection(
        g, s, scalar_fields
    )
    if p4_zero_step is None:
        fluid = total_fluid_projection(metric, matter)
        p4 = None
    else:
        from .sd_p4_zero_step import _FrozenSource
        if type(p4_zero_step) is not _FrozenSource or electromagnetic_projection is not None:
            raise ValueError("P4 requires its own frozen projection; EM combination is unsupported")
        p4 = p4_zero_step.stress(g, s, scalar_fields, matter)
        # The frozen source verifies that the legacy dark lane is identically empty.
        # Vacuum dust recovery is undefined, so do not recover that empty lane.
        pieces = [
            project_species(metric, matter.baryons, Species.BARYON),
            project_species(metric, matter.radiation, Species.RADIATION),
        ]
        if matter.charged_dust is not None:
            pieces.append(project_species(metric, matter.charged_dust, Species.BARYON))
        fluid = {key: sum(piece[key] for piece in pieces) for key in ("rho", "pr", "pt", "j")}
    em = _electromagnetic_projection_or_zero(
        electromagnetic_projection, np.shape(scalar_e)
    )

    if electromagnetic_projection is None:
        # Preserve the original scalar+fluid arithmetic path exactly when the
        # optional sector is absent (including avoiding gratuitous +0 ops).
        total = {
            "rho": scalar_e + fluid["rho"],
            "pr": scalar_pr + fluid["pr"],
            "pt": scalar_pt + fluid["pt"],
            "j": scalar_j + fluid["j"],
        }
    else:
        total = {
            "rho": scalar_e + fluid["rho"] + em["rho"],
            "pr": scalar_pr + fluid["pr"] + em["pr"],
            "pt": scalar_pt + fluid["pt"] + em["pt"],
            "j": scalar_j + fluid["j"] + em["j"],
        }
        if not all(np.all(np.isfinite(value)) for value in total.values()):
            raise ValueError("combined matter/EM projection is non-finite")

    if p4 is not None:
        total = {key: value + p4[key] for key, value in total.items()}
        if not all(np.all(np.isfinite(value)) for value in total.values()):
            raise ValueError("combined P4 matter projection is non-finite")

    return {
        **total,
        "fluid": fluid,
        "scalar": {
            "rho": scalar_e,
            "pr": scalar_pr,
            "pt": scalar_pt,
            "j": scalar_j,
        },
        "electromagnetic": em,
    }


def dm_density(metric: BSSNMetricSlice, matter: V55MatterState) -> np.ndarray:
    """Return the raw archive-normalized DM rest-density profile.

    This is the conservative-state density used by the coupled scalar/DM RHS,
    before stress projection. Einstein-source stress arrays are produced by
    project_species/total_fluid_projection, which apply the single 1/KAPPA
    conversion covered by test_fluid_projection_kappa_contract.
    """
    return normalized_fluid_densities(
        metric, matter
    )[0]


def exchange_pair(
    beta_dm: float,
    rho_dm: np.ndarray,
    dphi_t: np.ndarray,
    dphi_r: np.ndarray,
) -> dict[str, np.ndarray]:
    """Return the locked DM/scalar covector exchange pair."""
    q_t = beta_dm * rho_dm * dphi_t
    q_r = beta_dm * rho_dm * dphi_r
    return {
        "dm_t": q_t,
        "dm_r": q_r,
        "phi_t": -q_t,
        "phi_r": -q_r,
        "net_t": np.zeros_like(q_t),
        "net_r": np.zeros_like(q_r),
    }


def radiation_density_normalized(
    metric: BSSNMetricSlice, state: V55MatterState
) -> np.ndarray:
    """Return archive-normalized radiation density consistently with all sectors."""
    projection = project_species(
        metric, state.radiation, Species.RADIATION
    )
    return projection["rho"]


def species_states(metric: BSSNMetricSlice, state: V55MatterState):
    metrics = _metrics_from_slice(metric)
    result = {
        "dark_matter": primitives(
            metrics, state.dark_matter, Species.DARK_MATTER
        ),
        "baryons": primitives(
            metrics, state.baryons, Species.BARYON
        ),
        "radiation": primitives(
            metrics, state.radiation, Species.RADIATION
        ),
    }
    if state.charged_dust is not None:
        result["charged_dust"] = primitives(
            metrics, state.charged_dust, Species.BARYON
        )
    return result
