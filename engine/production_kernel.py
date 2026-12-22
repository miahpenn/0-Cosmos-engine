# Campaign diagnostic build: CMC turnaround response instrumentation remains diagnostic-only.
# Deep worldtube causal audit: radiation transport/source and COSMOS characteristics.
"""Integrated V5.5 production state and synchronized PIRK2 evolution.

The machine carries one global spherical spacetime with:
- reference-metric BSSN geometry;
- local S/D scalar fields;
- corrected COSMOS scalar;
- conservative beta-coupled dark matter: S-D matter, one transported density whose coupling follows phi,
  beta_eff(phi) = BETA_DM f_D(phi) (Nov 17 2026; engine/scalar_system.py; the imported, fully coupled dust is the
  labelled reference scalar_system.imported_dust_reference());
- conservative baryonic dust;
- conservative radiation p=rho/3;
- derived proper time, trapping, Misner-Sharp, and cycle/handoff ledgers.

The external vendor supplies numerical geometry operators/PIRK ordering only.
All V5.5 matter equations and source terms remain local to this repository.

No bounce, reset, branch flip, shell source, fitted feedback coefficient,
lapse floor, ejection threshold, or physical stop is present.

Outer edge (HANDOFF Nov 15 2026 (3), task 2; decision 2 confirmed by Jeremiah). The closure is a property of the
grid the state carries, threaded explicitly through the operators, the fluid flux and the lapse solve
(engine/lattice_wall.py); nothing module-wide is replaced:
  "lattice_wall"  EXPANDING runs, by default: production's default start (today, background alone) and, since the
                  pocket-fixtures step (Nov 16 2026, Jeremiah: "its own labelled change"), the two labelled pocket
                  fixtures ("rescaled_pocket", "inherited_pocket"). The zero-flux lattice wall, labelled "identical
                  neighbours, in step: one-stone simplification". It REFLECTS outgoing waves (correct for identical
                  neighbours, wrong for isolated set-ups). Clock "i": alpha = 1 at the wall (the wall shell's proper
                  time); physical results compared with the cosmos lane are read on the fluids' clock
                  (diagnostics()["fluids_clock_rate"]). LABELLED: the fixtures' DATA CHANGE on the wall, from the
                  areal slice of engine/v55_initial.py to the conformally flat cell slice
                  (lattice_wall.conformal_wall_initial_data); same S and D profiles in the coordinate r.
  "open_edge"     STATIC and ISOLATED runs, the hand-floor reference and the radial-Maxwell experiment by default;
                  the pocket fixtures' REFERENCE when asked for by name (outer_edge="open_edge": the areal slice,
                  bit-identical to the fixtures before this step): the pinned incoming-light reconstruction and the
                  projected-K-dot CMC lapse, unchanged (bit-identical to the code before the wall was added). Its K-dot
                  reads the stored lapse, so a lapse error is not damped (results/floor-swap-2026-11-15/KERNEL_DRIFT.md).
"""
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
import math
import numpy as np

from .handoff import CycleLedger, handoff_from_ledger
from .cmc_gauge import solve_cmc_lapse
from .production_contract import KernelCapabilities
from .invariant_diagnostics import (
    misner_sharp_mass_from_chi,
    trapping_indicator_from_areal_radius,
)
from .cosmology_observables import (
    effective_hubble,
    append_efolds,
    cell_hubble,
    proper_volume_mean_lapse,
    volume_efolds,
    integrate_rate_trapezoid,
)
from .atomic_io import atomic_savez_compressed
from .stress_energy import assemble_total_stress_energy
from .worldtube import areal_radius_derivative, misner_sharp_shift_flux
from .dust_shell import (
    MIDPOINT, SHELL, book_exchange, dust_rhs, require_dust_measure, shell_checkpoint_arrays,
    step_exchange,
)
from .matter_rhs import species_rhs
from .matter_system import (
    Species,
    ConservedSpecies,
    SphericalMetric,
    geometry_metric_derivatives,
    _metric_arrays,
    _species_rhs_components,
    primitives as matter_primitives,
    _reconstructed_primitive,
    _hll_flux,
    _valencia_flux,
    _valencia_source,
    validate_species_admissibility,
)
from .scalar_system import ScalarFields, scalar_rhs_arrays
from . import scalar_system as _scalar_system
from .v55_initial import build_initial_data
from .v55_matter import (
    V55MatterState,
    dm_density,
    metric_slice_from_q,
    total_matter_projection,
)
from .radial_maxwell import RadialMaxwellState
from .native_geometry import NativeSphericalCellGrid, native_cmc_explicit_metric_rhs
from . import v55_pirk_adapter as adapter
from . import lattice_wall as _wall

from .model_constants import BETA_DM  # one copy: engine/model_constants.py

LAMBDA_M = 2.0
CONSTRAINT_INNER_EXCLUSION_RADIUS = 5.0


def _peak_witness(values, radii, mask=None):
    """Return (index, radius, signed value) for the absolute peak on a mask."""
    values = np.asarray(values, dtype=float)
    radii = np.asarray(radii, dtype=float)
    if values.ndim != 1 or radii.ndim != 1 or values.shape != radii.shape:
        raise ValueError("peak witness values and radii must be matching 1-D arrays")
    if mask is None:
        indices = np.arange(values.size)
    else:
        selected = np.asarray(mask, dtype=bool)
        if selected.shape != values.shape:
            raise ValueError("peak witness mask must match the profile shape")
        indices = np.flatnonzero(selected)
    if indices.size == 0:
        raise ValueError("peak witness mask selects no grid points")
    idx = int(indices[np.argmax(np.abs(values[indices]))])
    return idx, float(radii[idx]), float(values[idx])


def _copy_final_cmc_state(target, source):
    """Copy the full CMC explicit/gauge slice, independent of RHS key shape."""
    for name in ("a", "b", "X", "alpha", "beta"):
        setattr(target, name, np.asarray(getattr(source, name)).copy())


@dataclass
class ProductionState:
    grid: object
    geometry: object
    scalars: ScalarFields
    matter: V55MatterState
    t: float = 0.0
    tau: float = 0.0
    e_folds: float = 0.0
    cycle: CycleLedger = field(default_factory=CycleLedger)
    history: list[dict] = field(default_factory=list)
    handoffs: list = field(default_factory=list)
    # Optional feature-gated Maxwell state stays last to preserve positional API.
    electromagnetic: RadialMaxwellState | None = None
    # ln V_p of the initial slice (production sqrt(gamma) convention), the
    # reference for the ledger's volume_efolds readout (GEAR G-1). Added after
    # the Maxwell field to keep the positional API. Not written to checkpoints,
    # so checkpoint files are unchanged; run_production records it in
    # ledgers.json under "volume_reference".
    # RESTORE RULE: a state built outside initialize() has None here and its
    # rows carry no volume_efolds. A restore that calls initialize() and then
    # overwrites the arrays keeps the reference of the slice initialize()
    # built, which is right only if initialize() was called with the original
    # run's arguments. Such a restore must set this field from the original
    # run's record (ledgers.json "volume_reference") or set it to None.
    ln_proper_volume_initial: float | None = None
    # Measure of the dark-matter and baryon update this state belongs to (engine/dust_shell.py, F32).
    dust_measure: str = MIDPOINT


class V55ProductionKernel:
    """Unvalidated production-facing implementation of the full state graph."""

    capabilities = KernelCapabilities(
        reference_metric_bssn=True,
        pirk2=True,
        moving_gauge=True,
        dm_momentum=True,
        baryon_momentum=True,
        radiation=True,
        invariant_trapping=True,
        misner_sharp_current=True,
        # The executable opt-in research path is present; admission remains
        # separately marked research_only_not_admitted by campaign reporting.
        radial_maxwell=True,
    )
    validation_state = "implemented_not_campaign_validated"

    def initialize(
        self,
        resolution: int = 80,
        r_max: float = 40.0,
        *,
        amplitude: float | None = None,
        width: float | None = None,
        D_amplitude: float | None = None,
        include_radiation: bool = True,
        radial_maxwell_charge_to_mass: float | None = None,
        charged_dust_density: np.ndarray | None = None,
        initial_structure: str | None = None,
        pocket_x: float | None = None,
        outer_edge: str | None = None,
        wall_clock: str = _wall.DEFAULT_WALL_CLOCK,
        supplied_slice=None,
        eight_node_areal: bool = False,
    ) -> ProductionState:
        """Production start: today, background alone ("no structure placed") by default.

        initial_structure: "none" (default), "rescaled_pocket" (fixture, pocket_x by hand),
        "inherited_pocket" (fixture, x ~ 157 inherited), "hand_floor_reference" (reference only;
        the default under engine.scalar_system.hand_floor_reference()), "supplied_slice" (W1 entry: a grid-aligned
        v55_initial.SuppliedSlice passed as supplied_slice; open edge only). See engine/v55_initial.py.
        amplitude, width and D_amplitude shape the pockets and the reference only (defaults 0.01, 7.0, 1e-10
        there); the background-only default refuses them rather than dropping them.

        outer_edge: "lattice_wall" or "open_edge" (engine/lattice_wall.py), chosen per run. Default
        (lattice_wall.default_edge, no module state): the lattice wall for production's start (initial_structure
        "none": today, background alone) and the rescaled pocket fixture, labelled "identical neighbours, in step:
        one-stone simplification" (the wall reflects outgoing waves); the open edge for the inherited pocket fixture
        (LABELLED "wall behaviour unresolved": lattice_wall.INHERITED_POCKET_WALL_LABEL), the hand-floor reference
        and the radial-Maxwell experiment (their pinned data are areal slices built for it; the wall has no EM sector).
        The background is exactly flat (psi = 1), so its data are the same on both edges. A pocket fixture on the
        wall gets the conformally flat cell slice (lattice_wall.conformal_wall_initial_data): LABELLED, its data
        differ from the areal slice it has on the open edge (lattice_wall.POCKET_FIXTURE_WALL_LABEL). The fixtures'
        open-edge reference stays available by name, outer_edge="open_edge", bit-identical to before.
        eight_node_areal: opt into the candidate eight-node quadrature for open-edge areal starts.
        wall_clock: "i" (alpha = 1 at the wall, the default) or "ii" (Kdot = <Q>); wall only.
        """
        from . import scalar_system as _scalar_system

        grid_ops, vacuum, _ = adapter.vendor_modules()
        structure = (
            _scalar_system.DEFAULT_INITIAL_STRUCTURE if initial_structure is None else initial_structure
        )
        if outer_edge is None:
            outer_edge = _wall.default_edge(
                structure,
                electromagnetic=(radial_maxwell_charge_to_mass is not None or charged_dust_density is not None),
            )
        if outer_edge not in _wall.OUTER_EDGES:
            raise ValueError(f"outer_edge must be one of {_wall.OUTER_EDGES}, not {outer_edge!r}")
        if outer_edge == _wall.LATTICE_WALL and (
            radial_maxwell_charge_to_mass is not None or charged_dust_density is not None
        ):
            raise NotImplementedError("the lattice wall has no electromagnetic sector")
        if outer_edge == _wall.LATTICE_WALL and (structure == "supplied_slice" or supplied_slice is not None):
            # W1 entry (v55_initial.SuppliedSlice): open edge only; the wall builds its own conformally flat slice.
            raise ValueError("a supplied slice runs on the open edge only")
        if eight_node_areal and outer_edge != _wall.OPEN_EDGE:
            raise ValueError("eight_node_areal requires an open-edge areal start")
        grid = grid_ops.SphericalCellGrid(resolution, r_max)
        init = build_initial_data(
            grid,
            vacuum.flat_state,
            amplitude=amplitude,
            width=width,
            D_amplitude=D_amplitude,
            include_radiation=include_radiation,
            eight_node_areal=eight_node_areal,
            initial_structure=initial_structure,
            pocket_x=pocket_x,
            charged_dust_density=charged_dust_density,
            radial_maxwell_charge_to_mass=radial_maxwell_charge_to_mass,
            supplied_slice=supplied_slice,
        )
        electromagnetic = None
        if radial_maxwell_charge_to_mass is not None:
            if init.matter.charged_dust is None:
                raise ValueError(
                    "radial Maxwell requires a separately initialized charged-dust state"
                )
            electromagnetic = RadialMaxwellState.from_charged_dust(
                grid, init.matter.charged_dust, radial_maxwell_charge_to_mass
            )
        elif charged_dust_density is not None:
            raise ValueError(
                "charged_dust_density requires radial_maxwell_charge_to_mass"
            )
        if outer_edge == _wall.LATTICE_WALL:
            grid = _wall.as_lattice_wall(grid, wall_clock)
            if structure != "none":
                # LABELLED (lattice_wall.POCKET_FIXTURE_WALL_LABEL): a pocket fixture on the wall starts on the
                # conformally flat cell slice, not on the areal slice it has on the open edge.
                geometry, matter, _ = _wall.conformal_wall_initial_data(
                    grid, init.geometry, init.scalars, include_radiation=include_radiation
                )
                init = type(init)(
                    geometry=geometry, scalars=init.scalars, matter=matter,
                    H0=init.H0, include_radiation=include_radiation,
                )
        validate_species_admissibility(
            metric_slice_from_q(grid, init.geometry), init.matter.radiation,
            Species.RADIATION, stage="initialization",
        )
        # Initialize the production slice on the same stage-aware CMC gauge
        # that is carried throughout evolution.
        init.geometry.alpha = self._solve_lapse_for_state(
            grid, init.geometry, init.scalars, init.matter, electromagnetic
        )[0]
        init.geometry.beta.fill(0.0)
        init.geometry.B.fill(0.0)
        from .cmc_gauge import _proper_volume_weights
        _, initial_proper_volume = _proper_volume_weights(grid, init.geometry)
        return ProductionState(
            grid=grid,
            geometry=init.geometry,
            scalars=init.scalars,
            matter=init.matter,
            electromagnetic=electromagnetic,
            e_folds=0.0,
            ln_proper_volume_initial=float(np.log(initial_proper_volume)),
            dust_measure=self.dust_measure,
        )

    @staticmethod
    def _d1(grid, values, parity):
        return grid.cell_derivative_fourth(values, parity=parity)

    @staticmethod
    def _solve_lapse(
        grid, geometry, scalars, matter, *, electromagnetic_projection=None
    ):
        if _wall.is_lattice_wall(grid):
            if electromagnetic_projection is not None:
                raise NotImplementedError("the lattice wall has no electromagnetic sector")
            return _wall.solve_wall_lapse(grid, geometry, scalars, matter)
        if electromagnetic_projection is None:
            return solve_cmc_lapse(grid, geometry, scalars, matter)
        return solve_cmc_lapse(
            grid, geometry, scalars, matter,
            electromagnetic_projection=electromagnetic_projection,
        )

    @staticmethod
    def _electromagnetic_projection(grid, geometry, electromagnetic):
        if electromagnetic is None:
            return None
        return electromagnetic.stress_projection(grid, geometry)

    def _solve_lapse_for_state(
        self, grid, geometry, scalars, matter, electromagnetic, *, p4_zero_step=None
    ):
        if p4_zero_step is not None:
            if _wall.is_lattice_wall(grid) or electromagnetic is not None:
                raise ValueError("P4 diagnostic CMC does not admit wall or EM")
            return solve_cmc_lapse(grid, geometry, scalars, matter, p4_zero_step=p4_zero_step)
        projection = self._electromagnetic_projection(
            grid, geometry, electromagnetic
        )
        if projection is None:
            # Preserve legacy override signatures and the original no-EM path.
            return self._solve_lapse(grid, geometry, scalars, matter)
        return self._solve_lapse(
            grid, geometry, scalars, matter,
            electromagnetic_projection=projection,
        )

    def _geometry_stage_terms(
        self, grid, geometry, scalars, matter, electromagnetic, *, p4_zero_step=None
    ):
        """Use native CMC a/b/X RHS; retain pinned primary/Lambda/source blocks."""
        if p4_zero_step is not None and (_wall.is_lattice_wall(grid) or electromagnetic is not None):
            raise ValueError("P4 diagnostic geometry does not admit wall or EM")
        projection = self._electromagnetic_projection(
            grid, geometry, electromagnetic
        )
        if _wall.is_lattice_wall(grid):
            if projection is not None:
                raise NotImplementedError("the lattice wall has no electromagnetic sector")
            grid = _wall.bind(grid, geometry)
            return adapter.geometry_stage_terms(
                grid, geometry, scalars, matter, lambda_m=LAMBDA_M,
                explicit_rhs_override=native_cmc_explicit_metric_rhs(
                    _wall.native_wall_grid(grid), geometry
                ),
            )
        native_grid = NativeSphericalCellGrid(grid.n, grid.r_max)
        native_centers = np.asarray(native_grid.centers, dtype=float)
        production_centers = np.asarray(grid.centers, dtype=float)
        if (
            native_centers.shape != production_centers.shape
            or not np.allclose(
                native_centers, production_centers, rtol=0.0, atol=1.0e-14
            )
        ):
            raise ValueError(
                "native CMC RHS grid centres do not match the production grid"
            )
        explicit_native = native_cmc_explicit_metric_rhs(native_grid, geometry)
        adapter_kwargs = {
            "lambda_m": LAMBDA_M,
            "explicit_rhs_override": explicit_native,
        }
        if projection is not None:
            adapter_kwargs["electromagnetic_projection"] = projection
        if p4_zero_step is not None:
            adapter_kwargs["p4_zero_step"] = p4_zero_step
        return adapter.geometry_stage_terms(
            grid, geometry, scalars, matter, **adapter_kwargs
        )

    def _charged_dust_mass_flux_faces(self, state: ProductionState) -> np.ndarray:
        """Return the active same-stage Valencia rest-mass flux for the carrier."""
        if state.matter.charged_dust is None:
            raise ValueError("radial Maxwell state requires a separate charged-dust carrier")
        metric = metric_slice_from_q(state.grid, state.geometry)
        derivatives = geometry_metric_derivatives(
            metric,
            lambda values, parity: self._d1(state.grid, values, parity),
        )
        face_flux, _, _, _, _, _ = _species_rhs_components(
            metric, derivatives, state.matter.charged_dust, Species.BARYON
        )
        mass_flux = np.asarray(face_flux[:, 0], dtype=float)
        if mass_flux.shape != (state.grid.n + 1,) or not np.all(np.isfinite(mass_flux)):
            raise FloatingPointError("charged-dust rest-mass face flux is malformed")
        if mass_flux[0] != 0.0:
            raise ValueError("charged-dust rest-mass flux must vanish at the regular centre")
        return mass_flux

    def _apply_outer_boundary_for_state(
        self, grid, geometry, scalars, matter, electromagnetic
    ):
        projection = self._electromagnetic_projection(
            grid, geometry, electromagnetic
        )
        if projection is None:
            return self._apply_outer_light_boundary(grid, geometry, scalars, matter)
        return self._apply_outer_light_boundary(
            grid, geometry, scalars, matter,
            electromagnetic_projection=projection,
        )

    def _rhs(self, state: ProductionState, *, p4_zero_step=None):
        measure = require_dust_measure(getattr(state, "dust_measure", MIDPOINT), self.dust_measure)
        if p4_zero_step is not None:
            if measure != MIDPOINT:
                raise ValueError("P4 diagnostic RHS does not admit the shell dust measure")
            if (_wall.is_lattice_wall(state.grid) or state.electromagnetic is not None
                    or state.matter.charged_dust is not None):
                raise ValueError("P4 diagnostic RHS does not admit wall, EM or charged dust")
            grid, q, f = state.grid, state.geometry, state.scalars
            p4_zero_step._check(grid, q, f, state.matter)
            # Never recover or flux the empty legacy dark lane on this path.
            srhs = scalar_rhs_arrays(grid, q, f, p4_zero_step=p4_zero_step)
            metric = metric_slice_from_q(grid, q)
            md = geometry_metric_derivatives(metric, lambda values, parity: self._d1(grid, values, parity))
            ordinary_rhs = {
                name: species_rhs(metric, md, getattr(state.matter, name), species)
                for name, species in (("baryons", Species.BARYON), ("radiation", Species.RADIATION))
            }
            return srhs, ordinary_rhs, md
        if _wall.is_lattice_wall(state.grid):
            return self._wall_rhs(state)
        metric = metric_slice_from_q(state.grid, state.geometry)

        rho_dm = dm_density(metric, state.matter)
        # S-D matter: beta_eff(phi) = BETA_DM f_D(phi) per cell (the split follows phi); BETA_DM on the references.
        beta_dm = _scalar_system.dark_matter_coupling(state.scalars.phi, BETA_DM)
        srhs = scalar_rhs_arrays(
            state.grid,
            state.geometry,
            state.scalars,
            beta_dm=beta_dm,
            rho_dm=rho_dm,
        )

        md = geometry_metric_derivatives(
            metric,
            lambda values, parity: self._d1(state.grid, values, parity),
        )
        dphi_t = srhs.phi
        dphi_r = self._d1(state.grid, state.scalars.phi, 1)

        mrhs = {}
        exchange = {}
        for name, species in (
            ("dark_matter", Species.DARK_MATTER),
            ("baryons", Species.BARYON),
            ("radiation", Species.RADIATION),
        ):
            shell = self._shell_dust(species)
            fluid_rhs = dust_rhs if shell else species_rhs
            mrhs[name] = fluid_rhs(
                metric,
                md,
                getattr(state.matter, name),
                species,
                dphi_t=dphi_t if species is Species.DARK_MATTER else None,
                dphi_r=dphi_r if species is Species.DARK_MATTER else None,
                beta_dm=beta_dm,
                **({"exchange": exchange} if shell and species is Species.DARK_MATTER else {}),
            )
        self._book_dust_exchange(state.grid, state, metric, srhs, dphi_r, exchange)

        carrier = state.matter.charged_dust
        if carrier is not None:
            carrier_rhs = species_rhs(
                metric, md, carrier, Species.BARYON
            )
            if state.electromagnetic is not None:
                force_energy, force_momentum, _ = state.electromagnetic.lorentz_source(
                    state.grid, state.geometry, metric, carrier
                )
                carrier_rhs = ConservedSpecies(
                    carrier_rhs.rest,
                    carrier_rhs.energy_t + force_energy,
                    carrier_rhs.momentum_r + force_momentum,
                )
            mrhs["charged_dust"] = carrier_rhs
        elif state.electromagnetic is not None:
            raise ValueError(
                "radial Maxwell requires a separate charged-dust matter state"
            )
        return srhs, mrhs, md

    # F32, explicit opt-in: set kernel.dust_measure = "shell" before initialize() to put dark matter and baryons on the
    # true shell measure (engine/dust_shell.py). The default is the earlier midpoint measure, unchanged. The choice is
    # stamped on the state; a kernel refuses a state of the other measure. Radiation and the charged carrier (whose
    # Gauss shells close on rest * dr) always keep the earlier one.
    dust_measure = MIDPOINT

    def _shell_dust(self, species) -> bool:
        return self.dust_measure == SHELL and species is not Species.RADIATION

    _dust_exchange = None

    def _book_dust_exchange(self, grid, state, metric, srhs, dphi_r, exchange):
        """Shell runs only: book this stage's dark-matter/scalar exchange, or refuse the stage (dust_shell)."""
        self._dust_exchange = None
        if self.dust_measure != SHELL:
            return
        f = state.scalars
        pull = srhs.Pi - scalar_rhs_arrays(grid, state.geometry, f).Pi  # the consumed rate less the free field's
        sqrt_gamma = np.array([m.sqrt_gamma for m in _metric_arrays(metric)])
        lever = sqrt_gamma * f.Pi, -sqrt_gamma * dphi_r
        self._dust_exchange = book_exchange(
            metric.r, exchange["dust"], [x * pull for x in lever], [x * srhs.Pi for x in lever])

    def _wall_rhs(self, state: ProductionState):
        """_rhs on a lattice-wall grid: operators bound to the stage's geometry, the wall's face fluxes (W2)."""
        if state.matter.charged_dust is not None or state.electromagnetic is not None:
            raise NotImplementedError("the lattice wall has no electromagnetic sector")
        grid = _wall.bind(state.grid, state.geometry)
        metric = metric_slice_from_q(grid, state.geometry)
        rho_dm = dm_density(metric, state.matter)
        beta_dm = _scalar_system.dark_matter_coupling(state.scalars.phi, BETA_DM)   # S-D matter (see _rhs)
        srhs = scalar_rhs_arrays(
            grid, state.geometry, state.scalars, beta_dm=beta_dm, rho_dm=rho_dm,
        )
        md = geometry_metric_derivatives(
            metric, lambda values, parity: self._d1(grid, values, parity),
        )
        dphi_t = srhs.phi
        dphi_r = self._d1(grid, state.scalars.phi, 1)
        mrhs = {}
        exchange = {}
        for name, species in (
            ("dark_matter", Species.DARK_MATTER),
            ("baryons", Species.BARYON),
            ("radiation", Species.RADIATION),
        ):
            shell = self._shell_dust(species)
            fluid_rhs = dust_rhs if shell else _wall.wall_species_rhs
            mrhs[name] = fluid_rhs(
                metric, md, getattr(state.matter, name), species,
                dphi_t=dphi_t if species is Species.DARK_MATTER else None,
                dphi_r=dphi_r if species is Species.DARK_MATTER else None,
                beta_dm=beta_dm,
                **({"wall_faces": _wall.wall_face_fluxes} if shell else {}),
                **({"exchange": exchange} if shell and species is Species.DARK_MATTER else {}),
            )
        self._book_dust_exchange(grid, state, metric, srhs, dphi_r, exchange)
        return srhs, mrhs, md

    @staticmethod
    def _apply_outer_light_boundary(
        grid, geometry, scalars, matter, *, electromagnetic_projection=None, p4_zero_step=None
    ) -> None:
        """Apply the pinned R0 incoming-light constraint at the finite radius.

        An optional pre-normalized EM projection follows the canonical total
        stress path. The feature-gated conventional radial-Maxwell experiment
        supplies it from the stage-local Q-face state; default runs remain EM-free.
        On the lattice wall nothing is prescribed (W3): the interior equations evolve the last cell.
        """
        if _wall.is_lattice_wall(grid):
            if p4_zero_step is not None:
                raise ValueError("P4 diagnostic boundary does not admit a lattice wall")
            return None
        adapter.vendor_modules()
        from bssn_characteristic_boundary import apply_light_constraint_boundary

        if p4_zero_step is not None:
            total = assemble_total_stress_energy(
                grid, geometry, scalars, matter,
                electromagnetic_projection=electromagnetic_projection, p4_zero_step=p4_zero_step,
            )
        elif electromagnetic_projection is None:
            total = assemble_total_stress_energy(
                grid, geometry, scalars, matter
            )
        else:
            total = assemble_total_stress_energy(
                grid, geometry, scalars, matter,
                electromagnetic_projection=electromagnetic_projection,
            )
        apply_light_constraint_boundary(
            grid, geometry, total.rho, total.j
        )

    def observe_p4_no_step(self, state: ProductionState, roster, *,
                           active_cells, frame, enabled=False):
        """Probe native source dispatch on disposable open-edge trial slices.

        The flat physical geometry and fields remain frozen. Only the trial
        outer Aa and normalized lapse can change. No packet advance, dark
        fluid RHS, evolution, clock redefinition or state installation.
        """
        from .sd_p4_stage_source import prepare_stage

        if enabled is not True:
            raise ValueError("P4 native observation requires explicit opt-in")
        if state.electromagnetic is not None or _wall.is_lattice_wall(state.grid):
            raise ValueError("P4 native observation does not admit EM or a lattice wall")

        grid, f, m = state.grid, state.scalars.copy(), state.matter.copy()
        initial_geometry = state.geometry.copy()
        initial = prepare_stage(grid, initial_geometry, f, m, roster,
                                active_cells=active_cells, frame=frame,
                                enabled=True, beta=BETA_DM)
        boundary_geometry = initial_geometry.copy()
        boundary_input = initial._rebind_gauge_only(
            grid, boundary_geometry, f, m, transition="outer_Aa",
        )
        self._apply_outer_light_boundary(
            grid, boundary_geometry, f, m, p4_zero_step=boundary_input._source,
        )
        # The writer just invalidated its bound token. Rebind against the
        # independent unmodified baseline, not against that writer token.
        after_boundary = initial._rebind_gauge_only(
            grid, boundary_geometry, f, m, transition="outer_Aa",
        )
        alpha, pre_lapse_kdot = self._solve_lapse_for_state(
            grid, boundary_geometry, f, m, None, p4_zero_step=after_boundary._source,
        )
        endpoint_geometry = boundary_geometry.copy()
        alpha = np.asarray(alpha)
        if alpha.shape != endpoint_geometry.alpha.shape or alpha.dtype != endpoint_geometry.alpha.dtype:
            raise ValueError("P4 trial CMC lapse has a mismatched shape or dtype")
        endpoint_geometry.alpha[:] = alpha
        endpoint = after_boundary._rebind_gauge_only(
            grid, endpoint_geometry, f, m, transition="cmc_alpha",
        )
        token = endpoint._source
        trial = ProductionState(grid, endpoint_geometry, f, m)
        scalar_rhs, ordinary_rhs, _ = self._rhs(trial, p4_zero_step=token)
        geom_terms = self._geometry_stage_terms(grid, endpoint_geometry, f, m, None,
                                                p4_zero_step=token)
        total = assemble_total_stress_energy(grid, endpoint_geometry, f, m, p4_zero_step=token)
        raw = adapter.geometry_constraints(grid, endpoint_geometry)
        from .cmc_gauge import target_kdot
        endpoint_kdot = target_kdot(grid, endpoint_geometry, f, m, p4_zero_step=token)
        token._check(grid, endpoint_geometry, f, m)
        return dict(alpha=endpoint_geometry.alpha.copy(), outer_Aa=float(endpoint_geometry.Aa[-1]),
                    pre_lapse_kdot=pre_lapse_kdot, kdot=endpoint_kdot, stress=total,
                    hamiltonian=raw["hamiltonian"]-16*math.pi*total.rho,
                    momentum=raw["momentum"]-8*math.pi*total.j,
                    scalar_rhs=scalar_rhs, ordinary_matter_rhs=ordinary_rhs, geometry_rhs=geom_terms,
                    exchange=endpoint.shell_exchange, roster=endpoint.roster,
                    legacy_fluid_clock=None)

    @staticmethod
    def _add_matter(base: ConservedSpecies, rhs, factor: float) -> ConservedSpecies:
        return ConservedSpecies(
            base.rest + factor * rhs.rest,
            base.energy_t + factor * rhs.energy_t,
            base.momentum_r + factor * rhs.momentum_r,
        )

    def step(self, state: ProductionState, dt: float) -> ProductionState:
        if not np.isfinite(dt) or dt <= 0.0:
            raise ValueError("dt must be finite and positive")

        grid = state.grid
        g0 = state.geometry.copy()
        s0 = state.scalars
        m0 = state.matter
        em0 = state.electromagnetic

        # Reject an inadmissible accepted input before CMC source assembly
        # can recover radiation primitives; only this typed rejection retries.
        validate_species_admissibility(
            metric_slice_from_q(grid, g0), m0.radiation, Species.RADIATION,
            stage="initial",
        )

        # The quadrature left endpoint is the saved accepted slice. Capture
        # its lapse before the stage-local CMC refresh below; otherwise the
        # accumulated tau would use a rate different from the tau_rate recorded
        # for this endpoint in the campaign history.
        H_eff_start = effective_hubble(state.geometry, grid.volumes)
        tau_rate_start = float(state.geometry.alpha[0])

        # The lapse is elliptically determined by the current CMC slice.
        # Spatial shift is zero in the spherical CMC branch.
        g0.alpha = self._solve_lapse_for_state(
            grid, g0, s0, m0, em0
        )[0]
        tau_rate_start_refreshed = float(g0.alpha[0])
        g0.beta.fill(0.0)
        g0.B.fill(0.0)
        validate_species_admissibility(
            metric_slice_from_q(grid, g0), m0.radiation, Species.RADIATION,
            stage="initial",
        )

        stage0 = ProductionState(
            grid=grid, geometry=g0, scalars=s0, matter=m0,
            electromagnetic=em0,
            t=state.t, tau=state.tau, e_folds=state.e_folds, dust_measure=state.dust_measure,
        )
        srhs0, mrhs0, _ = self._rhs(stage0)
        exchange0 = self._dust_exchange
        flux0 = None
        em1 = em0
        if em0 is not None:
            flux0 = self._charged_dust_mass_flux_faces(stage0)
            em1 = em0.advance(dt, flux0)
        gterms0 = self._geometry_stage_terms(
            grid, g0, s0, m0, em0
        )

        # TRUE-PIRK predictor with CMC: advance only the metric's
        # explicit variables. Alpha and shift are gauge variables here and are
        # resolved from the predictor slice rather than integrated by 1+log.
        g_explicit1 = g0.copy()
        for name in ("a", "b", "X"):
            setattr(
                g_explicit1,
                name,
                getattr(g0, name) + dt * gterms0["explicit"][name],
            )
        g_explicit1.beta.fill(0.0)
        g_explicit1.B.fill(0.0)

        s1 = ScalarFields(
            *(
                getattr(s0, name) + dt * getattr(srhs0, name)
                for name in ("S", "PS", "D", "PD", "phi", "Pi")
            )
        )
        m1_base = tuple(
            self._add_matter(getattr(m0, name), mrhs0[name], dt)
            for name in ("dark_matter", "baryons", "radiation")
        )
        m1_charged = (
            None if m0.charged_dust is None
            else self._add_matter(m0.charged_dust, mrhs0["charged_dust"], dt)
        )
        m1 = V55MatterState(*m1_base, charged_dust=m1_charged)

        validate_species_admissibility(
            metric_slice_from_q(grid, g_explicit1), m1.radiation,
            Species.RADIATION, stage="explicit-predictor",
        )
        g_explicit1.alpha = self._solve_lapse_for_state(
            grid, g_explicit1, s1, m1, em1
        )[0]
        validate_species_admissibility(
            metric_slice_from_q(grid, g_explicit1), m1.radiation,
            Species.RADIATION, stage="explicit-predictor",
        )
        gterms_pred = self._geometry_stage_terms(
            grid, g_explicit1, s1, m1, em1
        )
        _, vacuum, _ = adapter.vendor_modules()

        g1 = g_explicit1.copy()
        g1.Aa = g0.Aa + dt * (
            0.5 * gterms0["primary_l2"]["Aa"]
            + 0.5 * gterms_pred["primary_l2"]["Aa"]
            + gterms0["primary_l3"]["Aa"]
        )
        g1.K = g0.K + dt * (
            0.5 * gterms0["primary_l2"]["K"]
            + 0.5 * gterms_pred["primary_l2"]["K"]
            + gterms0["primary_l3"]["K"]
        )
        g1.Lambda = g0.Lambda + dt * (
            0.5 * gterms0["lambda_l2"]
            + 0.5 * gterms_pred["lambda_l2"]
            + gterms0["lambda_l3"]
        )
        # The pinned R0 radial system supplies a parameter-free incoming-light
        # characteristic reconstruction for Aa at the finite outer worldtube.
        # Apply it only after Lambda is current, as in the reference PIRK/CPBC
        # sequence. The CMC lapse is then re-solved on the conditioned slice.
        validate_species_admissibility(
            metric_slice_from_q(grid, g1), m1.radiation,
            Species.RADIATION, stage="primary-predictor",
        )
        self._apply_outer_boundary_for_state(grid, g1, s1, m1, em1)
        # Resolve the CMC lapse on the full primary predictor, then
        # use that gauge state for the second split evaluation.
        g1.alpha = self._solve_lapse_for_state(
            grid, g1, s1, m1, em1
        )[0]
        g1.beta.fill(0.0)
        g1.B.fill(0.0)
        g1.assert_finite_positive()
        validate_species_admissibility(
            metric_slice_from_q(grid, g1), m1.radiation,
            Species.RADIATION, stage="primary-predictor",
        )

        # Re-evaluate the complete split on the primary-updated predictor.
        stage1 = ProductionState(
            grid=grid, geometry=g1, scalars=s1, matter=m1,
            electromagnetic=em1,
            t=state.t, tau=state.tau, e_folds=state.e_folds, dust_measure=state.dust_measure,
        )
        srhs1, mrhs1, _ = self._rhs(stage1)
        exchange1 = self._dust_exchange
        flux1 = None
        emnew = em0
        if em0 is not None:
            flux1 = self._charged_dust_mass_flux_faces(stage1)
            emnew = em0.advance_trapezoid(dt, flux0, flux1)
        gterms1 = self._geometry_stage_terms(
            grid, g1, s1, m1, em1
        )

        # Final explicit block uses the TRUE-PIRK trapezoidal pairing with the
        # second split evaluation above. CMC supplies alpha after the primary
        # state is formed; it is not an evolved 1+log variable.
        gnew = g0.copy()
        for name in ("a", "b", "X"):
            setattr(
                gnew,
                name,
                getattr(g0, name) + 0.5 * dt * (
                    gterms0["explicit"][name] + gterms1["explicit"][name]
                ),
            )
        gnew.beta.fill(0.0)
        gnew.B.fill(0.0)
        gnew.alpha = g1.alpha.copy()

        snew = ScalarFields(
            *(
                getattr(s0, name) + 0.5 * dt * (
                    getattr(srhs0, name) + getattr(srhs1, name)
                )
                for name in ("S", "PS", "D", "PD", "phi", "Pi")
            )
        )
        mnew_base = tuple(
            ConservedSpecies(
                getattr(m0, name).rest + 0.5 * dt * (
                    mrhs0[name].rest + mrhs1[name].rest
                ),
                getattr(m0, name).energy_t + 0.5 * dt * (
                    mrhs0[name].energy_t + mrhs1[name].energy_t
                ),
                getattr(m0, name).momentum_r + 0.5 * dt * (
                    mrhs0[name].momentum_r + mrhs1[name].momentum_r
                ),
            )
            for name in ("dark_matter", "baryons", "radiation")
        )
        if m0.charged_dust is None:
            mnew_charged = None
        else:
            mnew_charged = ConservedSpecies(
                m0.charged_dust.rest + 0.5 * dt * (
                    mrhs0["charged_dust"].rest + mrhs1["charged_dust"].rest
                ),
                m0.charged_dust.energy_t + 0.5 * dt * (
                    mrhs0["charged_dust"].energy_t + mrhs1["charged_dust"].energy_t
                ),
                m0.charged_dust.momentum_r + 0.5 * dt * (
                    mrhs0["charged_dust"].momentum_r + mrhs1["charged_dust"].momentum_r
                ),
            )
        mnew = V55MatterState(*mnew_base, charged_dust=mnew_charged)

        # Validate the completed radiation state before the final implicit
        # source projection. No variable is clipped or projected on rejection.
        validate_species_admissibility(
            metric_slice_from_q(grid, gnew), mnew.radiation,
            Species.RADIATION, stage="final",
        )

        # Final implicit evaluation is taken on the final explicit state,
        # preserving the archived PIRK partition.
        final_u_old_v = g1.copy()
        # The native CMC explicit RHS contains only a/b/X; the accepted
        # state copy also carries the separately resolved alpha/beta gauge fields.
        _copy_final_cmc_state(final_u_old_v, gnew)

        l2_final = vacuum.primary_l2_rhs(
            _wall.bind(grid, final_u_old_v), final_u_old_v
        )
        gnew.Aa = g0.Aa + 0.5 * dt * (
            gterms0["primary_l2"]["Aa"]
            + l2_final["Aa"]
            + gterms0["primary_l3"]["Aa"]
            + gterms1["primary_l3"]["Aa"]
        )
        gnew.K = g0.K + 0.5 * dt * (
            gterms0["primary_l2"]["K"]
            + l2_final["K"]
            + gterms0["primary_l3"]["K"]
            + gterms1["primary_l3"]["K"]
        )

        final_primary = final_u_old_v.copy()
        final_primary.Aa = gnew.Aa.copy()
        final_primary.K = gnew.K.copy()
        ll2_final = vacuum.lambda_l2_rhs(
            _wall.bind(grid, final_primary), final_primary, lambda_m=LAMBDA_M
        )
        gnew.Lambda = g0.Lambda + 0.5 * dt * (
            gterms0["lambda_l2"]
            + ll2_final
            + gterms0["lambda_l3"]
            + gterms1["lambda_l3"]
        )
        # Apply the same incoming-light reconstruction after Lambda is current
        # on the completed final slice. This replaces the unconstrained finite-
        # radius boundary mode without altering the interior equations.
        self._apply_outer_boundary_for_state(grid, gnew, snew, mnew, emnew)
        # Final stage-aware CMC solve on the completed final A/K/matter slice.
        gnew.alpha = self._solve_lapse_for_state(
            grid, gnew, snew, mnew, emnew
        )[0]
        gnew.beta.fill(0.0)
        gnew.B.fill(0.0)

        candidate = ProductionState(
            grid=grid, geometry=gnew, scalars=snew, matter=mnew,
            electromagnetic=emnew,
            t=state.t + dt, tau=state.tau, e_folds=state.e_folds,
            # Campaign acceptance follows the kernel return. Keep shell events private until then.
            cycle=deepcopy(state.cycle) if state.dust_measure == SHELL else state.cycle,
            history=list(state.history),
            handoffs=list(state.handoffs),
            ln_proper_volume_initial=state.ln_proper_volume_initial, dust_measure=state.dust_measure,
        )

        obs = self.diagnostics(candidate, profiles=False)
        if em0 is not None:
            # Persist source/current witnesses from the exact start and primary
            # predictor operands used by this accepted PIRK step. These are
            # recomputed by the same pure source function on the same stage
            # states; they are not an integrated energy-balance residual.
            if (
                em1 is None or emnew is None
                or m0.charged_dust is None or m1.charged_dust is None
                or mnew.charged_dust is None
            ):
                raise RuntimeError(
                    "radial Maxwell step lost its charged-dust or field state"
                )
            _, _, em_start = em0.lorentz_source(
                grid, g0, metric_slice_from_q(grid, g0), m0.charged_dust
            )
            _, _, em_predictor = em1.lorentz_source(
                grid, g1, metric_slice_from_q(grid, g1), m1.charged_dust
            )
            for stage_name, trace in (
                ("start", em_start), ("predictor", em_predictor)
            ):
                obs[f"em_{stage_name}_stage_current_absmax"] = float(
                    np.max(np.abs(trace["j_e_r"]))
                )
                obs[f"em_{stage_name}_stage_lorentz_energy_source_absmax"] = float(
                    np.max(np.abs(trace["source_energy"]))
                )
                obs[f"em_{stage_name}_stage_lorentz_momentum_source_absmax"] = float(
                    np.max(np.abs(trace["source_momentum_r"]))
                )
                obs[f"em_{stage_name}_stage_electric_field_absmax"] = float(
                    np.max(np.abs(trace["Ehat_r"]))
                )
            obs["em_predictor_stage_stress_energy_density_absmax"] = float(
                np.max(np.abs(em1.stress_projection(grid, g1)["rho"]))
            )
            obs["em_accepted_charge_change_absmax"] = float(
                np.max(np.abs(
                    emnew.enclosed_charge_faces - em0.enclosed_charge_faces
                ))
            )
            obs["em_accepted_gauss_shell_residual_absmax"] = float(
                np.max(np.abs(
                    emnew.gauss_shell_residual(grid, mnew.charged_dust)
                ))
            )
        candidate.e_folds = append_efolds(
            state.e_folds, obs["H_eff"], dt,
            H_eff_start=H_eff_start,
        )
        candidate.tau = integrate_rate_trapezoid(
            state.tau, tau_rate_start, obs["tau_rate"], dt
        )
        # Validate the two shell postings before observing the candidate crossing.
        exchange = None if state.dust_measure == MIDPOINT else step_exchange(dt, exchange0, exchange1)
        # Use the incoming state even on step one, when no history row exists.
        previous_H = H_eff_start
        event = candidate.cycle.observe(
            len(candidate.history), candidate.t, candidate.tau,
            previous_H, obs["H_eff"],
        )

        S_t = float(srhs1.S[0])
        D_t = float(srhs1.D[0])
        hp = handoff_from_ledger(
            candidate.t, candidate.tau, obs,
            float(candidate.scalars.S[0]), S_t,
            float(candidate.scalars.D[0]), D_t,
        )

        obs = {
            key: value for key, value in obs.items()
            if key not in (
                "total_rho", "total_pr", "total_pt", "total_j",
                "areal_radius", "chi", "misner_sharp"
            )
        }
        obs["t"] = candidate.t
        obs["tau"] = candidate.tau
        # diagnostics(candidate) was evaluated before the accumulated value
        # was advanced; persist the value belonging to this accepted endpoint.
        obs["e_folds"] = candidate.e_folds
        # Expose the CMC start-stage refresh separately from the lapse rate
        # actually attached to the accepted left endpoint and used in tau's
        # endpoint quadrature. A difference is a gauge-solve witness, not hidden.
        obs["tau_rate_start_accepted"] = tau_rate_start
        obs["tau_rate_start_refreshed"] = tau_rate_start_refreshed
        obs["tau_rate_start_refresh_delta"] = (
            tau_rate_start_refreshed - tau_rate_start
        )
        obs["cycle_event"] = event.kind if event else None
        if exchange is not None:
            obs["dust_exchange"] = exchange
        candidate.history.append(obs)
        candidate.handoffs.append(hp)
        return candidate

    def diagnostics(self, state: ProductionState, *, profiles: bool = False) -> dict:
        return self._diagnostics_core(state, profiles=profiles)

    def _diagnostics_core(self, state: ProductionState, *, profiles: bool,
                          scored_endpoint=None, diagnostic_geometry=None) -> dict:
        if (scored_endpoint is None) != (diagnostic_geometry is None):
            raise ValueError("endpoint diagnostic rate and counter must travel together")
        if scored_endpoint is not None:
            from .structured_production_acceptance import _EndpointDiagnosticToken
            if type(scored_endpoint) is not _EndpointDiagnosticToken:
                raise ValueError("unverified endpoint diagnostics token")
            scored_endpoint.check(state)

        def geometry_call(name, fn, *args, **kwargs):
            if diagnostic_geometry is not None:
                diagnostic_geometry(name)
            return fn(*args, **kwargs)
        # On the lattice wall the operators are bound to the evaluated slice; the open edge's grid is unchanged.
        grid = _wall.bind(state.grid, state.geometry)
        geom = state.geometry

        _, vacuum, moving = adapter.vendor_modules()
        metric = metric_slice_from_q(grid, geom)
        electromagnetic_projection = self._electromagnetic_projection(
            grid, geom, state.electromagnetic
        )
        if electromagnetic_projection is None:
            total = assemble_total_stress_energy(
                grid, geom, state.scalars, state.matter
            )
        else:
            total = assemble_total_stress_energy(
                grid, geom, state.scalars, state.matter,
                electromagnetic_projection=electromagnetic_projection,
            )
        raw = geometry_call("constraints", vacuum.constraints, grid, geom)

        H = raw["hamiltonian"] - 16.0 * math.pi * total.rho
        M = raw["momentum"] - 8.0 * math.pi * total.j

        r = np.asarray(grid.centers)
        R = r * np.sqrt(geom.b) / geom.X
        Rr = areal_radius_derivative(grid, geom)
        Ktheta = geom.K / 3.0 - geom.Aa / 2.0
        normal_dR = -R * Ktheta
        chi = trapping_indicator_from_areal_radius(
            Rr,
            normal_dR,
            geom.X**2 / geom.a,
        )
        mass = misner_sharp_mass_from_chi(R, chi)

        explicit = geometry_call("explicit", moving.moving_puncture_explicit_rhs, grid, geom)
        Rdot = R * (
            0.5 * explicit["b"] / geom.b
            - explicit["X"] / geom.X
        )

        # Turnaround diagnostic: expose the CMC projection and radial lapse
        # response on the same slice. Diagnostic only; no evolution change.
        from .cmc_gauge import _proper_volume_weights, target_kdot
        if scored_endpoint is not None:
            cmc_kdot = scored_endpoint.kdot
        elif _wall.is_lattice_wall(grid):
            # The wall's K-dot (W4): from the grid's clock, not from the projected K RHS.
            cmc_kdot = _wall.solve_wall_lapse(
                grid, geom, state.scalars, state.matter
            )[1]
        elif electromagnetic_projection is None:
            cmc_kdot = target_kdot(
                grid, geom, state.scalars, state.matter
            )
        else:
            cmc_kdot = target_kdot(
                grid, geom, state.scalars, state.matter,
                electromagnetic_projection=electromagnetic_projection,
            )
        _w, _W = _proper_volume_weights(grid, geom)
        _rho_dm = np.asarray(dm_density(metric, state.matter), dtype=float)
        _den = float(np.sum(_w * _rho_dm))
        fluids_clock_rate = (float(np.sum(_w * geom.alpha * _rho_dm)) / _den) if _den > 0.0 else float("nan")
        # GEAR G-1 cell volume readout (additive; H_eff and e_folds unchanged).
        lapse_mean_proper = proper_volume_mean_lapse(_w, geom.alpha)
        ln_proper_volume = float(np.log(_W))
        alpha_r = grid.cell_derivative_fourth(geom.alpha, parity=1)
        i_alpha = int(np.argmax(np.abs(alpha_r)))

        # Radiation worldtube audit: expose the actual outer characteristic
        # state and compare the physical outer-face flux to the HLL flux on the
        # last interior face. Diagnostic only; the evolution closure is
        # unchanged.
        rad_metrics = _metric_arrays(metric)
        rad_prim = matter_primitives(
            rad_metrics, state.matter.radiation, Species.RADIATION
        )
        q_rad = rad_prim[-1]
        vhat_rad = math.sqrt(rad_metrics[-1].gamma_rr) * q_rad.v_r
        cs_rad = 1.0 / math.sqrt(3.0)
        s_minus_rad = (
            geom.alpha[-1] * (vhat_rad - cs_rad)
            / (1.0 - vhat_rad * cs_rad)
            - geom.beta[-1]
        )
        s_plus_rad = (
            geom.alpha[-1] * (vhat_rad + cs_rad)
            / (1.0 + vhat_rad * cs_rad)
            - geom.beta[-1]
        )
        rad_outer_flux = _valencia_flux(rad_metrics[-1], q_rad)
        m0_rad, m1_rad = rad_metrics[-2], rad_metrics[-1]
        mf_rad = SphericalMetric(
            alpha=0.5 * (m0_rad.alpha + m1_rad.alpha),
            beta=0.5 * (m0_rad.beta + m1_rad.beta),
            gamma_rr=0.5 * (m0_rad.gamma_rr + m1_rad.gamma_rr),
            gamma_rr_inv=0.5 * (
                m0_rad.gamma_rr_inv + m1_rad.gamma_rr_inv
            ),
            gamma_thth=0.5 * (
                m0_rad.gamma_thth + m1_rad.gamma_thth
            ),
            gamma_thth_inv=0.5 * (
                m0_rad.gamma_thth_inv + m1_rad.gamma_thth_inv
            ),
            sqrt_gamma=0.5 * (
                m0_rad.sqrt_gamma + m1_rad.sqrt_gamma
            ),
        )
        ql_rad = _reconstructed_primitive(
            rad_prim, grid.n - 2, "right", mf_rad.gamma_rr
        )
        qr_rad = _reconstructed_primitive(
            rad_prim, grid.n - 1, "left", mf_rad.gamma_rr
        )
        rad_inner_flux = _hll_flux(
            mf_rad, ql_rad, qr_rad, Species.RADIATION
        )
        if _wall.is_lattice_wall(grid):
            # On the wall the last two faces carry the wall's fluxes (W2), not the open edge's outflow.
            wall_faces = _wall.wall_face_fluxes(
                metric, state.matter.radiation, Species.RADIATION,
                np.zeros((grid.n + 1, 3)),
            )
            rad_inner_flux, rad_outer_flux = wall_faces[-2], wall_faces[-1]
        # One more interior face lets us distinguish a boundary closure
        # contribution from a genuine outgoing pulse entering the last cell.
        m2_rad, m3_rad = rad_metrics[-3], rad_metrics[-2]
        mf2_rad = SphericalMetric(
            alpha=0.5 * (m2_rad.alpha + m3_rad.alpha),
            beta=0.5 * (m2_rad.beta + m3_rad.beta),
            gamma_rr=0.5 * (m2_rad.gamma_rr + m3_rad.gamma_rr),
            gamma_rr_inv=0.5 * (m2_rad.gamma_rr_inv + m3_rad.gamma_rr_inv),
            gamma_thth=0.5 * (m2_rad.gamma_thth + m3_rad.gamma_thth),
            gamma_thth_inv=0.5 * (m2_rad.gamma_thth_inv + m3_rad.gamma_thth_inv),
            sqrt_gamma=0.5 * (m2_rad.sqrt_gamma + m3_rad.sqrt_gamma),
        )
        ql2_rad = _reconstructed_primitive(
            rad_prim, grid.n - 3, "right", mf2_rad.gamma_rr
        )
        qr2_rad = _reconstructed_primitive(
            rad_prim, grid.n - 2, "left", mf2_rad.gamma_rr
        )
        rad_penultimate_flux = _hll_flux(
            mf2_rad, ql2_rad, qr2_rad, Species.RADIATION
        )
        dr_rad = float(grid.dr)
        rad_outer_div_E = -(
            float(rad_outer_flux[1]) - float(rad_inner_flux[1])
        ) / dr_rad
        rad_outer_div_S = -(
            float(rad_outer_flux[2]) - float(rad_inner_flux[2])
        ) / dr_rad
        rad_penultimate_div_E = -(
            float(rad_inner_flux[1]) - float(rad_penultimate_flux[1])
        ) / dr_rad
        rad_penultimate_div_S = -(
            float(rad_inner_flux[2]) - float(rad_penultimate_flux[2])
        ) / dr_rad
        rad_md = geometry_metric_derivatives(
            metric,
            lambda values, parity: grid.cell_derivative_fourth(values, parity=parity),
        )
        rad_outer_source_E, rad_outer_source_S = _valencia_source(
            rad_metrics[-1], q_rad, float(geom.K[-1]), float(geom.Aa[-1]),
            float(rad_md.radial["alpha"][-1]),
            float(rad_md.radial["beta"][-1]),
            float(rad_md.radial["rr"][-1]),
            float(rad_md.radial["thth"][-1]),
        )
        rad_penultimate_source_E, rad_penultimate_source_S = _valencia_source(
            rad_metrics[-2], rad_prim[-2], float(geom.K[-2]), float(geom.Aa[-2]),
            float(rad_md.radial["alpha"][-2]),
            float(rad_md.radial["beta"][-2]),
            float(rad_md.radial["rr"][-2]),
            float(rad_md.radial["thth"][-2]),
        )
        # Dust worldtube audit: compare outer-cell transport divergence with
        # the geometric metric source. Dark matter additionally has the archived
        # scalar exchange term, which is intentionally kept separate here.
        dust_audits = {}
        for label, species, field in (
            ("dark_matter", Species.DARK_MATTER, state.matter.dark_matter),
            ("baryons", Species.BARYON, state.matter.baryons),
        ):
            prim = matter_primitives(rad_metrics, field, species)
            q_outer = prim[-1]
            outer_flux = _valencia_flux(rad_metrics[-1], q_outer)
            ql_d = _reconstructed_primitive(
                prim, grid.n - 2, "right", mf_rad.gamma_rr
            )
            qr_d = _reconstructed_primitive(
                prim, grid.n - 1, "left", mf_rad.gamma_rr
            )
            inner_flux = _hll_flux(
                mf_rad, ql_d, qr_d, species
            )
            if _wall.is_lattice_wall(grid):
                wall_faces = _wall.wall_face_fluxes(
                    metric, field, species, np.zeros((grid.n + 1, 3))
                )
                inner_flux, outer_flux = wall_faces[-2], wall_faces[-1]
            div_d = -(
                float(outer_flux[1]) - float(inner_flux[1])
            ) / dr_rad, -(
                float(outer_flux[2]) - float(inner_flux[2])
            ) / dr_rad
            geom_src = _valencia_source(
                rad_metrics[-1], q_outer, float(geom.K[-1]), float(geom.Aa[-1]),
                float(rad_md.radial["alpha"][-1]),
                float(rad_md.radial["beta"][-1]),
                float(rad_md.radial["rr"][-1]),
                float(rad_md.radial["thth"][-1]),
            )
            dust_audits[label] = {
                "div_E": div_d[0],
                "div_S": div_d[1],
                "geom_source_E": float(geom_src[0]),
                "geom_source_S": float(geom_src[1]),
                "transport_to_geom_source_E": abs(div_d[0]) / max(abs(float(geom_src[0])), 1.0e-300),
                "transport_to_geom_source_S": abs(div_d[1]) / max(abs(float(geom_src[1])), 1.0e-300),
                "vhat": math.sqrt(rad_metrics[-1].gamma_rr) * q_outer.v_r,
            }

        # COSMOS scalar characteristics at the same worldtube.
        # With the evolved equations, W_in = Pi + c*phi_r has speed
        # -beta-alpha*c, while W_out = Pi - c*phi_r has speed
        # -beta+alpha*c. Diagnostic only; no boundary condition is changed.
        phi_r = grid.cell_derivative_fourth(state.scalars.phi, parity=1)
        phi_char_in = state.scalars.Pi[-1] + math.sqrt(rad_metrics[-1].gamma_rr_inv) * phi_r[-1]
        phi_char_out = state.scalars.Pi[-1] - math.sqrt(rad_metrics[-1].gamma_rr_inv) * phi_r[-1]
        phi_speed_in = -rad_metrics[-1].beta - rad_metrics[-1].alpha * math.sqrt(rad_metrics[-1].gamma_rr_inv)
        phi_speed_out = -rad_metrics[-1].beta + rad_metrics[-1].alpha * math.sqrt(rad_metrics[-1].gamma_rr_inv)
        flux_e_scale = max(
            abs(float(rad_inner_flux[1])),
            abs(float(rad_outer_flux[1])),
            1.0e-300,
        )
        flux_s_scale = max(
            abs(float(rad_inner_flux[2])),
            abs(float(rad_outer_flux[2])),
            1.0e-300,
        )
        rad_E_outer = (
            state.matter.radiation.energy_t[-1]
            / rad_metrics[-1].sqrt_gamma
        )
        rad_S_outer = (
            state.matter.radiation.momentum_r[-1]
            / rad_metrics[-1].sqrt_gamma
        )
        rad_Sabs_outer = math.sqrt(
            max(
                rad_metrics[-1].gamma_rr_inv * rad_S_outer * rad_S_outer,
                0.0,
            )
        )
        rad_ratio_outer = rad_Sabs_outer / max(abs(rad_E_outer), 1.0e-300)

        # CMC boundary audit: evaluate the elliptic equation on the solved
        # lapse through the last interior cell. Diagnostic only; no evolution
        # quantity or boundary condition is changed here.
        inv_cmc = geom.X**2 / geom.a
        a_r_cmc = grid.cell_derivative_fourth(geom.a, parity=1)
        b_r_cmc = grid.cell_derivative_fourth(geom.b, parity=1)
        X_r_cmc = grid.cell_derivative_fourth(geom.X, parity=1)
        alpha_rr_cmc = grid.cell_second_derivative_fourth(geom.alpha, parity=1)
        c_cmc = (
            -0.5 * a_r_cmc / geom.a
            + b_r_cmc / geom.b
            - X_r_cmc / geom.X
            + 2.0 / r
        )
        Q_cmc = (
            1.5 * geom.Aa * geom.Aa
            + geom.K * geom.K / 3.0
            + 4.0 * math.pi * (
                total.rho + total.pr + 2.0 * total.pt
            )
        )
        cmc_residual = (
            alpha_rr_cmc
            + c_cmc * alpha_r
            - (Q_cmc / inv_cmc) * geom.alpha
            + cmc_kdot / inv_cmc
        )
        outer_cmc = r >= 0.8 * grid.r_max
        cmc_last_interior = grid.n - 2

        # Geometry-collapse witness.  This is diagnostic only: it does not
        # modify any evolved variable.  In a unit-determinant conformal
        # metric, a*b^2=1 and therefore da/a + 2 db/b must vanish.
        det = geom.a * geom.b**2
        conformal_trace_rhs = (
            explicit["a"] / geom.a
            + 2.0 * explicit["b"] / geom.b
        )

        # Split the primary curvature source into the pinned vacuum operator
        # and the local total stress-energy contribution.  This exposes whether
        # the first departure is already present in vacuum geometry or enters
        # through the matter projection, without introducing a new source.
        vacuum_l3 = geometry_call("primary_l3", vacuum.primary_l3_rhs, grid, geom)
        vacuum_l2 = geometry_call("primary_l2", vacuum.primary_l2_rhs, grid, geom)
        if electromagnetic_projection is None:
            matter_l3_actual = geometry_call("matter_l3", adapter.primary_l3_with_matter,
                grid, geom, state.scalars, state.matter
            )
        else:
            matter_l3_actual = geometry_call("matter_l3", adapter.primary_l3_with_matter,
                grid, geom, state.scalars, state.matter,
                electromagnetic_projection=electromagnetic_projection,
            )
        matter_l3 = {
            key: np.asarray(matter_l3_actual[key]) - np.asarray(vacuum_l3[key])
            for key in ("Aa", "K")
        }

        surface = int(np.argmin(np.abs(r - 10.0)))
        i_sigma = surface
        outer = r >= 0.8 * grid.r_max
        coordinate_energy_flux = 4.0 * math.pi * R[surface]**2 * (
            geom.alpha[surface] * (geom.X[surface]**2 / geom.a[surface])
            * total.j[surface]
            - geom.beta[surface] * total.rho[surface]
        )
        flux_T = 4.0 * math.pi * R[surface]**2 * (
            -geom.alpha[surface] * (geom.X[surface]**2 / geom.a[surface])
            * total.j[surface] * Rr[surface]
        )
        work_pR = -4.0 * math.pi * R[surface]**2 * (
            total.pr[surface] * Rdot[surface]
        )
        # Shift part of dM/dt at fixed coordinate r (zero in the beta = 0 CMC branch); the
        # Misner-Sharp balance is d_t M|_r = flux_T + work_pR + flux_shift for any shift.
        flux_shift = float(misner_sharp_shift_flux(
            R[surface], Rr[surface], Rdot[surface], geom.alpha[surface],
            geom.beta[surface], total.rho[surface], total.pr[surface],
            total.j[surface],
        ))

        # Spatial witnesses for the first runaway source. Diagnostic only:
        # record where the vacuum and explicit geometry RHS are largest and
        # expose the local slice state there so the next run can distinguish
        # a boundary, center, or interior operator failure.
        constraint_exclusion_radius = CONSTRAINT_INNER_EXCLUSION_RADIUS
        exterior_mask = r >= constraint_exclusion_radius
        inner_mask = r < constraint_exclusion_radius
        exterior_coverage = bool(np.any(exterior_mask))
        inner_coverage = bool(np.any(inner_mask))
        # A diagnostic mask must not abort evolution merely because a valid
        # configured domain does not sample both sides of r=5. When one region
        # is absent, use the full-domain witness for the legacy scalar fields
        # and explicitly record that the fixed-radius norm is unavailable.
        exterior_witness_mask = exterior_mask if exterior_coverage else None
        inner_witness_mask = inner_mask if inner_coverage else None

        def _witness(arr, mask=None):
            return _peak_witness(arr, r, mask=mask)

        i_vAa, r_vAa, v_vAa = _witness(vacuum_l3["Aa"])
        i_vK, r_vK, v_vK = _witness(vacuum_l3["K"])
        i_l2Aa, r_l2Aa, v_l2Aa = _witness(vacuum_l2["Aa"])
        i_l2K, r_l2K, v_l2K = _witness(vacuum_l2["K"])
        i_ea, r_ea, v_ea = _witness(explicit["a"] / geom.a)
        i_eb, r_eb, v_eb = _witness(explicit["b"] / geom.b)

        # The comparable exterior norm uses the same physical cutoff at every
        # resolution. Separate inner and full-domain witnesses keep central
        # regularity errors visible rather than hiding them in a resolution-
        # dependent number of excluded cells.
        i_conn, r_conn, v_conn = _witness(raw["connection"], exterior_witness_mask)
        i_conn_full, r_conn_full, v_conn_full = _witness(raw["connection"])
        i_conn_inner, r_conn_inner, v_conn_inner = _witness(
            raw["connection"], inner_witness_mask
        )
        i_H, r_H, v_H = _witness(H, exterior_witness_mask)
        i_H_full, r_H_full, v_H_full = _witness(H)
        i_H_inner, r_H_inner, v_H_inner = _witness(H, inner_witness_mask)
        i_M, r_M, v_M = _witness(M, exterior_witness_mask)
        i_M_full, r_M_full, v_M_full = _witness(M)
        i_M_inner, r_M_inner, v_M_inner = _witness(M, inner_witness_mask)

        roots = []
        sign_change = chi[:-1] * chi[1:] <= 0.0
        for i in np.where(sign_change)[0]:
            if chi[i] != chi[i + 1]:
                roots.append(
                    float(
                        r[i] - chi[i] * (r[i + 1] - r[i])
                        / (chi[i + 1] - chi[i])
                    )
                )

        out = {
            # H_eff is the LOCAL rate (lapse one); H_cell is the cell's volume rate.
            "H_eff": effective_hubble(geom, grid.volumes),
            "e_folds": float(state.e_folds),
            "lapse_mean_proper": lapse_mean_proper,
            "H_cell": cell_hubble(effective_hubble(geom, grid.volumes), lapse_mean_proper),
            "ln_proper_volume": ln_proper_volume,
            "tau_rate": float(geom.alpha[0]),
            "R_sigma": float(R[surface]),
            "M_MS": float(mass[surface]),
            "chi_sigma": float(chi[surface]),
            "trapping_min": float(np.min(chi)),
            "trapped_roots": roots,
            "coordinate_energy_flux": float(coordinate_energy_flux),
            "flux_T": float(flux_T),
            "work_pR": float(work_pR),
            "flux_shift": flux_shift,
            "rho_outer": float(np.mean(total.rho[outer])),
            "p_outer": float(np.mean(total.pr[outer])),
            "j_outer": float(np.mean(total.j[outer])),
            "rho_total_max": float(np.max(total.rho)),
            # Comparable exterior norms use r >= constraint_exclusion_radius;
            # inner and full-domain peaks are reported separately.
            "constraint_exclusion_radius": float(constraint_exclusion_radius),
            "constraint_exterior_coverage_available": exterior_coverage,
            "constraint_inner_coverage_available": inner_coverage,
            "constraint_exterior_norm_region": (
                "r_ge_cutoff" if exterior_coverage
                else "full_domain_fallback_no_r_ge_cutoff"
            ),
            "constraint_inner_norm_region": (
                "r_lt_cutoff" if inner_coverage
                else "full_domain_fallback_no_r_lt_cutoff"
            ),
            "hamiltonian_max": float(abs(v_H)),
            "hamiltonian_max_r": r_H,
            "hamiltonian_at_max": v_H,
            "hamiltonian_inner_absmax": float(abs(v_H_inner)),
            "hamiltonian_inner_max_r": r_H_inner,
            "hamiltonian_inner_at_max": v_H_inner,
            "hamiltonian_full_absmax": float(abs(v_H_full)),
            "hamiltonian_full_max_r": r_H_full,
            "hamiltonian_full_at_max": v_H_full,
            "momentum_max": float(abs(v_M)),
            "momentum_max_r": r_M,
            "momentum_at_max": v_M,
            "momentum_inner_absmax": float(abs(v_M_inner)),
            "momentum_inner_max_r": r_M_inner,
            "momentum_inner_at_max": v_M_inner,
            "momentum_full_absmax": float(abs(v_M_full)),
            "momentum_full_max_r": r_M_full,
            "momentum_full_at_max": v_M_full,
            "connection_max": float(abs(v_conn)),
            "connection_max_r": r_conn,
            "connection_at_max": v_conn,
            "connection_inner_absmax": float(abs(v_conn_inner)),
            "connection_inner_max_r": r_conn_inner,
            "connection_inner_at_max": v_conn_inner,
            "connection_full_absmax": float(abs(v_conn_full)),
            "connection_full_max_r": r_conn_full,
            "connection_full_at_max": v_conn_full,
            "determinant_min": float(np.min(det)),
            "determinant_constraint_max": float(
                np.max(np.abs(det - 1.0))
            ),
            "conformal_trace_rhs_max": float(np.max(np.abs(conformal_trace_rhs))),
            "explicit_da_over_a_max": float(np.max(np.abs(explicit["a"] / geom.a))),
            "explicit_db_over_b_max": float(np.max(np.abs(explicit["b"] / geom.b))),
            "vacuum_l3_Aa_max": float(np.max(np.abs(vacuum_l3["Aa"]))),
            "matter_l3_Aa_max": float(np.max(np.abs(matter_l3["Aa"]))),
            "vacuum_l3_K_max": float(np.max(np.abs(vacuum_l3["K"]))),
            "matter_l3_K_max": float(np.max(np.abs(matter_l3["K"]))),
            "lapse_min": float(np.min(geom.alpha)),
            "lapse_max": float(np.max(geom.alpha)),
            "Rdot_sigma": float(Rdot[surface]),
            "cmc_kdot": float(cmc_kdot),
            # The fluids' clock (the cosmos lane's t: proper time of its own fluids, rest-mass weighted; dust clock of
            # PR #481): d tau_fluids / dt = <alpha rho_dm> / <rho_dm> over proper volume. Physical results compared
            # with the cosmos lane are read on this clock, not per tick of the run's label (on the wall, clock "i" is
            # the wall shell's proper time; in a pocket cell the two differ by the pocket's inner redshift).
            "fluids_clock_rate": float(fluids_clock_rate),
            "label_clock_alpha_outer": float(geom.alpha[-1]),
            "cmc_residual_outer_max": float(
                np.max(np.abs(cmc_residual[outer_cmc & (np.arange(grid.n) < grid.n - 1)]))
            ),
            "cmc_residual_last_interior": float(cmc_residual[cmc_last_interior]),
            "cmc_residual_penultimate_interior": float(cmc_residual[max(1, grid.n - 3)]),
            "cmc_boundary_alpha": float(geom.alpha[-1]),
            "cmc_boundary_alpha_prev": float(geom.alpha[-2]),
            "cmc_boundary_alpha_drop_per_dr": float(
                (geom.alpha[-1] - geom.alpha[-2]) / grid.dr
            ),
            "cmc_boundary_alpha_r": float(alpha_r[-1]),
            "alpha_r_max": float(np.max(np.abs(alpha_r))),
            "alpha_r_max_r": float(r[i_alpha]),
            "alpha_r_sigma": float(alpha_r[i_sigma]),
            "alpha_sigma": float(geom.alpha[i_sigma]),
            "radiation_outer_ratio": float(rad_ratio_outer),
            "radiation_outer_vhat": float(vhat_rad),
            "radiation_outer_s_minus": float(s_minus_rad),
            "radiation_outer_s_plus": float(s_plus_rad),
            "radiation_outer_all_outgoing": float(s_minus_rad >= 0.0),
            "radiation_boundary_energy_flux": float(rad_outer_flux[1]),
            "radiation_inner_face_energy_flux": float(rad_inner_flux[1]),
            "radiation_boundary_momentum_flux": float(rad_outer_flux[2]),
            "radiation_inner_face_momentum_flux": float(rad_inner_flux[2]),
            # Not applicable on the lattice wall: its face flux is exactly zero (W2), so the relative mismatch against
            # the inner face would read 1.0 by construction. Reported as None there, with the flag below.
            "radiation_boundary_flux_mismatch_applicable": not _wall.is_lattice_wall(grid),
            "radiation_boundary_energy_flux_rel_mismatch": (None if _wall.is_lattice_wall(grid) else float(
                abs(float(rad_outer_flux[1] - rad_inner_flux[1]))
                / flux_e_scale
            )),
            "radiation_boundary_momentum_flux_rel_mismatch": (None if _wall.is_lattice_wall(grid) else float(
                abs(float(rad_outer_flux[2] - rad_inner_flux[2]))
                / flux_s_scale
            )),
            "radiation_outer_div_E": float(rad_outer_div_E),
            "radiation_outer_div_S": float(rad_outer_div_S),
            "radiation_penultimate_div_E": float(rad_penultimate_div_E),
            "radiation_penultimate_div_S": float(rad_penultimate_div_S),
            "radiation_outer_source_E": float(rad_outer_source_E),
            "radiation_outer_source_S": float(rad_outer_source_S),
            "radiation_penultimate_source_E": float(rad_penultimate_source_E),
            "radiation_penultimate_source_S": float(rad_penultimate_source_S),
            "radiation_outer_transport_to_source_E": float(
                abs(rad_outer_div_E) / max(abs(rad_outer_source_E), 1.0e-300)
            ),
            "radiation_outer_transport_to_source_S": float(
                abs(rad_outer_div_S) / max(abs(rad_outer_source_S), 1.0e-300)
            ),
            "cosmos_phi_outer_char_in": float(phi_char_in),
            "cosmos_phi_outer_char_out": float(phi_char_out),
            "cosmos_phi_outer_speed_in": float(phi_speed_in),
            "cosmos_phi_outer_speed_out": float(phi_speed_out),
            "cosmos_phi_outer_incoming": float(phi_speed_in < 0.0),
            "cosmos_phi_outer_outgoing": float(phi_speed_out > 0.0),
            "cosmos_phi_outer_abs_out_in_ratio": float(
                abs(phi_char_out) / max(abs(phi_char_in), 1.0e-300)
            ),
            "dark_matter_outer_div_E": float(dust_audits["dark_matter"]["div_E"]),
            "dark_matter_outer_div_S": float(dust_audits["dark_matter"]["div_S"]),
            "dark_matter_outer_geom_source_E": float(dust_audits["dark_matter"]["geom_source_E"]),
            "dark_matter_outer_geom_source_S": float(dust_audits["dark_matter"]["geom_source_S"]),
            "dark_matter_outer_transport_to_geom_source_E": float(dust_audits["dark_matter"]["transport_to_geom_source_E"]),
            "dark_matter_outer_transport_to_geom_source_S": float(dust_audits["dark_matter"]["transport_to_geom_source_S"]),
            "dark_matter_outer_vhat": float(dust_audits["dark_matter"]["vhat"]),
            "baryons_outer_div_E": float(dust_audits["baryons"]["div_E"]),
            "baryons_outer_div_S": float(dust_audits["baryons"]["div_S"]),
            "baryons_outer_geom_source_E": float(dust_audits["baryons"]["geom_source_E"]),
            "baryons_outer_geom_source_S": float(dust_audits["baryons"]["geom_source_S"]),
            "baryons_outer_transport_to_geom_source_E": float(dust_audits["baryons"]["transport_to_geom_source_E"]),
            "baryons_outer_transport_to_geom_source_S": float(dust_audits["baryons"]["transport_to_geom_source_S"]),
            "baryons_outer_vhat": float(dust_audits["baryons"]["vhat"]),
            "K_sigma": float(geom.K[i_sigma]),
            "Aa_sigma": float(geom.Aa[i_sigma]),
            "phi_outer": float(np.mean(state.scalars.phi[outer])),
            "Pi_outer": float(np.mean(state.scalars.Pi[outer])),
            "vacuum_l3_Aa_max_idx": i_vAa,
            "vacuum_l3_Aa_max_r": r_vAa,
            "vacuum_l3_Aa_at_max": v_vAa,
            "vacuum_l3_Aa_state_a": float(geom.a[i_vAa]),
            "vacuum_l3_Aa_state_b": float(geom.b[i_vAa]),
            "vacuum_l3_Aa_state_X": float(geom.X[i_vAa]),
            "vacuum_l3_Aa_state_Aa": float(geom.Aa[i_vAa]),
            "vacuum_l3_Aa_state_K": float(geom.K[i_vAa]),
            "vacuum_l3_Aa_state_alpha": float(geom.alpha[i_vAa]),
            "vacuum_l3_K_max_idx": i_vK,
            "vacuum_l3_K_max_r": r_vK,
            "vacuum_l3_K_at_max": v_vK,
            "vacuum_l3_K_state_a": float(geom.a[i_vK]),
            "vacuum_l3_K_state_b": float(geom.b[i_vK]),
            "vacuum_l3_K_state_X": float(geom.X[i_vK]),
            "vacuum_l3_K_state_Aa": float(geom.Aa[i_vK]),
            "vacuum_l3_K_state_K": float(geom.K[i_vK]),
            "vacuum_l3_K_state_alpha": float(geom.alpha[i_vK]),
            "vacuum_l2_Aa_max_r": r_l2Aa,
            "vacuum_l2_Aa_at_max": v_l2Aa,
            "vacuum_l2_K_max_r": r_l2K,
            "vacuum_l2_K_at_max": v_l2K,
            "explicit_da_over_a_max_r": r_ea,
            "explicit_da_over_a_at_max": v_ea,
            "explicit_db_over_b_max_r": r_eb,
            "explicit_db_over_b_at_max": v_eb,
        }

        if state.electromagnetic is not None:
            carrier = state.matter.charged_dust
            if carrier is None:
                raise RuntimeError(
                    "radial Maxwell diagnostics require the separate charged-dust state"
                )
            Ehat = state.electromagnetic.electric_field_hat(grid, geom)
            em_sources = state.electromagnetic.lorentz_source(
                grid, geom, metric, carrier
            )[2]
            em_projection = state.electromagnetic.stress_projection(grid, geom)
            gauss_residual = state.electromagnetic.gauss_shell_residual(
                grid, carrier
            )
            out.update({
                "radial_maxwell_enabled": 1.0,
                "em_charge_to_rest_mass": float(
                    state.electromagnetic.charge_to_rest_mass
                ),
                "em_total_enclosed_charge": float(
                    state.electromagnetic.enclosed_charge_faces[-1]
                ),
                "em_electric_field_absmax": float(np.max(np.abs(Ehat))),
                "em_stress_energy_density_absmax": float(
                    np.max(np.abs(em_projection["rho"]))
                ),
                "em_current_absmax": float(
                    np.max(np.abs(em_sources["j_e_r"]))
                ),
                "em_lorentz_energy_source_absmax": float(
                    np.max(np.abs(em_sources["source_energy"]))
                ),
                "em_lorentz_momentum_source_absmax": float(
                    np.max(np.abs(em_sources["source_momentum_r"]))
                ),
                "em_gauss_shell_residual_absmax": float(
                    np.max(np.abs(gauss_residual))
                ),
            })

        if profiles:
            out.update({
                "total_rho": total.rho,
                "total_pr": total.pr,
                "total_pt": total.pt,
                "total_j": total.j,
                "areal_radius": R,
                "chi": chi,
                "misner_sharp": mass,
            })
        if getattr(state, "dust_measure", MIDPOINT) != MIDPOINT:
            out["dust_measure"] = state.dust_measure  # reaches ledgers.json; absent means the earlier measure
        if state.ln_proper_volume_initial is not None:
            # Cell volume e-folds (1/3) ln(V_p/V_p0), read from the slice itself.
            out["volume_efolds"] = volume_efolds(
                ln_proper_volume, state.ln_proper_volume_initial
            )
        return out

    def checkpoint(self, state: ProductionState, path: str | Path) -> None:
        write_checkpoint_npz(state, path)


def write_checkpoint_npz(
    state: ProductionState,
    path: str | Path,
) -> None:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    arrays = {
        "t": np.asarray(state.t),
        "tau": np.asarray(state.tau),
        "e_folds": np.asarray(state.e_folds),
        "r": np.asarray(state.grid.centers),
        "a": state.geometry.a,
        "b": state.geometry.b,
        "X": state.geometry.X,
        "alpha": state.geometry.alpha,
        "beta": state.geometry.beta,
        "Aa": state.geometry.Aa,
        "K": state.geometry.K,
        "Lambda": state.geometry.Lambda,
        "B": state.geometry.B,
        "S": state.scalars.S,
        "PS": state.scalars.PS,
        "D": state.scalars.D,
        "PD": state.scalars.PD,
        "phi": state.scalars.phi,
        "Pi": state.scalars.Pi,
        "dm_rest": state.matter.dark_matter.rest,
        "dm_energy_t": state.matter.dark_matter.energy_t,
        "dm_momentum_r": state.matter.dark_matter.momentum_r,
        "baryon_rest": state.matter.baryons.rest,
        "baryon_energy_t": state.matter.baryons.energy_t,
        "baryon_momentum_r": state.matter.baryons.momentum_r,
        "radiation_rest": state.matter.radiation.rest,
        "radiation_energy_t": state.matter.radiation.energy_t,
        "radiation_momentum_r": state.matter.radiation.momentum_r,
    }
    if state.electromagnetic is not None:
        carrier = state.matter.charged_dust
        if carrier is None:
            raise ValueError(
                "radial Maxwell checkpoint requires the separate charged-dust state"
            )
        em = state.electromagnetic
        metric = metric_slice_from_q(state.grid, state.geometry)
        projection = em.stress_projection(state.grid, state.geometry)
        source = em.lorentz_source(
            state.grid, state.geometry, metric, carrier
        )[2]
        arrays.update({
            "charged_dust_rest": carrier.rest,
            "charged_dust_energy_t": carrier.energy_t,
            "charged_dust_momentum_r": carrier.momentum_r,
            "em_charge_to_rest_mass": np.asarray(em.charge_to_rest_mass),
            "em_enclosed_charge_faces": em.enclosed_charge_faces,
            "em_electric_field_hat": em.electric_field_hat(
                state.grid, state.geometry
            ),
            "em_stress_rho": projection["rho"],
            "em_stress_pr": projection["pr"],
            "em_stress_pt": projection["pt"],
            "em_stress_j": projection["j"],
            "em_gauss_shell_residual": em.gauss_shell_residual(
                state.grid, carrier
            ),
            "em_charge_density": source["rho_e"],
            "em_current_r": source["j_e_r"],
            "em_lorentz_energy_source": source["source_energy"],
            "em_lorentz_momentum_source_r": source["source_momentum_r"],
        })
    atomic_savez_compressed(out, **shell_checkpoint_arrays(arrays, getattr(state, "dust_measure", MIDPOINT)))
