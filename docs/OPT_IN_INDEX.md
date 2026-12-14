# Opt-in, opt-out and reference modes

Inventory checked against `main` at [`1b6a456e`](https://github.com/miahpenn/0-Cosmos-engine/commit/1b6a456e023988623d050b249217722056c44820) on 2026-12-14. Start here when a run, fixture, or proposal names a switch. The entry point is the source of truth for the default and input checks. [Engineering status](STATUS.md) and [Issue #135](https://github.com/miahpenn/0-Cosmos-engine/issues/135) track evidence and admission.

**On main** means the code exists. **Wired** means an existing caller can select it. **Research/reference** means it requires a named, separate entry point or fixture. **Held** means no active path is exposed or authorized. A successful test or an available option is not authorization to run it or scientific admission.

This index covers named switches that select a model, boundary, initializer, numerical route, or evidence lane. It does not enumerate ordinary inputs (grid size, duration, or output paths), every optional argument of a private helper, or one-off archive experiments.

## Existing local-kernel and campaign switches

| Switch | Default and selection | Purpose and limits |
| --- | --- | --- |
| Initial structure | [`V55ProductionKernel.initialize`](../engine/production_kernel.py): ordinary default `initial_structure="none"`. Explicit alternatives are `"rescaled_pocket"`, `"inherited_pocket"`, `"hand_floor_reference"` and `"supplied_slice"`. | Background today without placing a pocket is the ordinary start. Pocket/hand-floor/supplied-slice cases are distinct fixtures. Their inputs are checked by [`build_initial_data`](../engine/v55_initial.py); pocket arguments do not silently override the default. |
| Supplied spatial slice | Set `initial_structure="supplied_slice"` and pass a [`SuppliedSlice`](../engine/v55_initial.py). Default: no supplied slice. | Grid-aligned fixture entry, **open edge only**. See the [W1 supplied-slice evidence](../research/w1_supplied_slice_entry/). It does not authorize an evolved or campaign run. |
| Outer edge | `outer_edge=None` uses [`default_edge`](../engine/lattice_wall.py): lattice wall for background and rescaled pocket; open edge for inherited/reference/supplied and EM starts. Set `"open_edge"` or `"lattice_wall"` explicitly where supported. | Selects boundary and, for some pocket fixtures, the initial-data construction as well. Lattice wall rejects EM and supplied slices. The old module-wide `open_edge_reference()` toggle was removed. |
| Wall clock | [`initialize`](../engine/production_kernel.py) and [lattice-wall helpers](../engine/lattice_wall.py): `wall_clock="i"` by default; `"ii"` is the other wall choice. | Clock i fixes wall lapse to 1. Clock ii uses the compatibility rate from the wall source. This selects a wall gauge, not a physical clock for cosmology. |
| Eight-node areal initialization | `eight_node_areal=False` by default. Select `True` on an [open-edge areal start](../engine/v55_initial.py). | Candidate initial-data quadrature. Not a lattice-wall choice or a general change to the live derivative stencil. [Comparison fixtures](../research/eight_node_engine/). |
| Radiation in the local initializer | `include_radiation=True` in [kernel initialization](../engine/production_kernel.py); `False` omits initial radiation. | Local fixture/control switch. The [campaign runner](../engine/run_production.py) explicitly supplies `True`; it does not expose a campaign radiation-off flag. |
| Radial Maxwell / separate charged dust | **Off**. [`CampaignConfig`](../engine/campaign.py) requires **both** `radial_maxwell_charge_to_mass` and `charged_dust_density_profile`. A direct kernel caller supplies `radial_maxwell_charge_to_mass` and `charged_dust_density`. | Wired research-only path with a separate carrier, open edge only. The campaign profile spans `[0, r_max]`. No existing S/D species receives charge by inference. [Capability check](../engine/production_contract.py) is not scientific admission. |
| Rate-aware timestep | [`CampaignConfig.omega_courant`](../engine/campaign.py) defaults to `0.05`. Set `None` for the light-crossing-only timestep. | On by default. Limits the step using the local S/D potential rate; the campaign applies its resolution scaling. Does not set the physical S/D clock or disable radiation checks. |
| Kernel selection | [`run_campaign(kernel=None, config=...)`](../engine/run_production.py) uses `V55ProductionKernel`. A caller may provide a kernel that passes [the capability contract](../engine/production_contract.py). | Explicit dependency injection, not an automatic fallback or a way to select Native V1 or P3. |
| Profile diagnostics | [`V55ProductionKernel.diagnostics(state, profiles=False)`](../engine/production_kernel.py). Set `profiles=True` to include profile arrays. | Output/readout selection, not a source or evolution switch. |

## Homogeneous and historical reference selections

| Switch | Default and selection | Purpose and limits |
| --- | --- | --- |
| P3 resolved S/D populations | **Off** in [`engine.sd_populations.Adapter`](../engine/sd_populations.py). An explicit caller imports it and supplies `enabled=True`, a `SolverSpec` and a specified `held_share` (plus supported fixed `J` when held S is present). | Merged in [#653](https://github.com/miahpenn/0-Cosmos-engine/pull/653). Standalone homogeneous adapter; no campaign caller or package export. Fixed populations keep one owner per term. X2, release, return, cooling and spatial transport stay off. Active checkpoints bind to their creating adapter. |
| Homogeneous moving or fixed matter split | [`CosmosParams.f_D`](../engine/cosmos.py) defaults to `None` (follows φ). `FIXED_SPLIT_REFERENCE_PARAMS` uses the archived fixed split; `IMPORTED_DUST_REFERENCE_PARAMS` chooses `f_D=1`. | Named comparison laws, not P3 populations. Fixed split suppresses the moving-split exchange term; all-imported dust uses the eight-slot reference. |
| Homogeneous sea floor or hand floor | [`CosmosParams.coupled_floor`](../engine/cosmos.py) defaults to `True`. Use `HAND_FLOOR_REFERENCE_PARAMS` for the old hand-floor reference, rather than assuming `False` alone restores it. | Historical comparator; not a production physics recommendation. The floor is owned by the homogeneous scalar potential. |
| Spatial hand-floor and imported-dust references | Ordinary [`scalar_system`](../engine/scalar_system.py) uses the current coupled law. `hand_floor_reference()` and `imported_dust_reference()` are separate context managers. | Temporarily set the scoped historical reference and restore it on exit. They act on module state inside the block, so do not mix reference and ordinary work in concurrent calls. |
| Older drivers and gauge controls | [`local.py`](../engine/local.py), [true-CMC reference](../engine/true_cmc_reference.py), [geodesic reference](../engine/reference_v55_geodesic.py), [PIRK reference](../engine/reference_pirk_unified.py), [zero-star lapse](../engine/zero_star_gauge.py), and [reduced controls](../engine/run_controls.py) are named direct entry points only. | Provenance or controlled comparisons. None is a silent fallback from the production campaign. |

## Separate engine-side research entry points

| Path | How it is selected | Boundary |
| --- | --- | --- |
| Native geometry and CMC | Direct calls to the modules under [`engine/native_geometry/`](../engine/native_geometry/), with versioned observers and comparison tools. | Individual native pieces have their own evidence. There is no global "use Native V1" campaign switch. See the [migration roadmap](NATIVE_MODULE_MIGRATION_ROADMAP_2026-10-16.md) and the exact production caller before assuming a candidate is wired. |
| Native V1 frozen evaluation | [`native_v1_adapter.evaluate_initial`](../engine/native_v1_adapter.py), with the pinned reference and explicit destination. [Frozen replay workflow](../.github/workflows/native-v1-zero-step.yml) verifies the historical runtime. | Zero step; separate from production. Failure to get a matching runner is not a numerical mismatch. Never substitute a different runtime by changing the profile gate. |
| Native V1 step, checkpoint and resume | Explicit calls to [`advance_one`](../engine/native_v1_step.py), [checkpoint save/load](../engine/native_v1_checkpoint.py), or the bounded [`run_fresh` / `resume` research runner](../engine/native_v1_research_runner.py). | Versioned research path. The runner, tick bounds and accepted record are part of the contract. Not the default spatial campaign. |
| Structured cubic-wall candidates | Direct calls to the [same-slice wall APIs](../engine/structured_cubic_wall.py), [explicit predictor](../engine/structured_production_predictor.py), [primary predictor](../engine/structured_production_primary.py), and [endpoint acceptance](../engine/structured_production_acceptance.py). | Candidate interfaces with [sealed stage identity](../engine/structured_stage_identity.py); do not imply a normal production caller, wall solve, or step has been switched over. |
| Nv1K hosted launch routes | [P16 storage workflow](../.github/workflows/nv1k-p16-host.yml) and [paused-only transport preflight](../.github/workflows/nv1k-paused-host.yml) are named manual jobs, not kernel flags. | Exact reviewed head and separate authority are required. A storage or paused preflight does not authorize a guest boot, execution, qualification or production admission. |

## Research-only models, readers and held work

| Path | Entry and limit |
| --- | --- |
| S/D exchange ledgers and X2 emission | [Patch A/B](../research/sd_exchange/README.md) and [fixed-action X2](../research/sd_x2_held/README.md) run in their own research folders. [Track A](../research/sd_track_a/README.md) has explicit `held_fraction` and `enabled`; `x2_clock` must be supplied deliberately for research X2. It is not a P3 switch. The chart clock is a convention, not a clock selection. |
| Bounded JOIN1 family | [JOIN1 table and saved regression](../research/sd_track_a_join1/README.md) preserve the original law through `u=1.02`. The extension is local to `1.02<u≤1.03` and `90.38≤J60≤90.43`. No extrapolation or release follows from leaving the table. |
| S/D field layer and feedback tests | [Separate field-layer suite](../research/sd_field_layer/README.md). Live local fields in its own model, not campaign activation or a qualified sustain/return law. |
| F lapse precision and G-10 wall rate | [F reading](../research/f_reading/README.md) and [G-10 reference](../research/g10_wall_rate/README.md) are separate research evidence. Do not confuse them with the existing production wall-clock choice above. |
| G-11 host clock | [Saved-record reader](../research/g11_host_clock/README.md). Uses aligned volume, phase and proper-time records. It does not select a physical clock or install a solver observer. |
| A0 / Q3a / Q5 | [Host controls](../research/a0_host/README.md), [Q3a runtime and reader evidence](../research/a0_q3a/README.md) and [Q5 readout](../research/a0_q5/README.md). Named checks, not permission to read live captures, release packets, or change admission. |
| P4 directional transport | **Not wired.** An explicit zero-step caller may use [`engine.sd_p4_zero_step.evaluate(...)`](../engine/sd_p4_zero_step.py). `centre_open=False` is the default (interior only); `centre_open=True` admits the centre and outflow-only open edge on the supported uniform grid. Ordinary engine projections keep `p4_zero_step=None`. | Merged in [#657](https://github.com/miahpenn/0-Cosmos-engine/pull/657). Frozen free-S/resolved-D bins only, without overlapping legacy S/D owners. No reflecting lattice wall, held-body transport, particle crossing, stepping, or campaign wiring. |

## What is not a switch

- Scientific admission and the acceptance oracle remain false in [STATUS.md](STATUS.md). These record evidence, not permission to run. A manual campaign workflow, a passing test, or a research option does not change them.
- [`validate_spherical_scope(include_shear=True)`](../engine/matter_evolution.py) refuses local spherical shear. Homogeneous shear is accounted for separately; this is not a local opt-in.
- [Radiation admissibility and step retry](../engine/adaptive_step.py) are guards in the existing path. Lower-level test hooks do not authorize disabling them in a campaign.
- Research observations, saved-data replays, fixtures, and qualifying tests do not enable one another. A production hookup requires its own exact scope, review and authorization.

## Keeping this current

When a PR adds, removes, renames, promotes, or changes the default of a mode, update this index in the same PR. Record the entry point, ordinary default, exact selection, whether an existing caller uses it, and the guard or incompatible combination. For a moved or retired route, leave a short replacement pointer. Keep run evidence and admission decisions in the existing status and task-board records, not in a second status ledger here.
