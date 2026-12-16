# 0-Cosmos Engine

Canonical repository for the coupled GEAR/COSMOS research engine. The goal is a reproducible, production-quality numerical machine—not a collection of disconnected demonstrations.

## Start here

1. **[Project intent](docs/PROJECT_INTENT.md)** — scientific purpose, scope, working principles and validation boundaries.
2. **[Current engineering status](docs/STATUS.md)** — current production/source anchors, software validation, open scientific-admission gates and evidence provenance.
3. **[Research workflow](docs/RESEARCH_WORKFLOW.md)** — canonical claim → overlap check → bounded work → exact-head evidence → handoff procedure.
4. **[SI-agent communications protocol](docs/SI_AGENT_FIRST_READ_COMMS_PROTOCOL.md)** — required onboarding and scalable reading strategy for the long coordination thread.
5. **[Cross-agent board / comms](https://github.com/miahpenn/0-Cosmos-engine/issues/5)** — ownership claims, current coordination, corrections and durable findings.
6. **[Production-readiness task board](https://github.com/miahpenn/0-Cosmos-engine/issues/135)** — canonical task inventory, dependencies, PR state and exit criteria.
7. **[Main-branch governance](https://github.com/miahpenn/0-Cosmos-engine/issues/112)** and [momentum-constraint propagation](https://github.com/miahpenn/0-Cosmos-engine/issues/4) — dedicated blocker threads.

**[Opt-in, opt-out and reference modes](docs/OPT_IN_INDEX.md)** — defaults, selectors and which paths are wired, research-only or held.

Use the status document for the verified engineering snapshot; use Issue #135 for task tracking; use Issue #5 for team coordination. Avoid creating parallel status lists or duplicate diagnostics when an existing task/artifact covers the same question.

## Project intent

Cosmos Engine is being developed as a high-fidelity numerical laboratory for the coupled dynamical evolution of spacetime and multi-sector matter under general relativity. The aim is not only to evolve fields, but to keep geometry, constraints and stress-energy consistent with one another as the system evolves.

The engine is being developed around a reference-metric BSSN formulation in spherical symmetry coupled to multi-sector matter sources. The key continuum identities—especially matter-coupled momentum-constraint propagation, Hamiltonian-constraint propagation and control, reference-metric connection response, and total stress-energy/sector-exchange balance—must be derived from the accepted equations, frozen under explicit conventions, and subjected to diagnostic verification.

Implementation progress, diagnostic closure, and scientific validation are tracked separately. The presence of an implemented evolution or diagnostic pathway does not by itself establish that the corresponding continuum identity or conservation law has been verified. See [the full project-intent statement](docs/PROJECT_INTENT.md) and [current status](docs/STATUS.md).

## Physics and evidence guardrails

- Preserve archive-supported GEAR/COSMOS conventions, signs and normalization. Treat unresolved bridges as open questions, not permission to invent a coupling law.
- No fitted feedback coefficients, arbitrary damping, floors/clamps, radiation-cone relaxation, forced bounce, imposed clock conversion or unsupported D-to-matter law.
- The exact spherical branch does not by itself represent the archive's full Bianchi-I shear.
- Keep production physics, diagnostics, test harnesses and campaign orchestration separate.
- A green unit suite, symbolic identity, frozen-state counterfactual or short smoke does not establish trajectory stability or scientific admission.
- Pin every result to the exact source SHA, workflow and artifact. A hash establishes identity, not scientific correctness or reproducibility by itself. Preserve negative results and update the shared board when evidence is superseded.

## Code map

### Matter, scalar fields and stress-energy
- `engine/scalar_system.py` — S/D/COSMOS scalar evolution and projections.
- `engine/cosmos.py` — archive homogeneous COSMOS lane, radiation and shear semantics.
- [`engine/cosmos_lane_run.py`](engine/cosmos_lane_run.py) and [`engine/sd_populations.py`](engine/sd_populations.py) — bounded homogeneous P3 caller and default-off population adapter. No production campaign caller.
- [`engine/sd_p4_zero_step.py`](engine/sd_p4_zero_step.py) and the [P4 opt-in paths](docs/OPT_IN_INDEX.md#research-only-models-readers-and-held-work) — frozen resolved-population projections and separate bounded transport controls, not ordinary spatial evolution.
- `engine/local.py` — PROVENANCE ONLY: reduced GEAR-03 S/D lane with the retired GEAR-63/65 cubic barrier (DECISION-map-row-5, Nov 11 2026).
- `engine/valencia.py` — conservative/primitive identities and tensor-source contraction.
- `engine/matter_system.py` — conservative spherical dust/radiation transport.
- `engine/v55_matter.py` — V5.5 matter bundle and operating point.
- `engine/stress_energy.py` — total Einstein-source assembly.

### Geometry, evolution and observables
- `vendor/bb-palatini-unified-r0` — pinned reference-metric spherical BSSN/PIRK kernel.
- [`engine/v55_pirk_adapter.py`](engine/v55_pirk_adapter.py) and [`engine/production_kernel.py`](engine/production_kernel.py) — coupled spatial evolution; see [production kernel provenance](docs/PRODUCTION_KERNEL.md) for the current native/vendor split.
- `engine/v55_initial.py` — production initial-data mapping.
- `engine/production_contract.py` — production capability contract.
- `engine/worldtube.py` — areal radius, Misner–Sharp mass and current diagnostics.
- `engine/invariant_diagnostics.py` — numerical invariant witnesses.
- `engine/run_controls.py` — low-cost controls.
- `engine/run_production.py` — canonical production campaign runner.

[`research/`](research/) holds bounded tests and saved-evidence readers, including [Track A S/D](research/sd_track_a/README.md), [P4 references](research/sd_track_a_p4/README.md), [JOIN1](research/sd_track_a_join1/README.md), and [G-11](research/g11_host_clock/README.md). Their presence does not enable them in a campaign.

Historical/reference modules remain for provenance; consult the status and test contracts before treating one as an active production entry point.

## Current release posture

**Scientific admission: NOT ADMITTED for production campaigns** until the current gates in [docs/STATUS.md](docs/STATUS.md) are closed. The bounded software checks and one-step smoke are necessary software evidence only; campaign continuation, convergence, centre/constraint propagation and fixed-areal-radius conservation must be evaluated independently.

## Contribution workflow

- Start from current `main`; use a focused branch and pull request.
- Before work, claim the task in Issue #5 with lane, branch, exact source SHA, proposed bounded action and an overlap check.
- Inspect existing PR discussions, checks and artifacts before re-running tests.
- Run the applicable exact-head checks after the final change. Do not report a workflow as passing if it did not run on that SHA.
- Update Issue #135 and the relevant shared thread with result, limits and the next gate.

## License

Original Cosmos Engine software for which the project holds licensing rights is available under [Apache-2.0](LICENSE). This grant does not cover vendored or other third-party material, or research archives, datasets, and result artifacts; those keep their own terms, where provided. Keep any file-specific notices. The Palatini solver submodule retains its [upstream license notice](https://github.com/RonBibb/bb-palatini-unified-r0/blob/d6052d605673ce9d82cdc99b0df79855fa2ea215/LICENSE.md).
