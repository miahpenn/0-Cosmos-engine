# Production kernel provenance

**Source snapshot checked:** [`819ccec8`](https://github.com/miahpenn/0-Cosmos-engine/commit/819ccec8d6825042bdf0857bf3533273ddcfb18f), 2026-12-14. See [engineering status](STATUS.md) for current evidence and the [opt-in index](OPT_IN_INDEX.md) for named modes.

## Who owns what

- **Geometry:** the vendor submodule remains pinned at [`d6052d60`](https://github.com/RonBibb/bb-palatini-unified-r0/commit/d6052d605673ce9d82cdc99b0df79855fa2ea215). It supplies the reference-metric spherical BSSN/PIRK blocks and comparison operators. Its Palatini or complex-scalar matter equations are not used as V5.5 physics. The CMC path uses the bounded native explicit `a/b/X` block; primary/Lambda blocks still go through [the V5.5 adapter](../engine/v55_pirk_adapter.py). This is not a full Native V1 runtime switch.
- **Scalar fields:** [`scalar_system.py`](../engine/scalar_system.py) carries the GEAR-67 coupled S/D potential and GEAR-91 φ coupling, with constants from [`model_constants.py`](../engine/model_constants.py). The ordinary path has the quartic on and the hand floor off. The older uncoupled quadratic/hand-floor case remains a named reference.
- **Transported matter:** [`v55_matter.py`](../engine/v55_matter.py) and [`matter_system.py`](../engine/matter_system.py) carry a single S/D dark-matter fluid with the φ-dependent effective coupling, plus baryonic dust and radiation. The two reported S/D parts are not independently transported populations. Optional radial Maxwell requires a separate charged carrier and remains research-only. See [source units](UNITS_CONVENTION.md) for where the density conversion occurs.
- **Stepping and diagnostics:** [`production_kernel.py`](../engine/production_kernel.py) advances the coupled spatial state. [`run_production.py`](../engine/run_production.py) owns campaign stepping and checkpoint scheduling. The ordinary start uses the lattice wall with clock i; the campaign applies the rate-aware `omega_courant` limit. `H_cell` and local `H_eff` are distinct diagnostics.
- **Homogeneous P3:** [`sd_populations.py`](../engine/sd_populations.py) is an explicitly imported, default-off adapter with no campaign caller. It does not add spatial transport, X2, or any release, return, or cooling transition. P4 transport work is separate.

## What this establishes

The repository has a coupled software path and named, bounded comparison paths. It is **not scientifically admitted for production campaigns**. Long-horizon radiation continuation, centre regularity and constraint propagation, convergence, and fixed-areal-radius conservation still need their own evidence. A green unit test, merged adapter, or short smoke test is not a waiver of these gates.
