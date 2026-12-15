# S/D P4 | Synthetic projection and exchange reference

Additive research files for [base e88d21a8](https://github.com/miahpenn/0-Cosmos-engine/commit/e88d21a819d1119ca078ba58089b695ca18ce76b). No engine dependency or caller registration. Python 3.12.16 and NumPy 2.3.5 were used. The only external research dependency is the unmodified JOIN1 family and its pinned legacy law. Run from the checkout root.

    (cd research/sd_track_a_p4 && sha256sum -c INPUTS.sha256)
    python -B -m unittest -v research.sd_track_a_p4.test_oracle
    python -B -m research.sd_track_a_p4.readback > p4-observed.json

See PREDECLARATION.md for pointwise checks. The first two commands verify the inputs and synthetic controls. The third emits nine named example records for future consumer comparisons. The readback is computed by the oracle, so its agreement with itself is not an independent validation. Source Git IDs in fixtures/source.json identify the interface review base. Only the four referenced research blobs are required and verified at runtime.

## Data contract

* Point holds off-centre γ_rr, γ_θθ, lapse, radial shift, normal scalar derivative Π, radial scalar derivative, u, metric gradients, K and Aₐ. Volume per solid angle is √G H. Shift is distinct from the mass coupling β_D = −0.04. Quantities are Python binary64 scalars. Convert NumPy scalars explicitly at the caller boundary.
* Bin holds species, Eulerian number per proper volume, signed covariant canonical radial momentum, squared angular momentum and optional fixed held action. Omit empty bins. A cold species may have nonzero bulk velocity. No assumption about birth direction is introduced. Supply a qualified family callable for held bins only. The callable is responsible for the legacy J domain.
* project returns sectors and aggregate raw moments. Sr is covariant. Pt is per transverse direction. Fr and Ft are local orthonormal third moments. They are different from the momentum flux. geometry() divides the four Einstein sources by κ exactly once. sources() returns densitized conservative fluxes, separate geometric terms, exchange legs, scalar Π forcing, and isolated K and Aₐ matter rates. These are comparison outputs. Never add the same force to both kinetic characteristics and a second fluid update.
* occupied is a caller declaration of already represented material by species. It catches an explicitly declared collision only. A live caller must enforce cell/domain boundaries and avoid overlapping field and particle ownership. It must preserve bin identity across faces, including separate streams of the same kind.
* face evaluates given left and right traces in one common metric. Each signed rate tuple contains particle count, mass, Eulerian energy and covariant radial momentum per coordinate time and solid angle. shared_face_updates returns opposite signed integral contributions, without division by volume. At a physical boundary keep incoming and outgoing records separately. This does not implement reconstruction, a time update, a boundary condition or a stability criterion.
* centre_partner is for radial ghost parity only. No nonzero angular momentum may reach the origin at finite energy. Point refuses a singular metric. flat_shell checks the analytic cancellation for constant isotropic stress. No central bin averaging, turning-point algorithm or curved-grid regularization has been qualified.

## Original integration sequence (historical)

The reference and readbacks in this directory remain standalone evidence. For the subsequently merged zero-step and bounded transport entry points, see the [current opt-in index](../../docs/OPT_IN_INDEX.md#research-only-models-readers-and-held-work). They do not replace the production dark fluid or activate live coupling.

1. Review only this research folder. Reproduce independent analytic targets before changing an engine file. If a fixture changes, version it and retain its predecessor.
2. In a separately approved zero-step comparison, feed the same raw point and bins to an independent consumer. Compare individual species and signed legs before totals. A/B must separate second moments. C/D must separate third moments despite matched geometry. The two-species control must separate charge at matched stress. A refusal is diagnostic, never a successful projection.
3. For the homogeneous bridge use w/a³, physical magnitude q/a, p_r=q μ and L²=r²q²(1−μ²) at G=a² and H=a²r². Use isotropic quadrature only when isotropy is supplied. Do not turn the directionless P3 bins into a spatial emission law.
4. Retain the current default path. A future authorized caller would replace exactly the designated dark sector in engine/v55_matter.py. Check both ordinary and wall RHS in engine/production_kernel.py, field charge in engine/scalar_system.py, conservative transport in engine/matter_system.py and engine/matter_rhs.py, and the geometry projection in engine/v55_pirk_adapter.py. Check Λ with the caller's actual normalizations. Do not silently alter Native V1 species ordering, checkpoint schemas, vendor controls or historical audits.
5. Before considering transport, qualify angular and radial refinement, actual shared face conservation, centre and boundary treatment, a held-body locality model, and versioned restart preserving directions, J and integrated counts. Demonstrate one owner per energy term for coupled fields and particles. Keep all transitions off. No engine edits, live rates, P3 authorization, CI, release or production admission follow from this package.

## Independent zero-step readbacks

The standalone reference and both independent consumers are included here.
The files in `raw/` are the frozen analytic inputs, not observed oracle outputs.
The Finch package keeps its own byte-identical inputs to preserve its frozen
replay and checksums. For the older, failed consumer pass, see `consumer/first/`.
These are synthetic checks only: no engine caller, time stepping, guard change,
or production activation is tested or enabled by the original research PR.

From the checkout root, in addition to the reference tests above:

    p=research/sd_track_a_p4
    out=$(mktemp -d)
    (cd "$p/raw" && sha256sum -c SHA256SUMS)
    (cd "$p/lumen" && sha256sum -c SHA256SUMS_v2)
    python -I -B "$p/lumen/p4_lumen_checker.py" "$p/raw" \
        "$p/lumen/face_targets_lumen.csv" "$out/lumen.json"
    (cd "$p/consumer" && \
        sha256sum -c RAW.SHA256SUMS && sha256sum -c CODE.SHA256SUMS && \
        sha256sum -c READBACK-v2.SHA256 && sha256sum -c SUPPLEMENT.SHA256SUMS && \
        python -I -B consume.py . > "$out/finch.json" && \
        cmp "$out/finch.json" readback-v2.json && \
        python -I -B compare.py "$out/finch.json" && \
        python -B supplement.py > "$out/supplement.json" && \
        cmp "$out/supplement.json" supplement.json)

Expect 290 Lumen rows (281 checks and nine expected refusals, zero failures);
the readback records the running Python version. Expect 143 Finch comparisons
with no failures and an exact supplement readback. The supplement distinguishes
smooth donor pairs with equal net but different directional flux, rejects a
second κ conversion, and checks the covariant momentum-source convention.

Frozen source package SHA-256 digests:

| Source | SHA-256 |
| --- | --- |
| Aster apply-only reference patch | `5f7545cf3523ecca22e1a6e53c2984a97222278fe976d116612056b1a070180d` |
| Frozen independent analytic inputs ZIP | `bec0ba7e15d87762fc66ec9bc73424c72410a285c3a92b1eed55fdbdfe306456` |
| Lumen independent readback v2 ZIP | `785cd21932e3bc34a7c74cc7be542e6abc17f2cc31eb42363328e31e163c5118` |
| Finch zero-step consumer ZIP | `f4fae20071127644d0250ec55d6c14dc2d11f7177e325b103e3133a7737a8dd9` |
| Finch consumer supplement ZIP | `fddf13737d6ee5fb4ccf846f59bdbb8341a266964c2ff0a1737214ef212c8ed2` |
