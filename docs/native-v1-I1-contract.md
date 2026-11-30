# V1-I1 — Engine-owned homogeneous state contract (review candidate)

Baseline: `5623c11c5f477de2502d8bdf98548cc829f2df2e` (PR #614, all five prior CI checks passed).
Frozen checkpoint SHA256 `d83c71a7a4d9b50a65b4682af9f906145370ec35decb4f335afefe991eba446c`.
Static package transfer `b49cb4976911747e72283ff11f876c999587f86e`; unchanged.

## Scope and representation

This is not a V55 ProductionKernel implementation. Do not advertise BSSN/PIRK2/moving gauge capabilities or change default dispatch. V1RunSpec accepts only N=8/16, stride=1/2, radius=1, tick spacing .000125, final tick 8. An accepted-state tick must be a multiple of stride. Time is derived from the integer tick, never repeatedly accumulated. Constructor checks representation, not physical admissibility or authorization. The eventual driver alone must decide acceptance.

| Channel | Shape |
|---|---|
| p, k, ell | 3N+4 |
| J, RV | 3N+5 |
| L0, K, kh, eh, w | scalar |
| legacy geometry incoming | N |
| dark_matter, baryons, radiation | each three raw N-vectors |
| S, P_S, D, P_D, phi, P_phi | six N-vectors |
| actual augmented packed incoming gauge z | 2N+4, last entry exactly 1 |

The legacy geometry incoming field is retained unchanged in the ordered physical snapshot for provenance; rate() replaces it on its internal copy from z and bR. It is **not** the actual gauge. Do not remove it or feed it as z. The state owns immutable float64 backing bytes; the exported kernel input is a detached ordered copy with original scalar values, never a live view. No implicit conversion from float32 or invalid shape, no floors, no coefficient edits. Grid assembly is not accepted state; it must be constructed deterministically by the future adapter from the run spec and checked for shape and resource identity.

## Evidence (local, isolated transferred source; not a full checkout)

Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0, single-thread OPENBLAS and OMP; pytest 9.0.2. Local targeted suite: 11 passed with V1_FROZEN_REPLAY=1; N8/N16 direct vs round-tripped initial records and frozen JSON exactly equal. Mutation isolation and invalid scope/tick/shape/nonfinite/gauge controls pass. Separately read 52 valid frozen formal records (4 initial, 24 start, 24 endpoint) from the verified checkpoint: all physical input digests and packed gauge bytes round-trip exactly, using incoming z for initial/start and outgoing z for accepted endpoints. No midpoint records treated as accepted state. No new evolution or reference integration executed. The tests normally compare direct vs round-trip in the same environment; the dedicated pinned workflow also requests exact archived comparison. Hosted results for this candidate pending.

Local blob pins:
- engine/native_v1_contract.py: Git `10aefd6d18cef35fb1fb06238065829351c87534`, SHA256 `215a9c56d04b12858a2eaf75319ac66c43acbc8f30daac0aeee0997f2316e27f`.
- tests/test_native_v1_contract.py: Git `a6530f16200192977a31f03dfbd0047c562fd12a`, SHA256 `ce266d1917fa2337bbfed63822ba69f9581019a914b74849563f96ef80a1d98d`.

## I2/I3 seam requirements (not implemented)

- Build a research-only explicit engine adapter, not a V55 ProductionKernel. Preserve the frozen package and its resource files A8_certificate.json, basis.json, moments.json. Do not expose inherited diagnostic main/run helpers as engine APIs.
- Initial evaluation uses declared compatible z; its outgoing gauge is diagnostic, not a replacement for initial incoming z. Use original accepted z for both start and midpoint. With F0 and Fm evaluated on the proper physical and gauge slices: xm=x+hF0/2, xp=x+hFm; endpoint incoming gauge=2zm-z, endpoint rate yields zp. Only after endpoint guard and finite-step work ledger pass may the driver commit xp,zp. Midpoint is a transient candidate, not an accepted state.
- Explicit boundary inputs only: geometry boundary g=0 and scalar flux alpha(Y)*Y*J(Y)*sqrt(s2(Y))*(P_bg(t)-P_interior(Y)), on the same pre-solved lapse and original incoming z. Reject implicit scalar_boundary=None fallback. Ensure same-incoming pre-solve/rate outgoing gauge equality and immutability. Do not duplicate a competing guard implementation; preserve original attempt record schema and stop ordering. Reference DOP853 dense solution validation, both original tolerance pairs and 17 scheduled samples, mandatory before a separately authorized run; bind reference identity to run metadata.
- The frozen guard thresholds H/M <=1e-8, physical homogeneous departure <=1e-7, positive lapse, matter branch/cone, finite rates/ledgers remain unchanged. No retries or resets on failure. Record attempted and failed stages, keep accepted state unmodified, do not silently restart or promote a failed candidate.
- I4 restart/checkpoint contract must include spec, accepted tick, all physical bytes, actual accepted z, reference identity, source/environment pins and trace/ledger identity, with atomic persistence and fail-closed readback. No restart claim in I1.
- No general CFL or coupled stability claim, no inhomogeneous input or larger domains, no production or admission changes.

The existing historical Ricci source guard must fail closed on this new engine path until separately reviewed and explicitly authorized by exact blob. Do not extend the prior 18-file authorization or use a wildcard. Draft PR only. A8 unchanged, Stage B held, scientific admission false.

## Amendment — I1 metadata isolation repair (2026-11-28)

The original candidate at `6e15f6740aa83e862032c5ea8559ae5af9c1f8df` was not accepted: read-only backing data did not prevent mutation of persistent ndarray shape, dtype and strides. Its earlier pins and evidence above are historical, not authorization for the repaired source.

The repaired contract stores only private tuples of immutable bytes, with shape/order derived from the frozen run spec and float64 decoding. Each public access constructs fresh read-only array headers (including fresh base headers); kernel_input returns detached arrays and scalars. Explicit reinitialization is rejected. Public constructor signature and physical/gauge layouts are retained. This is ordinary API-level immutability, not a security barrier against deliberate Python object internals manipulation. No checkpoint serialization schema or restart support is added.

Local isolated source validation (Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, pytest 9.0.2, single-thread OPENBLAS/OMP): 20/20 targeted tests with V1_FROZEN_REPLAY=1, including the original 11 and nine new metadata/reinitialization cases; both initial records exactly equal frozen JSON. Fresh verified checkpoint: 26/26 outer manifest, 18 predecessor pins, 120/120 formal, 26/26 locked, 95/95 excluded. All 52 archived state roundtrips (4 initial, 24 start, 24 endpoint), 1404 dtype/shape/byte comparisons, archived input digests/times, 24 start continuity checks and corresponding valid endpoint work ledgers pass. The first archive readback attempt used sequential file indices instead of start ticks for stride 2; corrected indexing and repeated all records successfully; no numerical evolution or reference solve. Isolated source archive, not a full repo checkout. Hosted exact-head checks and independent review pending.

Repaired locally tested blob pins:
- engine/native_v1_contract.py: Git `b2a32a25d790b5408d498ed304379b63e892473a`, SHA256 `04b73fa8b0af702d945fc8e3e131b3f30637a8b51703a08d7e8557642c8ffcd9`.
- tests/test_native_v1_contract.py: Git `b3be4cad8f4c96a22f4920976202075d409b95eb`, SHA256 `613fad207b5a2983ca100e0f7d48e154f20974aa46ab092ff4554bf6a1e4bf2b`.

I2 may be designed separately but must preserve the frozen homogeneous boundary contract for baseline replay; no new R1/R2 port choice or integrator selection pending Track B review. Historical Ricci guard remains fail-closed pending separate exact-hash owner authorization. No production or A8 changes, Stage B held, scientific admission false.

## Amendment 2 — Run-spec ownership (2026-11-28)

The prior exact-head candidate `9cb1f222ff9a619da296b9a76b6edcaff70d5b25` passed four hosted checks; historical Ricci failed closed at the source-protection step. The prior source pins above are superseded for I1 review. The frozen generated dataclass initializer permitted direct reinitialization of a shared V1RunSpec; reproduced on the prior exact blob. This amendment guards explicit reinitialization, snapshots and revalidates scope before reading arrays, stores primitive resolution/stride in accepted state, and reconstructs a detached spec on every access. The constructor and property value contract remains intact; spec object identity intentionally changes. Ordinary API-level protection, not security against intentional manipulation of the accepted object's own Python internals or pickle machinery; I4 restart not implemented.

Local isolated static package (24 manifest entries verified), Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, pytest 9.0.2; OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=1, V1_FROZEN_REPLAY=1: 25/25 targeted tests in 13.52 s, including 5 added controls covering all 4 scopes, caller/returned spec reinit and alias isolation, and malformed spec rejection. Archived N8/N16 initial JSON exact. Frozen checkpoint SHA256 d83c71a7a4d9b50a65b4682af9f906145370ec35decb4f335afefe991eba446c verified: 26/26 manifest, 18 predecessor pins, formal120/120, locked26/26, historical95/95. Read-only archive replay 52 states, 1404 exact dtype/shape/byte comparisons, 24 continuity checks and valid endpoint ledgers. Initial readback script used sequential file indices instead of start ticks for stride 2; corrected and repeated all records. No time evolution, reference reintegration, or full-checkout regression claim.

New locally tested exact pins:
- engine/native_v1_contract.py: Git `8285e5b9bb675d81298afe32f0b3903af0610768`, SHA256 `8b38a442f71b950756a97456e75ca6c02988c16840cb602f731a4564084ddade`.
- tests/test_native_v1_contract.py: Git `bab00245453486b9197db814380d3de0dd88db1a`, SHA256 `51c7ed6a9350ad08673b33689329df05d1718314d0a652e3567f70c658828e99`.

Independent review and new exact-head hosted checks required. Historical Ricci source protection must remain fail-closed pending owner authorization of the new exact source hash. I2 design checkpoint remains paper-only; no implementation before I1 review. No frozen kernel, port, production, A8, numerical gate or scientific admission changes.
