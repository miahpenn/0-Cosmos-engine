# Engineering status

## Verified update — 2026-12-23 UTC

Source checked at [`4a373778`](https://github.com/miahpenn/0-Cosmos-engine/commit/4a373778619a7455df0b9912cf7db733cc09c8ec) (merged packet-reader correction). The December 15 snapshot and earlier overlays remain below as dated records. Use [live main](https://github.com/miahpenn/0-Cosmos-engine/commits/main/), [Issue #135](https://github.com/miahpenn/0-Cosmos-engine/issues/135) and the [opt-in index](OPT_IN_INDEX.md) for source, gates and selectors respectively.

**Scientific admission and acceptance-oracle flags remain false. No live production run or activation was cleared by these results.** The current integrated S/D build is at P4 spatial hookup (step 2 of research → spatial hookup → P3 live hookup → activation). The constrained research step and the ordinary production engine are distinct callers and charts.

### Source and scope

| Area | Merged implementation and limit |
| --- | --- |
| Earlier native wall path | [#676](https://github.com/miahpenn/0-Cosmos-engine/pull/676) adds the explicit R3 install/checkpoint; [#678](https://github.com/miahpenn/0-Cosmos-engine/pull/678) guards stale tensor bindings. The installed evidence ends at tick 6; no tick 7 inferred. |
| F21/F22 earlier trial | [#687](https://github.com/miahpenn/0-Cosmos-engine/pull/687) is the detached zero-shift field-only trial; [#688](https://github.com/miahpenn/0-Cosmos-engine/pull/688) adds atomic manufactured checkpoint/acceptance. Neither is the new isotropic-with-shift packet caller. Do not transfer a verdict across these paths. |
| F32 measure bridge | [#690](https://github.com/miahpenn/0-Cosmos-engine/pull/690), fresh-start-only, default off, corrects regular-centre dust shell volume for dark matter and baryons. Native V1 remains the destination; restart/ledger, ring-band miss and central residual remain separate open items. |
| F23 constrained field step | [#691](https://github.com/miahpenn/0-Cosmos-engine/pull/691) re-solves geometry from the same-stage canonical matter and wall number on the shifted isotropic chart; [#693](https://github.com/miahpenn/0-Cosmos-engine/pull/693) adds an opt-in veto before consuming stage rates and a manufactured-only caller. [Contract](../research/sd_p4_f23/CONTRACT.md). Off by default, no ordinary production caller; fixed medium. |
| F20 constrained packets | [#694](https://github.com/miahpenn/0-Cosmos-engine/pull/694), main `006f4fd1`, adds gravity-only thin shells with explicit jump/kink terms, exact meeting checks, and empty-roster delegation. [Packet contract](../research/sd_p4_f20/PACKETS.md). [#695](https://github.com/miahpenn/0-Cosmos-engine/pull/695) expands the diagnostic reader's exclusion to the actual swept packet interval and its stencil dependencies, and corrects the F23 wall-note attribution. No change to stepping arithmetic or default selection. |

### Scoped evidence and retained counterexamples

The following are completed bounded research experiments, not a claim that the shared equations are physically established. Empirical refinement and reference allowances are not rigorous continuum error bounds. Results are recorded from the archived evidence packages; the archives themselves are not embedded in this repository.

| Witness | Outcome and limit |
| --- | --- |
| F23 / CB1 / CB2 | Original F23 **FAIL** (archived start incompatible with reflecting wall); CB1 **FAIL** (64-row centre H′ cap). CB2 **PASS 17/17** for one smooth closed-box, sizing-model-selected control, ω=1.85, phase π/4. Max absolute H′ at 64/128/256 rows: at t=0, 1.69e−8 / 1.23e−9 / 7.9e−11; t=16, 3.17e−8 / 2.20e−9 / 1.35e−10. 24 frames retained; counted frozen prediction ratios 0.963–1.008. Scope amendment accepts CB2 only within its input and resolution limits; prior FAILs stand. F31 is no longer a dependency of that scoped control, not a stellar pass. The Neumann-cubic wall error remains separate and open. |
| N1 field-only, original unsmoothed pulse | **PASS 6/6** on `df8606f0`: moving versus held geometry, common wall proper time, areal aperture 0.25. First energy peak later by 2.0129e−3 ± 1.1e−5 (0.12%) and lower by 4.9198e−7 ± 2.7e−11 (1.04%); allowances empirical. All 26,880 stage checks within their gates. Independent current/response readback met F16 and F18 for this 128-row field-only path; 64-row momentum miss and wall floor retained. F16's H′ check is at zero time only. Later H′ reaches 2.1e−6 and M′ 6.2e−7 at 128 rows, reported and not limited. Most of the peak change is box motion and clock, not strong self-gravity. |
| F16 recipe with packets | **MET 14/14** on first slice only at 128 rows, 768/1536 shells; no evolution or checkpoint. All-row H′ with probe error 1.1e−8 versus 1e−7; corrected native M including correction allowance ≈1.9e−13 versus 2e−12, solve M ≈6–7e−18. Raw native M ≈1.01e−8 is recorded; correction is the native stencil's error on the declared packet shear away from crossings. The 64-row corrected M ≈3.33e−12 fails and remains diagnostic. F18/F21/F22 for the packet path were met on the manufactured cases of the reviewed #694 head only, not automatically on other callers. |
| F20 recipe machinery | **PASS 11/11**, one offline attempt on `006f4fd1`, card `9663f30b`, no retry or retuning. No-packet parity first: 11,730 exact entries on 769 rows against the accepted N1 log `2bb04642`. Worst combined reference gap plus entire coarse–fine reference change **43.90%** of budget (meeting radius); own refinement **13.33%** (central D). At 128 rows H ≤3.44e−11 (limit 2e−10), corrected M ≤1.01e−12 (limit 8e−12), solve M ≤1.43e−17 (limit 2e−12). One meeting at wall time 1.218219, areal radius 3.715521; law error ≤6e−15. Restart cut and continuous saved indices verified. Independent saved-data readback checked both archive hashes, all 210 manifest entries, exact N1 values, and all 11 score lines. |
| F20 diagnostic limits | 64-row corrected M reaches 9.3e−12 and H reaches 5.0e−10, above the 2e−10 limit used at 128 rows; late base M′ reaches 8.5e−6, base H′ reaches 3.4e−6, and judged-run H′ reaches about 2e−6. These were reported, not promoted into moving-run caps after the readout. Packet-on versus moving/no-packet N1: first peak 0.006007 wall-time units later, 2.059% lower; diagnostic only, dominated by box response. This is not the same contrast as moving-vs-held N1, not a measurement of local transfer, and the thin shells do not establish S/D quanta. No reflection, production, or moving-medium qualification follows. |

### Evidence identifiers

Keep the original results and their failures; hashes identify archived bytes, not scientific correctness or a replacement for the original files.

| Archived package | SHA-256 |
| --- | --- |
| F23-CB2 committed result ZIP | `11e3c7aeff08044140d20a15dfc879a42ee437e94ae79a451236e2c9a72bac7f` |
| `F23-N1-result-bigL.zip` | `e69debf57e0b59ce7f49cf826d91622a0c4165af913415df6c0d6feba268c21a` |
| `F23-N1-current-check-bigL.zip` | `e9a259a95e2d1c1d8463443734a203f8bbfaccbd755a2358fe7afd119f96b507` |
| `F16-recipe-slice-result-bigL.zip` | `940f80c462d559ed1fa8fad7fd9203860ac7f3934a749ff3255be2625a6a18ff` |
| `F20-run-card-bigL-r2.zip` | `f5ffdc65a0ee88aa184b2c40451a5a3f013c7ae1d54da680d352115f55854000` |
| `F20-result-bigL.zip` | `82cc6e3df04e3bcef764b59d5a7f1d3d47700d2b227bb9380ff2f595b11effb7` |
| `F20-result-snapshots-bigL.zip` | `e10d7495d9d7e550b5711f6248e00b3d0fefaf1b50f40b8964b91a760542ec9a` |

### Next boundary

The current build target is a moving φ on the constrained step, explicitly default off, with F30a's existing equation and conventions carried forward for review rather than rederived. Prior F30a closed at **106 pass, 48 fail, 175 unresolved**, not a qualification pass. All 48 fine-ladder ratios at coarse 24 failed. Coarse convergence, absolute H′, M′ non-degradation and independent enclosure of nonzero signed exchange at restart remain unresolved; same-stage closure and byte restart alone do not settle them. Keep true φ-disabled parity distinct from β=0 coupling-off, and bind the shared exchange and normal-rate/shift mapping on the same consumed stage. F30b (floor-on turnaround control) is removed from the immediate build checklist by the owner; this does not modify an existing floor selector or constitute a turnaround verdict.

No new recipe step, live pair, P3 live hookup, or activation is authorized by the offline F20 result. The next contract and exact-head evidence must close their own scope. Preserve distinct clocks, separate exchange owners, and negative/unresolved evidence; do not require a new run merely for documentation.


## Verified snapshot — 2026-12-15 UTC

Source checked at [`577eb068`](https://github.com/miahpenn/0-Cosmos-engine/commit/577eb068a2cf9605d384c7dcfc1d0ca6f3234c19) (P4 wall refinement documentation). Use [live main](https://github.com/miahpenn/0-Cosmos-engine/commits/main/) for the latest source, [Issue #135](https://github.com/miahpenn/0-Cosmos-engine/issues/135) for active gates and ownership, and the [opt-in index](OPT_IN_INDEX.md) for defaults and entry points. This snapshot records durable changes, not a complete PR or run log.

**Scientific admission remains false.** Neither `scientific_admission` nor `acceptance_oracle_satisfied` was promoted. Software verification and a merge do not activate a research path.

| Area | Verified state and remaining boundary |
| --- | --- |
| Spatial engine | The ordinary run still starts from the background with the lattice wall and wall clock i. The coupled S/D quartic and φ coupling are present. Transported dark matter remains the one-fluid S/D split that follows φ. See [production provenance](PRODUCTION_KERNEL.md) and [units](UNITS_CONVENTION.md). |
| Production readouts and step | [#621](https://github.com/miahpenn/0-Cosmos-engine/pull/621) adds proper-cell volume e-folds and `H_cell` beside the local `H_eff`. [#622](https://github.com/miahpenn/0-Cosmos-engine/pull/622) adds the rate-aware step limit, with `CampaignConfig.omega_courant=0.05` by default. Neither selects a physical clock. |
| S/D exchange research | [#645](https://github.com/miahpenn/0-Cosmos-engine/pull/645) establishes bounded signed X2 debit/credit and hot-D cohort accounting. [#647](https://github.com/miahpenn/0-Cosmos-engine/pull/647) preserves portable held-field and return trials. [#648](https://github.com/miahpenn/0-Cosmos-engine/pull/648) separates held/free S and hot/cold D on the research path. None installs release, return, or cooling in production. |
| Bounded family and chart-clock runs | [#650](https://github.com/miahpenn/0-Cosmos-engine/pull/650) and [#652](https://github.com/miahpenn/0-Cosmos-engine/pull/652) pin the JOIN1 extension and saved readback. The continuation reached its declared horizon, not release. Numerical sublinearity holds in the saved test; its post-seam change is not separated from table construction. Clock 1 is the chart convention, not a physically selected clock. |
| Host clock and F | [#649](https://github.com/miahpenn/0-Cosmos-engine/pull/649) is an offline clock reader, not a live observer or host qualification. [#646](https://github.com/miahpenn/0-Cosmos-engine/pull/646) archives F lapse precision results and failed controls; it does not enable F. |
| N=8 endpoint acceptance | [#634](https://github.com/miahpenn/0-Cosmos-engine/pull/634) integrates the prepared Production first-wall endpoint acceptance path. It is a bounded endpoint route, not ordinary stepping, a Native V1 selector, or campaign admission. |
| P3 homogeneous runner | [#653](https://github.com/miahpenn/0-Cosmos-engine/pull/653) supplies the population adapter; [#659](https://github.com/miahpenn/0-Cosmos-engine/pull/659) adds the [explicit DOP853 runner](../engine/cosmos_lane_run.py) and [bounded node table](../engine/sd_held_node.py). Flag-off follows legacy `cosmos_rhs`. With an adapter the segment stops at the potential node or on coverage refusal; there is no campaign caller. The table extension beyond `u=1.02` is limited to `u≤1.18` and `90.38≤J60≤90.43`; power is a readout, not a drain or a stability claim. The adapter’s original checks are preserved at [Native V1 replay](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/49396345700) and [Ricci witnesses](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/49396345618) on reviewed head `6706c770`. |
| P4 zero-step source reference | [#656](https://github.com/miahpenn/0-Cosmos-engine/pull/656) merges the synthetic reference and its independent readbacks. [#657](https://github.com/miahpenn/0-Cosmos-engine/pull/657) exposes explicit frozen directional-bin stress, scalar and geometry evaluations; it does not advance packets or replace the ordinary dark fluid. |
| P4 bounded transport | [#661](https://github.com/miahpenn/0-Cosmos-engine/pull/661) frozen radial interior stepping; [#662](https://github.com/miahpenn/0-Cosmos-engine/pull/662) nonradial turn research witness; [#663](https://github.com/miahpenn/0-Cosmos-engine/pull/663) off-centre angular-force transport; [#664](https://github.com/miahpenn/0-Cosmos-engine/pull/664) radial centre chart; [#665](https://github.com/miahpenn/0-Cosmos-engine/pull/665) terminal open-edge outflow; [#666](https://github.com/miahpenn/0-Cosmos-engine/pull/666) flat two-owner handoff; [#667](https://github.com/miahpenn/0-Cosmos-engine/pull/667) prescribed mass-gradient characteristics for resolved D and already-free S. These are separate, explicit [entry points](OPT_IN_INDEX.md), not a single native production transport path. No imposed reflection, automatic S release, or live field feedback is active. |
| Native P4 consumers | [#669](https://github.com/miahpenn/0-Cosmos-engine/pull/669) adds an explicit frozen roster source for CMC and total stress. [#670](https://github.com/miahpenn/0-Cosmos-engine/pull/670) adds a native no-step caller on disposable supported open-edge slices. The production campaign still has no P4 roster or stepping caller. |
| P4 coupled wall evidence | [#671](https://github.com/miahpenn/0-Cosmos-engine/pull/671) adds the research-only proper-wall-time harness; [#672](https://github.com/miahpenn/0-Cosmos-engine/pull/672) documents the [refinement evidence](../research/sd_p4_coupled/README.md). The short wall comparison remains below the resolution floor. A separately pinned longer run was reported in band for all three predeclared temporal observables on this fixture, with independent receipt readback not confirmed here. Open-edge exterior matching remains unresolved; no production gauge change or activation. |
| A0 readouts and activation | [#641](https://github.com/miahpenn/0-Cosmos-engine/pull/641) is held/offline Q3a reader evidence, not a live qualification or scoring decision. The separate Q5 receipt reported all eight frozen face/band/ruler keys MET; quiet B stayed unscored, qualification indeterminate, attribution unclaimed, and packet release false. See the [Q5 evidence boundary](../research/a0_q5/README.md). |

## Historical readiness records

The following dated overlays are retained for provenance. Statements such as “current main,” “default,” and “next step” within them describe their original snapshot unless this December summary confirms them.

# LIVE readiness overlay — reconciled 18 November 2026 UTC after PR #523

> **Header pointer (2026-11-22):** main is now at PR #558 (923b4ec). This overlay was reconciled after #523 and has not been re-reconciled for #524-#558; the "Current main" line below is that snapshot, not today's main. For later results see results/research/README.md (#555-#558), the results/ folders of #524-#554, and the coordination log (Drive 1xj250uqmn2YnZXgH2M1LDME4eZUBsFz2TQEKy_LzlZk). Flagged by Duet's 2026-11-19 audit (C2).

> **Current main:** after the merge of PR #516 (#510–#515 merged). `scientific_admission=false`;
> `acceptance_oracle_satisfied=false`. Nothing below changes either flag. The 10 November overlay that follows is kept as
> the prior record; where the two conflict, this one is current (notably: production's λ is no longer 0, and the default
> edge is no longer the open edge). PR #510's entry below is merged (895e54f) and current. Since #510: #511 (pointer
> lines to the reflection-reading amendments), #512 (stone-balance data, `results/stone-balance-2026-11-17/`), #513
> (seven pre-#503 audit workflows marked historical, each at its last passing commit, as in #440), #514 (header; band-edge
> amendment 1.270–2.670), #515 (mass naming: μ the bare mass, ω_S S's clock in a stated regime), #516 (POKE-3's stone
> toy rebuilt in the repo, `results/stone-toy-2026-11-17/`).
> Since #516 (all research or docs unless noted): #517 (header; stone fixed point marked Open), #518 (quiet-start stone toy),
> #519 (chaos step 1), #520 (quiet stone on main), #521 (**engine**: windowed fluid reconstruction, O(N) per step,
> bit-identical to the old step, no physics change), #522 (bound stones on main vs the frozen box; amended 18 Nov), #523
> (gradient-free 2-DOF core's λ vs n). Flags unchanged.

## The design target (since 17 November 2026)

- **Jeremiah's November account supersedes the August criterion's physical bounce b as the design target.** Source:
  AMENDMENT-CORE-SHEET-2 (Drive 1oaI4YwR6facCgd-s_vp4a75qGz8SvKAQPLfI_a8VRXw; no other "Amendment 2"), carried to the
  repo by HANDOFF-Nov17-(1) (Drive 10O-jfYlCSpn3Lbth8vTm6kBb3IRpjRoIwyW0M7T8dAU). D_r is space's doing; matter does
  the expanding; we always sit pre-apex; the turnaround is D_r's apex. There is no previous or next expansion, only
  ongoing; S resets the clock wherever there is matter. [Clarified by Jeremiah, 18 Nov: "we always sit pre-apex" and "no previous or next expansion, only ongoing" are LOCAL statements, for an observer made of matter; the global cycle is kept (next bullet).]
- **The cycle is kept as the account:** the local reset and the global bounce are one pulsating cycle seen at two scales. Contraction causes the reset; S fires at H = 0 at the contraction's apex; the fired wave drives expansion. Matter drives the expansion, so a local observer made of matter sees only the post-bounce side. This is not a prediction of the lane's constructed crunch. (Label: the cycle is the ACCOUNT, Read/Open, not Derived; wording confirmed by Jeremiah, coordination log 18 Nov, chat's "JEREMIAH'S CONFIRMATIONS" entry (3); core sheet: AMENDMENT-4-CORE-SHEET-v2, Drive 1mDAw1k_Ou32VbfDGKvHOyFoMM1R4tH2k4oT9UPXZUyI.) The crunch production's lane shows is
  a consequence of φ's constructed positive term (GEAR 04/06; AUDIT-4, Drive 1tOszHboOl-6TKV63Ac8FuRHpHzpPuf0ry2cpkORE00I),
  not a prediction of the account. The lane's turnaround and crunch times below are kept as rulers and as comparisons
  between engine versions, labelled so.
- **The open target (0*, AMENDMENT-CORE-SHEET-2 section 3): a steady balance.** Does the sea, expanded and rung by matter,
  settle? For a stone: is there a stable ringing amplitude x_A* where what it rings out (D_r into the sea) equals what
  it takes back (exchange into S inside the pocket)? **Open, and its mechanism unverified.** #512: the stored cells
  never reach that regime. #516 (stone toy, weak field, no expansion): stones contract, ring out and spread; no settled
  state, no breathing cycle as derived, and the ring-out is seed-independent, so not the parametric rates the threshold
  assumed. Chat's status (AMENDMENT-BUNDLE-2-chat, Nov 17): fixed point x_A* Open; breathing cycle Open pending the
  quiet-start run (Jeremiah's go, Nov 17).

## Production changes since PR #458 (owner-reviewed)

- **#483** — one copy of the shared constants (`engine/model_constants.py`), imported by the cosmos lane, the scalar
  system and the production kernel.
- **#503 — hand-floor removal, step 2.**
  - The floor is D's step felt through φ (GEAR-91 coupling in the kernel: β_S = 0, β_D = −0.04); the hand floor
    `D_POT` is 0. The cosmos lane carries the adiabatic coupled floor −κ e^(−4β_D φ)/(2λ).
  - **λ is on in production:** λ = 4π/(0.10·V0)·e^(−4β_D φ_today) = 1.56889e6, computed from the constants. This closes
    the "quartic off" gap (D now has a floor of its own).
  - **Default start:** today, background alone, labelled "no structure placed". The default refuses pocket arguments.
  - Fixtures: `rescaled_pocket` (x chosen by hand) and `inherited_pocket` (old amplitude at the new λ, x ≈ 157).
  - The old machine stays available bit-identical: `engine.scalar_system.hand_floor_reference()`,
    `engine.cosmos.HAND_FLOOR_REFERENCE_PARAMS`.
  - Production lane (Hubble times from today): node 2.954, turnaround 4.260, crunch 5.909 (hand floor: 3.753 / 5.418 /
    7.588). There is no bounce in the classical machine. The crunch follows from φ's constructed positive term
    (see the design target above).
- **#505 — the zero-flux lattice wall** (`engine/lattice_wall.py`) as a production kernel option and the default for
  expanding runs: K̇ from the wall's compatibility, never from the stored lapse, so the open edge's undamped lapse mode
  cannot occur. Clock "i" (α = 1 at the wall: the wall shell's proper time). Static, isolated and EM runs keep the open edge.
- **#506** — `fluids_clock_rate` diagnostic (the cosmos lane's t: rest-mass-weighted proper time of its fluids);
  boundary-flux mismatch reported as not applicable on the wall; seven older research drivers pinned to the open edge.
- **#507 — pocket fixtures and the wall, split.** The rescaled fixture runs on the wall by default (conformally flat
  cell slice, labelled). The inherited fixture keeps the open edge, labelled "wall behaviour unresolved" (starting H
  ×1.93 on the wall, wall-cell momentum residual degrading after t ≈ 20, weakening convergence). The edge is a per-run
  choice (`lattice_wall.default_edge`), with no module-level toggle.
- **#508 — the dark-matter replacement (COSMOS lane).** The lane's imported, fully coupled dust is replaced by S–D
  matter in two parts, both dust-like (w = 0): the **D part** (drained D_r plus D's share in the stones) carries
  β = β_D (GEAR-103), and the **S part** (β_S = 0) is uncoupled. The lane's state has nine slots (`rho_sd_S` last).
  - **Coupled fraction f_D = 0.76 (Read), bounds 0.672–0.853.** Form Derived from GEAR-91: S–D matter pulls φ by
    β_D u(D_s² − ⟨D²⟩). A free D ring is fully coupled. A small S ring in the sea is 3u/(1 + 3u) = 3/4 coupled: its
    mass² 1 + 3u is 1 from S itself and 3u from D's sea, which is D's share in the stone. The value is read from the
    stored cells: 0.756–0.771 across five cells, two fine-cadence cells, three radii and two windows. The derived anchor,
    3/4 plus D_r's 6–8%, gives 0.765–0.770.
  - **Predicted difference against the fully coupled dust** (Hubble times from today): node 2.9519 (−0.0024), turnaround
    4.2577 (−0.0027), crunch 5.9058 (−0.0030); −0.0015 to −0.0040 across f_D's bounds. w_DE today −0.824 is unchanged
    (today is the matching point); dw_DE/d ln a today rises by +0.004.
  - Old path kept bit-identical as `IMPORTED_DUST_REFERENCE_PARAMS` (f_D = 1, eight slots). With f_D < 1 an eight-slot
    state is refused. f_D = 1 on the new path returns the old times to 3e-12. The engine lane at the cells' physics
    follows the cells as the contract's lane did.
  - POKE-2 (chat's homogeneous toy): the contraction reaches the hold band (x = 4/3) only where |H|/ω_S ≈ 0.3 (ω_S = 2μ, S's clock in the sea; μ the bare mass)
    (production λ) to ≫ 1 (C6 λ*). S does not cleanly ring there. Ruler-dependent through λ.
  - **The production kernel still carries fully coupled dust** and is compared with the labelled reference; it sits
    3e-4 (Π) from production's lane over a 4.8-unit run. Replacing it is a separate kernel PR.
  - Evidence: `results/sd-dark-matter-2026-11-16/README.md`.
- **#510 — the split follows φ; the kernel's dust is S–D matter (merged 895e54f; decisions on #508; one fluid decided by Jeremiah).**
  - **f_D(φ) Derived:** f_D = (1 − r(φ))·3u/(1 + 3u) + r(φ), u = e^(−2β_D φ). Stones (small S ring in the sea) carry
    rest energy ∝ √(1 + 3u), D_r ∝ √(2u), each at fixed number, so d ln ρ_SD/dφ = −β_D f_D and D_r's share r drifts
    with φ too. **Read:** D_r's share today r = 0.07 (0.06–0.08). f_D = 0.770 today (0.7675–0.7724), 0.795 at the node,
    0.804 at turnaround, 0.801 at φ = 2.5. Chart-dependent through φ_today.
  - **Formulation:** one S–D matter density with β_eff(φ) = β_D f_D(φ) is exact (GEAR-91 pull, energy conservation of
    matter + φ). The lane keeps its two slots (coupled, uncoupled) and adds the exchange Γ = φ̇ ρ_SD [f_D′ + β f_D(1 − f_D)]
    that holds ρ_dm = f_D ρ_SD; Γ cancels in the sum (the stones' rest energy re-dividing between S's mass term and D's
    sea). The kernel carries ONE transported S–D matter fluid with β_eff(φ) per cell and reports its two parts
    (`scalar_system.dark_matter_parts`): the parts are the same stones and must move together. Labelled one-fluid
    simplification: free D_r (6–8% of the S–D energy) lumped with the stones. The total coupling is exact; only where
    ∇φ ≠ 0 in the kernel are stones pulled 2.0–2.6% too hard and free D_r 20–23% too weakly. Split by object (stones,
    free D_r) if ever needed, never by field.
  - **Kernel = lane:** production background (wall), N 20 and 40, t ≤ 200: φ ≤ 3.1e-8, Π ≤ 8.5e-8, H ≤ 3.1e-8, ρ_SD and
    both parts ≤ 1.6e-7, the same level as the reference kernel against the reference lane. The 3e-4 gap in Π is gone (that test is
    now an agreement test).
  - **Predicted difference against #508's fixed split (times in Hubble times; φ = 2.0097 at the node):** φ's node at 2.95202 (+0.00013), turnaround 4.25784 (+0.00015), crunch
    5.90595 (+0.00017) Hubble times; +0.00010 to +0.00020 across r's bounds. w_DE today unchanged (−0.824244);
    dw_DE/d ln a today 0.29861 (−0.00017).
  - **Energy:** (ρ_φ + ρ_SD)a³ + ∫3Ha³p_φ dt constant to 2.5e-12 (rtol 1e-11) through the crunch; negative control
    (Γ on one side) 1.7e-4.
  - **References, bit-identical to main:** `FIXED_SPLIT_REFERENCE_PARAMS` (#508's lane), `IMPORTED_DUST_REFERENCE_PARAMS`,
    `HAND_FLOOR_REFERENCE_PARAMS`; kernel `scalar_system.imported_dust_reference()` and `hand_floor_reference()`.
  - Evidence: `results/sd-split-follows-phi-2026-11-17/README.md`.

## Labels carried by these results

- **Floor:** mechanism derived; size set through λ.
- **λ in production:** a ruler (1.57e6) matched to the old floor through the borrowed "today". C6's reset criterion gives
  λ* ≈ 10–1000; the gap is the relocated hierarchy.
- **β_D = −0.04:** form derived (GEAR-91, 0*), value not derived.
- **All times:** chart-dependent through φ_today = 0.179.
- **Held-step readings with the coupling on:** against D's φ-dependent rest value.
- **The wall:** "identical neighbours, in step: one-stone simplification" (scope confirmed by Jeremiah for expanding
  runs). It reflects outgoing waves: right for identical neighbours, wrong for isolated set-ups.
- **Physical results compared with the cosmos lane** are read on the fluids' clock (`fluids_clock_rate`), not per tick
  of the run's label.
- **φ's potential (AUDIT-4):** the exponential form and λ_φ = 1, D = 0.10 are constructed and DESI-selected, not derived
  from the machine; the crunch follows from that shape (a consequence of the construction, not a prediction of
  the November account). Production's lane gives w_DE today = −0.824.
- **Dark matter (#508):** the KIND is closed (S–D matter, two parts), not the QUANTITY. Today's total is still matched
  to the chart through the borrowed "today", and baryons and radiation stay imported. f_D: form Derived, value Read
  (cells at λ = 5000, one stone each). Both parts are dust; the filling-window pressure is not carried. Since the
  split-follows-φ PR: f_D(φ) form Derived, D_r's share today Read; stones and D_r carried as one fluid in the kernel.

## Gaps closed or moved

- **Gap #2 (the density / κ convention): closed.** κ conversion is COORDINATE
  (`results/kappa-channel-2026-11-14/KAPPA_CONVERSION_DECISION.md`, #480), one-copy constants (#483).
- **"Quartic off": closed** by #503 (λ on).
- **Gap #3 (native outer boundary): closed for expanding runs** by the wall (#505, #507); the open edge remains for
  static and isolated runs.
- **Gap #1 (local-to-cosmos channel): receiving half — the COSMOS lane now carries S–D matter as its dark matter
  (#508), and the kernel carries the same S–D matter with the split following φ (#510).** Still open: the
  amount today (borrowed); the filling window's pressure.

## Open

- Inherited fixture on the wall (unresolved, above); first-order convergence at the wall cell; the centre cell carries
  the largest Hamiltonian residual on both edges; the remaining open-edge contracts have no wall versions yet.
- The leftover held step; the early filling window; w of a population of bound stones.
- **The steady balance (the open target):** a stable stone amplitude x_A*, where D_r rung out equals exchange back into S.
  Open; not seen in #512 or #516 (see the design target above); the quiet-start run tests the bag's slow draw.
- φ's positive term (constructed; chat derivation first). The bounce b is no longer open: superseded as the design
  target by AMENDMENT-CORE-SHEET-2 (Jeremiah's November account).
- The sea's lag behind its moving rest (it reads as coupled matter in the β_D-on cell, first order in the lag): left for
  later. Whether stones and free D_r should be transported separately (split by object, never by field), if the
  one-fluid bound (#510) ever matters.

# Prior overlay — reconciled 10 November 2026 UTC after PR #458 (superseded where the overlay above conflicts)

> **Current main:** `c2fd01d`, merge of PR #458. `scientific_admission=false`; `acceptance_oracle_satisfied=false`.
> Software, diagnostic and research results below do not change either flag.

## Issue #4 — closed (completed)

The growing centre momentum-constraint residual is resolved. It came from two discrete centre inconsistencies in the
production kernel, both repaired:

- **#436** — the CMC lapse solve's centre row `alpha[0] - alpha[1] = 0` (an O(h²) kink at the origin) replaced by the
  interior three-point equation with the even ghost `alpha[-1] = alpha[0]`; **#442** applies the same row to the older
  `engine/true_cmc_reference.py`.
- **#439** — the areal initial-data reconstruction's origin quadrature made fourth order (the former rule left an
  O(h³) constant, a homogeneous `eps/r` mode, giving centre H ≈ 4.06e-3 at every resolution).

Before (`afc4d96f`) vs after (`main`), default data, t ≈ 12, max |M − 8πJ| on cells 0–2: N = 40: 8.1e-3 → 9.0e-6;
N = 60: 3.7e-3 → 1.5e-6; N = 80: 6.1e-3 → 5.1e-7. Before, the residual grew and did not converge; now it is bounded
and converges at roughly fourth order. A residual centre grid-scale mode (irregular `a − b` / `Aa` at r = 0, read by
M through `3Aa/r`, ω ≈ 3/h, ~1e-8 at t = 0.6) is characterised and is not a gate; Kreiss–Oliger dissipation makes it
worse; a regularized centre formulation would remove it as a separate owner-reviewed change. Evidence:
`results/issue4-resolution-2026-11-09/` (#448). The two strict-xfail witnesses in
`tests/test_issue4_cmc_lapse_tangent.py` concern float64 root conditioning and remain as witnesses.

## Production changes since PR #404 (owner-reviewed)

- **#436, #439** — centre repairs above (with guard authorizations #437 and historical audit re-pins #440).
- **#442** — even-ghost centre row in `engine/true_cmc_reference.py`.
- **#443** — `engine/coupled_engine.py` and `engine/bidirectional_production.py` are thin drivers over
  `V55ProductionKernel`. They formerly evolved `reference_pirk_unified`, whose initializer mapped the archive
  operating point into the wrong variables (φ ← a = 33.8983, Π ← φ = 0.179055). Ledger, cycle or handoff numbers from
  those drivers at or before `41ee0cb4` are unverified until re-run. `reference_pirk_unified` and
  `true_cmc_reference` are provenance-only: `docs/PROVENANCE_OLDER_V55_PATHS.md`.
- **#454** — Misner–Sharp ledger shift term (`engine/worldtube.misner_sharp_shift_flux`); production diagnostics
  report `flux_shift` (exactly zero on the β = 0 CMC branch); `bidirectional_production` includes it in the ledger.
- **#456** — GEAR-67 S–D quartic made explicit: `engine.scalar_system.SD_QUARTIC_LAMBDA` with
  V_SD = ½S² − ½D² + (λ/8)(S⁴ + 6S²D² + D⁴) in the RHS, stress and initializer. **Production keeps λ = 0**
  (bit-identical); λ > 0 is a research setting and λ itself is unpaid.
- **#457** — the reduced local lane (`engine/local.py`, the λ = 0 case with its own GEAR-63/65 cubic barrier) refuses
  to run when λ ≠ 0. **#458** (CI) files its guard authorization under the reviewed-repair table.
- **#441** (docs/comments) — GEAR-63/65 barrier provenance in `docs/PHYSICS_LOCK.md` and `engine/local.py`.
- **#438** (CI) — production paths (`engine/`, `vendor/`, `.gitmodules`, `requirements.txt`) require owner review
  before merge; research and diagnostic PRs may merge on passing checks.

## Research and test results since PR #404

- **#444** cross-path consistency: the reduced COSMOS lane and the production kernel start from the same background
  (H agrees to 8.7e-9; same φ, Π).
- **#445, #446** `research/cosmos_efold_v1.py`: the COSMOS lane through turnaround and the full contraction in e-fold
  time, ending at the Planck-density condition; depth reported for both Planck conventions (47.570 / 46.495 e-folds
  from turnaround).
- **#447** the DM/scalar exchange in the kernel RHS conserves energy and momentum cell by cell on an inhomogeneous
  state with shift (~9e-14 of the transfer); fixes the V5.5 gate document §13A sign against the code.
- **#449–#452** GEAR-69/70B cavity: the engine's D sector reproduces the linear inputs; an independent polar-areal
  evolution and the production engine (CMC, research harness with an areal Dirichlet wall) both reproduce the
  centre-proper-time coefficient 4.5826 (engine: 4.5826 ± ~7e-5, second-order convergence), supporting
  C = 1.4432004 and excluding 1.443222.
- **#455** `research/puncture_gauge_kernel_v1.py`: research subclass of the production kernel with the damped
  moving-puncture gauge (1+log lapse, Gamma-driver); production stays CMC.

## Open machine items (backlog — keep until each is closed by a PR or a gear)

Ordered by leverage (review of 10 November 2026). Production items are owner-reviewed.

1. **Saddle ratio g/κ has no engine counterpart.** Production has g = 1, κ = 0 (Ω_S = Γ_D = 1); every saddle-ratio
   result (GEAR-89, GEAR-90, the R ≈ 8 balance, "the ratio is the main clock") takes κ = (π/R)² from the walled cavity.
   Candidate bridge: with λ > 0, D's stiffness is −1 + (3λ/2)S², a local κ supplied by matter. To be derived (chat)
   before the S-pocket results are read as clock statements.
2. **Present-day baryon/dark-matter split.** The field `CosmosParams.f_b = 0.157` is not read, but the value is live:
   `RHO_B_PRESENT / RHO_DM_PRESENT = 0.15588 = 0.157 / e^(−βφ_today)` (GEAR 20's ρ_b a³ / ρ_DM a³ = 0.157 at the
   coupling reference φ = 0; GEAR-75). So the machine uses 0.157 as baryons/DM. AMENDMENT-GEAR-19: Planck gives 0.157
   for baryons/**all matter** (baryons/DM ≈ 0.186). Keeping Ω_m = 0.310 the split would be ρ_b = 4.692e-6,
   ρ_DM = 2.520e-5 (baryons +16%, DM −2.6%; the β exchange acts on ρ_DM). **Decision (10 Nov): recorded, deferred
   until the S–D quartic work settles** (AMENDMENT-2-GEAR-19). When done: one deliberate production PR that makes the
   split explicit (a named parameter, or remove the unused `f_b`) with a before/after table of the COSMOS lane outputs
   (turnaround time, z†, the exchange ledger). Rough expected size: (1 + z†) moves ~0.9% if GEAR-19's
   (1 + z†) ∝ (1 + f_b)^0.363 applies with f_b = baryons/DM.
3. **COSMOS lane is one-way.** `cosmos_rhs` accepts `exchange_Q` and ignores it; nothing returns from the local lane
   (the 7/9 October objective). Every "self-sustaining loop" statement waits on this. Largest structural job; after
   the S–D pocket physics settles.
4. **Two arrest closures.** `engine/local.py` carries the GEAR-63/65 cubic barrier (restoring only if D converts to
   matter, which is open); production carries the GEAR-67 quartic slot. #457 stops silent disagreement, not the
   theory split: choose one, or record both as alternatives in a gear.
5. **Vacuum constant.** φ sector V0 = 8.24e-5 (dark energy) and D's vacuum step ΔV = 1/(2λ) (GEAR-67 3(d) barrier)
   are separate. With λ > 0 they need one energy budget; where the zero sits is an owner decision (S-pocket research
   runs use V0 = 0 as a recorded choice).
6. **Clock claims depend on slicing.** CMC is a choice; GEAR-82 caught a result (trapped surface at t = 22.58) from
   another gauge. Lapse-based results (teeth test, stall depths) should be repeated with a slicing-independent clock
   (worldline proper time, areal-radius rate).
7. **Outer boundary.** Not specified by the gears; it caused the 6% mass loss when D's front reached r_max and the
   7 October outer-cell radiation failure. Matters for any run long enough for D to reach the edge.
8. **φ_today and V0 are not derived** (owner, 10 Nov: both must be derived, not calibrated). In the isolated COSMOS
   lane V0 is a unit: rescaling V0 and all densities by c² (H, π by c) leaves every 0* observable unchanged (e-folds
   today → turnaround 1.98788, H0·t_turn 5.4183, φ_turn 3.1001, identical to 10 digits for c² = 10 and 1e-6). V0 gains
   meaning only at joints that carry a scale: (a) production initializes the local lane with the same numbers beside
   S/D at μ = 1, i.e. it asserts H0 = 5.67e-3 μ; (b) the contraction endpoint imports ρ_Planck/ρ_crit = 5.95e122 from
   observation. Together these fix μ ≈ 2.6e-31 eV. (c) GEAR-91's floor = vacuum step gives λ = 8π/(2 × 0.10 × V0) ≈ 1.52e6 in the same
   units (φ is normalised at 8πG = 1, S/D at G = 1). φ_today labels a point on the trajectory (Ω_de = 0.69 imported); t, b and w ≥ 1 are properties of the whole
   trajectory, so deriving it needs an internal definition of "today". To be derived (chat) before the full-engine
   pocket runs with φ's supply on.

Also open:
- Exchange in a finite-volume time evolution (HLL flux, reconstruction) is not yet tested (#447 covers the RHS).
- Residual Issue #4 centre mode (above), if it ever needs removing.
- Re-run any cited whole-machine handoff/ledger result that predates #443.

Gear amendments filed 10 Nov (Drive): AMENDMENT-5-GEAR-90 (R = π/μ and R ≈ 8 re-scoped to a walled cavity at λ = 0;
Floquet band in proper time), AMENDMENT-3-GEAR-68 ("no self-arrest" re-scoped to gravity alone; first quartic results;
the 1.36 lapse peak OPEN), AMENDMENT-3-GEAR-89 (κ_conf vs κ_el), AMENDMENT-HANDOFF-D-Mode-Self-Arrest (label swap,
s* is the ejected mode's well), AMENDMENT-2-GEAR-19 (f_b unread; live split 0.156), AMENDMENT-REV19 (lines for REV20).

## Prior overlay — reconciled 18 October 2026 UTC after PR #404 (historical)

The overlay below was current until 9 November 2026. Its "next gate" (the source-aware Issue #4 propagation identity)
is superseded by the Issue #4 closure above.


> **Main verified at that time:** `bc963003c9af4d6b22ced0698d97a5a5643be557`, merge of PR #404 (accepted-state signed momentum-tangent observer). This is a diagnostic/software checkpoint, not a production-readiness or scientific-admission declaration. `scientific_admission=false`; `acceptance_oracle_satisfied=false`.

### Implementation transitions (as of PR #404)

- **PR #400 — merged:** Lane B provenance transition. Preserve its provenance/authorization boundaries; it does not alter scientific-admission status.
- **PR #401 — merged:** scalar–dark-matter exchange source projection, merge commit `9cba72d49f17c84368c52e4bbe5723ada2a90a3c`. The bounded coordinate-time projection is implementation-consistent under the documented variable-mass dust premise. It does not derive the value or microphysical origin of the coupling, establish evolving-state total stress-energy/Bianchi closure, or authorize scientific admission.
- **PR #404 — merged:** diagnostic-only one-accepted-step signed momentum observer. Exact-head checks passed; initial cell-0 `M` was roundoff-scale and after one step at N=60, dt=0.015 it was `+5.904983078211256e-5`; accepted-state `Mdot[0]=+3.933697986104052e-3`. Geometry tangent and six-sector current projection close; native/vendor geometry-only difference is explained by the signed discrete product/quotient remainder to `1.0e-21` absolute. This localizes the persistent tendency but does not identify a faulty equation or establish full propagation closure. [Report artifact](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/39138091957/artifacts/12141000249).
- **Production guardrails:** no speculative equation, coefficient, gauge, boundary, coupling, initializer, floor/clamp, damping, or radiation/cone changes. Software checks do not change admission flags.

### Next gate as of PR #404 — source-aware Issue #4 propagation identity (superseded: Issue #4 closed)

Primary lane: [Issue #4](https://github.com/miahpenn/0-Cosmos-engine/issues/4), coordinated through [Issue #5](https://github.com/miahpenn/0-Cosmos-engine/issues/5) and [task board #135](https://github.com/miahpenn/0-Cosmos-engine/issues/135).

- Reuse the signed momentum-tangent/L3 accounting from PR #275, independent total-`T` divergence observer from PR #286, shift-aware formula/control layer from PR #290, manufactured crosswalk #403, and accepted-state observer #404.
- The native/vendor representation gap is too small to explain the observed accepted-state tangent. The latest total-`T`/HLL artifacts still report full independent total stress-energy divergence closure as false and the scalar spatial-operator budget incomplete; they are not same-accepted-state propagation proof.
- The remaining missing witness is a frozen, convention-specific **full matter-coupled momentum-constraint propagation RHS**: normalized Hamiltonian-gradient term, reference-metric connection-constraint derivative/coupling, and all total stress-energy conservation/exchange residuals. Brown Eq. 11b is a vacuum structural cross-check, not a drop-in matter-coupled oracle.
- Before a new run, reuse the archived literature/source mapping and pin the exact candidate/vendor blobs. Keep centre cells 0/1 separate from fixed physical radii/annuli; calibrate the residual envelope on the existing manufactured controls.
- No production equation repair until a reproducible signed mismatch against that full source-aware identity is established. No duplicate frozen matrix or long campaign; keep both admission flags false.

## Snapshot provenance

The remainder of this file retains the prior post-#395 readiness overlay and earlier snapshots for historical provenance. Where those snapshots conflict with the current overlay at the top of this file, the current overlay is authoritative. Do not treat historical branch heads or check results as current.

## Current native CMC runtime transition

- **PR #396 — merged:** adds exact-blob authorization for the bounded CMC runtime transition while retaining the immutable historical source baseline and pinned vendor identity. The allowlist is narrow and fail-closed; negative controls reject unexpected source versions and paths.
- **PR #398 — merged:** diagnostic wrapper now accepts and forwards stage keyword arguments, preserving the mandatory trace-free Ricci/proper-radial gate for the native runtime override.
- **PR #395 — merged:** [bounded native CMC metric runtime seam](https://github.com/miahpenn/0-Cosmos-engine/pull/395), reviewed candidate head `4d61ac3f71dcb346f3664cb40d2fa7b5bbacafb9`, merge commit `14c479223e65b4c32a2a6db11c7d68e7a3a61260`. Routes only CMC explicit metric fields `a/b/X` through `native_cmc_explicit_metric_rhs(grid, state)`; lapse solve, `beta/B` handling, pinned primary/Lambda blocks, and matter-source projections retain prior ownership. The exact two runtime blobs authorized by #396 match; historical source/vendor pins are unchanged. The five required workflow categories passed on the exact reviewed head: current-source origin initializer/moment crosswalk (run 39096414594 and 39096269871), trace-free Ricci/proper-radial reconciliation (39096269879), strict JSON/full regression (39096269857), campaign plus radiation retry integration (39096269907), and lightweight validation/one-step smoke (39096269872). A small array-assertion test defect was corrected before these passes. This is a bounded implementation/provenance transition only; no equation/parameter change, vendor mutation, or scientific admission.
- **Static metric-`Lambda` chain reconciliation — completed without a new run:** the discrete quantity is `D1_odd(Lambda_metric)`; its continuum chain-expanded analogue is not an exact finite-difference identity because the D1/D2 operators do not obey an exact product/chain rule. Retain the existing same-input term observer and saved arrays. No stencil substitution or production equation change is justified by this algebra alone.
- **Next gate:** continue native-module migration with provenance, implementation regression, and whole-machine integration gates intact. Update the task board and this overlay only from verified results. Do not repeat scientific review of archive-backed claims; do not change admission flags based on software checks. No duplicate expensive run or production physics change is implied by this merge.

## Origin profile and initializer provenance — PRs #373, #375 and #377

- **PR #373 — metric-`Lambda` derivative-chain discriminator**, merged at [`ae8f577d7771f3f4774c774bdf1907f39e3531da`](https://github.com/miahpenn/0-Cosmos-engine/commit/ae8f577d7771f3f4774c774bdf1907f39e3531da). The copied-stage observer localizes the large origin response mainly to the radial inverse-metric term in the discrete `Lambda_metric` derivative chain. Its offline counterfactual is attribution only.
- **PR #375 — regular-origin `delta/r^2` profile** at N=80, r_max=40, dr=0.5, r0=0.25: observed cell-0 value `1.253598668e-3` versus the non-authoritative neighbour-fit continuation `5.124079113e-4`. This is one initialized profile signature, not convergence evidence.
- **PR #377 — current-source initializer/moment crosswalk**, merged as [`27856e5ffd912c2f583abe54d1a39cccb9472708`](https://github.com/miahpenn/0-Cosmos-engine/commit/27856e5ffd912c2f583abe54d1a39cccb9472708). [No-evolution run 39067190082 and signed artifact](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/39067190082) and all three standard gates passed. Source/vendor pins matched, first-six profiles were finite, source reconstruction matched B=X^6 within roundoff, and before/after state hashes were identical.
- **Signed Ricci baseline:** the current-source initializer audit reported vendor minus proper-radial TF Ricci `+1.591813076886e-3` at cell 0 and `-2.272956389857e-4` at cell 1. This is a representation comparison, not a verdict on which discrete formula should be selected.

## Existing signed term-by-term crosswalk — reuse, do not duplicate

The requested same-input term observer is already present in `tests/test_native_cmc_explicit_rhs_stage_shadow.py`, live blob `b6728dac899705d95c7447937d1cd7077399b1ab`. Reuse its recorded output from [PR #375 exact-head workflow 39065037181](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/39065037181); its tested file blob is the same as the live observer. The run used N=80 / r_max=40 and saved copied CMC-stage inputs with unchanged before/after digests.

For `stage0_cmc`, using the existing convention-aligned `deltaLambda` split:
- Native-minus-pinned connection trace-free Ricci is `[0, 0, 0, 0]` at cells 0–3; metric/connection/component closures are at roundoff, typically `1e-19`.
- Native-minus-pinned metric trace-free Ricci (equal to the total under the aligned split) is `[-1.612310349454e-3, +2.302234409895e-4, -1.545229615477e-5, -1.127072216105e-6]` at cells 0–3.
- The representations themselves differ: native builds `A=a/X^2` and `R=r*sqrt(b)/X`, then uses parity-aware D1/D2 on those composite profiles and proper-radial curvature. The pinned BSSN expression uses expanded radial/scalar brackets in D1/D2(a,b,X), D1(Lambda), and explicit reference-metric/`chi` terms.
- Native A/areal-radius product-chain residuals are mostly `1e-9`–`1e-10`. The metric-`Lambda` chain witness's radial inverse-metric term is `-2.387995634789e-3` at cell 0; its offline TF-Ricci counterfactual leaves `+1.201e-9` there. This localizes the mismatch to the discrete metric-connection derivative chain, dominated by differentiating `2(1/b-1/a)/r` near the first cell. It does not establish either implementation as correct or authorize a substitute.

The term decomposition is an arithmetic attribution: the two sets of components are representation-specific, not one-to-one physical counterparts. Exact closure validates reconstruction of each expression, not equivalence to the other representation.

## Continuous-origin reference — explicit uncertainty

The default uncharged initializer matches the *model premises* of the historical smooth continuum oracle, but the oracle artifact is source-pinned to `285a2ee0c1a3b97cddeb4519d8e749109b115aab` and was not rerun on current main. At r0=0.25 it reports nominal `0.24999346461587835` with conditional continuous-model enclosure `[0.24999346461512656, 0.24999346502401773]`, against the current discrete point-sampled moment `0.24998041303237156`. Their separation compares continuous analytic derivatives/integration to discrete stencil derivatives and centre-to-centre trapezoids; the enclosure is **not** a bound on the discrete moment error.

The continuous-to-discrete first-half-cell bridge therefore remains **UNKNOWN**. The continuum integral and fitted even-source moment remain sensitivity/counterfactual evidence only. Do not apply them as a discrete correction.

## Next bounded gate

Perform a static algebraic reconciliation of the exact finite-difference `D1(Lambda_metric)` used by the pinned expanded metric bracket against its chain-expanded terms on the already saved same-input arrays. Preserve each actual D1/D2 operation, parity, first-cell `delta/r^2` value and explicit radial term; do not add a second observer or launch a new run merely to duplicate the existing term report. Open a new bounded numerical test only if the derivation exposes a specific missing discriminator. No equation/stencil/source-law/normalization change, new threshold, production promotion, or long resolution/full-horizon campaign.

**Scientific admission remains NOT ADMITTED (`scientific_admission=false`).** Passing software checks does not admit the science or authorize a production physics change.

## Prior readiness snapshot (16 October; retained for provenance only)

> The current overlay above is authoritative for live native-module status. Details below this marker are retained historical context and are superseded where they conflict with the 17 October overlay.

# Prior readiness overlay — snapshot 16 October 2026 UTC (superseded)

> Evidence snapshot reconciled against GitHub main commit `bfcc1b7151f2a1de5997412fa96ac8b43e822b3e` after PR #286 merged. The historical record below the boundary is preserved for provenance; older queue/head/base statements there are historical, not live facts.

## Current engineering state

- **Repository main tip:** `bfcc1b7151f2a1de5997412fa96ac8b43e822b3e`, merge of [PR #286](https://github.com/miahpenn/0-Cosmos-engine/pull/286) (independent total-stress-energy covariant-divergence observer; diagnostic-only). [PR #290](https://github.com/miahpenn/0-Cosmos-engine/pull/290) remains the merged canonical shift-aware formula/control layer.
- **Pinned production source used by Issue #4 diagnostics:** `7f47669a1c0edfafef9fc5f27b2db80840d3f035`; pinned vendor: `d6052d605673ce9d82cdc99b0df79855fa2ea215`. These differ from current repository main by design: recent merges add diagnostic, test, archive and documentation work rather than production evolution changes. Each new run must report diagnostic head plus production/vendor pins.
- **Recent diagnostic-only merges:** [#275](https://github.com/miahpenn/0-Cosmos-engine/pull/275) adds the semi-discrete momentum tangent / primary `A_a`-L3 accounting; [#276](https://github.com/miahpenn/0-Cosmos-engine/pull/276) adds full-grid anisotropic matter-L3 reconstruction; [#281](https://github.com/miahpenn/0-Cosmos-engine/pull/281) audits the Valencia exchange-source lapse coefficient; [#282](https://github.com/miahpenn/0-Cosmos-engine/pull/282) adds signed total-Valencia stage accounting; [#283](https://github.com/miahpenn/0-Cosmos-engine/pull/283) adds analytic origin half-cell control; and [#290](https://github.com/miahpenn/0-Cosmos-engine/pull/290) merges the canonical shift-aware coordinate tensor/divergence helper and analytic/negative controls; [#286](https://github.com/miahpenn/0-Cosmos-engine/pull/286) adds the independently reconstructed total-T divergence observer and parity-aware integrated finite-volume diagnostic.
- **Scientific status:** retain the existing GEAR Library records as the project's scientific-validation foundation. New repository work must be scoped to what it tests (source fidelity, derivation consistency, numerical implementation, provenance, or production-discrete evidence); absence of an external witness is not automatically a failure. Name specific open premises and provenance discrepancies.
- **Scientific admission: NOT ADMITTED.** This remains the existing production-readiness decision, not a claim that the GEAR validation record is absent. Remaining production gates include the complete continuum momentum/Bianchi propagation law, source normalization and exchange provenance, independent total-stress conservation, radiation/cone admissibility, centre regularity and constraint convergence, fixed-areal-radius Misner-Sharp balance, and matched multi-resolution/full-horizon evidence.
- **Production guardrail:** no production equation, coefficient, gauge, boundary, coupling, initializer, floor/clamp, damping, or radiation/cone rule change without a demonstrated discrete-identity failure, explicit derivation and independent review, applicable convergence/conservation evidence, and owner authorization.
- **Coordination:** [Issue #5](https://github.com/miahpenn/0-Cosmos-engine/issues/5) is the cross-agent log, [Issue #135](https://github.com/miahpenn/0-Cosmos-engine/issues/135) the team board, and [Issue #4](https://github.com/miahpenn/0-Cosmos-engine/issues/4) the momentum-constraint investigation. Keep live status synchronized with changing heads/bases/check results.

## Current Issue #4 lane and next gates

Pinned production source: `7f47669a1c0edfafef9fc5f27b2db80840d3f035`; vendor: `d6052d605673ce9d82cdc99b0df79855fa2ea215`.

- **[PR #290 — shift-aware covariant divergence controls](https://github.com/miahpenn/0-Cosmos-engine/pull/290), merged:** canonical tensor/index layer, zero-shift compatibility, regular nonzero-shift flat-Minkowski manufactured control and targeted negative controls. This validates formula/index algebra under analytic derivatives; it does not validate a production nonzero-shift RHS, the conditional exchange-law premise, or full evolved-state conservation.
- **[PR #275 — native signed momentum tangent / L3 accounting](https://github.com/miahpenn/0-Cosmos-engine/pull/275), diagnostic draft:** the native M-tangent work is already substantially implemented: five geometric terms, six current sectors including S, production parity-aware D1, two-sided tangent, closure, and centre/fixed-annulus witnesses. Do not duplicate the tangent diagnostic. Its scope still does not close the Brown/Bianchi continuum propagation oracle or total-stress/exchange/face-flux conservation.
- **[PR #286 — independent total-stress divergence observer](https://github.com/miahpenn/0-Cosmos-engine/pull/286), merged:** merge commit `bfcc1b7151f2a1de5997412fa96ac8b43e822b3e`; tested head `4b6468e140956a04c4125642875beb3489ab05a2`; diagnostic/source/vendor pins `7f47669a1c0edfafef9fc5f27b2db80840d3f035` / `d6052d605673ce9d82cdc99b0df79855fa2ea215`. The merge adds only the diagnostic workflow, focused mathematical tests, and observer (no production/vendor path edits).
- **Exact-head workflow result:** all four substantive checks succeeded on head `4b6468e140956a04c4125642875beb3489ab05a2`: [dedicated divergence](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38969477688), [strict JSON](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38969477797), [lightweight](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38969477641), and [integration/retry](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38969477623). The [dedicated artifact](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38969477688/artifacts/12076920289) is status `completed_diagnostic_only`. ZIP SHA-256 `870401cd70101507398bd2258581206e09460aba7aa2b62a462e2e554df18f94`; report SHA-256 `54ac02778f0d084cb7dc2dacf7a01d9977453e418ed828951991af6d321d5792`. Source/vendor pins and eleven source blobs match; independent total-T projection matches canonical assembly; all profiles are finite; frozen input states are unchanged; production steps advanced = 0. `independent_total_stress_energy_divergence_closed=false` and `scientific_admission=false`.
- **Parity-aware cell-centred vs integrated-FV comparison:** the accepted diagnostic revision applies interpolation of (g(r^2)) to every face for regular profiles (F=r^p g(r^2)), together with Simpson integration of time/source densities and spherical cell measure; the analytic suite includes isotropic and anisotropic controls. Fixed-annulus radial RMS (cell-centred D1 → diagnostic FV) is N=60 `1.744e-9 → 2.428e-10`; N=80 `5.003e-10 → 7.737e-11`; N=120 `1.114e-10 → 1.523e-11`; N=160 `3.735e-11 → 4.808e-12`. The FV comparator reduces this radial annulus residual by about 7–8×. The time-component FV/D1 difference is at or below about `10^-15`.
- **Signed centre witnesses:** at N=160, radial D1 cells 0/1 are `(-4.397e-9, +3.659e-9)`; parity-aware FV cells 0/1 are `(-7.925e-10, -2.820e-10)`. Both centre cells improve in magnitude with this revised operator; keep cells 0 and 1 distinct from the fixed annulus and do not infer a centre convergence order from this one comparison.
- **Conditional time-source discriminator:** on the copied RHS tangent, adding the conditional rest-current source reduces the fixed-annulus time-component residual from about `1.407e-10` to `9.6e-13` (~146×) across N=60/80/120/160. Subtracting the candidate lapse remainder leaves ~`0.8e-16–1.2e-16` RMS, while the opposite-sign control remains about `1.92e-12`. The radial coupling increment is effectively roundoff (`~10^-21`). This is a sign-sensitive conditional discriminator, not acceptance of the assumed exchange law.
- **Interpretation limit and next gate:** the integrated FV observer reconstructs total-T flux from source-pinned cell-centred projections; it is **not** the production per-species HLL face flux. Therefore the factor 7–8 annulus change is operator-pairing sensitivity, not a production conservation proof. The next useful test is tracked in [Issue #292](https://github.com/miahpenn/0-Cosmos-engine/issues/292): compare the total-T diagnostic against the exact pinned production per-species HLL face fluxes and source terms, or derive a matched manufactured identity using that same operator pair. Keep species, scalar and geometric contributions separate; retain signed cells 0/1, fixed annulus, both epsilons, source pins and negative controls. No production physics edit or scientific-admission claim follows from #286.
- **Existing zero-shift three-arm artifact:** [run 38939174153](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38939174153), [artifact 12062810613](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38939174153/artifacts/12062810613). Keep as comparator; avoid rerunning the unchanged expensive matrix. It measures baseline / conditional rest-current-only / joint-source arms on copied frozen states and is not full evolving-state conservation.
- **Native-shift scope:** pinned spherical CMC production sets `beta/B=0`, and the present tangent observer supplies no shift RHS rates. Do not describe an injected nonzero-shift copied state as a native production source-arm test. A separate coordinate-covariance experiment first needs an explicit state/coordinate transform and a derivation of lapse/gauge response plus all time derivatives of the metric components.

- **[PR #285 — Brown/vendor off-constraint propagation](https://github.com/miahpenn/0-Cosmos-engine/pull/285), draft:** head `a93c1db3b6084973b9ea55271e0699ede7e5e3c8`, base SHA `3863492366e64f82796954e44d7acfd85216d0ef`. Existing source-off manufactured-profile artifact reports fourth-order fixed-annulus convergence for N=120–320 and rejects the wrong-sign control, but the N=80 pre-asymptotic failure is retained and the post-result N>=120 filter is a methodological limitation. Keep provisional; refresh and rerun before promotion.
- **Conditional source-law and normalization:** [Issue #210](https://github.com/miahpenn/0-Cosmos-engine/issues/210) must trace density and `kappa = 8*pi*G` / field normalization through the exact archived action, field map, metric signature/potential, metric variation and units. Algebraic consistency under `Q_nu = beta*rho*partial_nu(phi)` does not alone establish the microphysical premise or `beta = -0.04`.

## R&D archive queue — GEAR-10 REV2

- **[Issue #287](https://github.com/miahpenn/0-Cosmos-engine/issues/287) / [PR #289](https://github.com/miahpenn/0-Cosmos-engine/pull/289), draft:** head `497be23d820831d9105d764ec7a39b3d7d687946`, base SHA `3863492366e64f82796954e44d7acfd85216d0ef`. The dedicated R6 workflow [38962652744](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38962652744) and standard workflows [38962652762](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38962652762), [38962652755](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38962652755), and [38962652837](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38962652837) reported success at that head. Refresh its base before treating these as current integration evidence.
- The four-case general R6 integral matrix refines at approximately second order; test-only drag-sign fault-injection arms plateau rather than converge. The artifact records both max-side and sum-of-sides normalization values and preserves the historical wording discrepancy. The corrected REV2 listing is a normalized PDF transcription, not byte-exact recovery of the original native Python file.
- Keep open questions specific: historical max-side versus sum-of-sides normalization provenance; exact pre-correction source-byte recovery; and any explicitly commissioned R1–R5/full six-rung or CAMB/R2 replay. Do not reframe these bounded fidelity/reproducibility tasks as absence of the existing GEAR Library validation record. No production equations changed in this archive lane.

## Other active drafts and merge-gate freshness

These remain open drafts on older bases; prior CI must be revalidated on the current base before merge:
- [#289](https://github.com/miahpenn/0-Cosmos-engine/pull/289): base `3863492366e64f82796954e44d7acfd85216d0ef`; source archive/reproducibility.
- [#280](https://github.com/miahpenn/0-Cosmos-engine/pull/280): base `513a0584f31bae761e6fa5fd650585a022f23fad`; conditional source-projection change; requires explicit source-law premise and independent sign/normalization review.
- [#284](https://github.com/miahpenn/0-Cosmos-engine/pull/284): base `43f8f440deec4eddea0329729184d1611cd9dc96`; analytic regular-centre Ricci calibration.
- [#273](https://github.com/miahpenn/0-Cosmos-engine/pull/273) and [#270](https://github.com/miahpenn/0-Cosmos-engine/pull/270): base `513a0584f31bae761e6fa5fd650585a022f23fad`; homogeneous null control and Lambda off-mode amplitude stress test, respectively.
- **Freshness rule:** green workflows only validate their exact tested head/tree. A base update or subsequent commit requires revalidation. Avoid duplicate long runs where preserved artifacts already answer the question.

## Additional admission blockers

1. **Density/source convention:** resolve Issue #210's archive-to-production mapping for S/D/COSMOS-phi, fluid, and optional electromagnetic contributions.
2. **Radiation/cone admissibility:** a saved-state tangent or consumer-side algebraic correction is not trajectory recovery.
3. **Conservation:** complete fixed-areal-radius Misner-Sharp balance, with boundary fluxes and matter exchange separately accounted.
4. **Full-horizon convergence:** compare matched physical times across resolutions, including centre-adjacent cells and a fixed physical annulus.

## Review and governance

- Keep PR #285 and #286 diagnostic-only until independent reviewers check formulas/signs, source scope, and connection to the coupled system.
- [Issue #112](https://github.com/miahpenn/0-Cosmos-engine/issues/112) remains permanently closed by owner disposition; do not reopen it without explicit owner instruction.
- Keep derivation evidence, analytic controls, production-discrete evidence, historical provenance, and physical interpretation distinct. Preserve failed controls, signed arrays, source pins and assumptions.


## Historical status record (preserved below; superseded where it conflicts with the live overlay above)

# Live engineering readiness snapshot — 15 October 2026 UTC

> **LIVE CORRECTION — refreshed 2026-10-15 05:52 UTC against current `main`.** This overlay is the current engineering/readiness record. Detailed text below the historical marker is preserved as provenance only and must not be treated as the live queue.

**Current main:** 46a7ef22e950ebed68d6779e78a80b4e06bab013 ([merge commit for PR #242](https://github.com/miahpenn/0-Cosmos-engine/commit/46a7ef22e950ebed68d6779e78a80b4e06bab013)).

## Fresh software validation and limits

- PR #236's previous docs head `5087f34604315446135d2f2254256a8ca26f7659` passed all three exact-head workflows: [Lightweight](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688244345), [strict JSON](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688244316), and [retry/integration](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688244352). This status refresh incorporates PR #244's completed manufactured Lambda-parity/off-constraint discriminator; the new docs commit requires its own exact-head checks before review.
- The latest confirmed post-merge Lightweight result before PR #231 was [run 38682890773](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38682890773) on main adf8ab...; it passed repository tests and the bounded N=40 one-step production smoke. A fresh full validation of merge 6c3fef9 / 3971d9a has not been confirmed here.
- PR #231 merged test/workflow-only manufactured Ricci-oracle changes in 6c3fef9. Its three standard exact-head PR workflows passed; the specialized source-pin/scope check intentionally skipped capture because no audit script, engine, or vendor source changed. No new production Ricci artifact was produced.
- PR #241 fixed disabled bridge dry-run status: UNKNOWN remains explicit; it is non-blocking only in dry-run, while live-delivery stale/invalid attempts remain fail-closed. No Slack delivery or ledger reservation was enabled by that fix.

## Current review and scientific queue

- **PR #218 / Issue #4 — centre Ricci diagnostic is now merged.** Main commit 3971d9a adds only four diagnostic/test files: current-main Ricci workflow, audit script, manufactured constant-curvature/parity tests, and research note. Production engine/vendor files were not changed. The source-pinned capture remains at anchor 285a2ee0c1a3b97cddeb4519d8e749109b115aab and vendor d6052d605673ce9d82cdc99b0df79855fa2ea215. It reports first-cell vendor-minus-proper-radial TF-Ricci gap around +1.59e-3 at N=60/80/120; fixed coordinate-annulus gap falls to 3.41e-7 at N=120. This localizes centre-cell formula/stencil compatibility but does not establish which representation is wrong or prove continuum convergence. No current-main post-merge scientific campaign was run.
- **PR #231 — manufactured nonzero Ricci oracle is merged** (6c3fef9). The synthetic geometry uses determinant-consistent BSSN variables a=q^(-4/3), b=q^(2/3), X=q^(-2/3), preserving proper distance and areal radius. Signed first-two-cell TF-Ricci/r² values are checked against stable analytic limit 2 c3², plus annulus, sign, constant-curvature and parity controls. This improves diagnostic-test validity; it does not fix the production centre discrepancy.
- **PR #244 — high-resolution centre Ricci diagnostic, draft.** Latest exact head `7df326feccf465203339738f7bd3ac01b6967a6c`, base/main `46a7ef22e950ebed68d6779e78a80b4e06bab013`. All three standard exact-head workflows passed: [Lightweight](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688521814), [strict JSON](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688521821), and [retry/integration](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688521822). The exact-head source-pinned no-evolution audit also passed: [run 38688518260](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688518260), [artifact 11951355376](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38688518260/artifacts/11951355376), ZIP SHA-256 `fa83fe9394c037a72f1855a02576d0cdd2abb81518735a308ad49dce361212b3`. The artifact's `report.json`, `profiles.csv`, and `profiles.npz` hashes match its manifest; all 11 engine-source blob pins and vendor `d6052d605673ce9d82cdc99b0df79855fa2ea215` match anchor `285a2ee0c1a3b97cddeb4519d8e749109b115aab`; no engine/vendor/dependency diff, finite profiles, unchanged states, zero evolution steps, and no errors.

  - **Production-profile baseline:** at N=160/240/320, the signed cell-0 vendor-minus-direct TF-Ricci gap is `+1.591813e-3 / +1.590029e-3 / +1.589416e-3`; the fixed `5 ≤ r ≤ 10` annulus gap decreases `8.87e-8 → 1.89e-8 → 6.19e-9`. This localizes the mismatch at the centre without identifying the faulty representation.
  - **Offline Lambda chain-rule counterfactual:** changing only the diagnostic derivative of the metric-defined Lambda reduces full-grid maximum gaps to `2.4497e-10 / 5.0557e-11 / 1.6250e-11`; fixed-annulus gaps to `7.76e-12 / 1.63e-12 / 5.21e-13`. This supports a discrete product/chain-rule closure mismatch on the initialized slice, but it does not authorize replacing independently evolved production BSSN Lambda.
  - **Frozen-source half-cell / combined controls:** the half-cell correction alone leaves a residual near `−1.85e-4` (cell 0) and `+8.4e-5` (cell 1). Composing half-cell and chain-rule substitutions on a copied metric leaves cell-0 gaps `−1.490857e-9 / −6.062155e-10 / −3.292417e-10`. This is not a self-consistent initializer solve or an evolved-stability proof.
  - **Manufactured Lambda parity / off-constraint discriminator:** two smooth-even determinant-one metrics were checked with continuum Lambda, discrete metric-derived Lambda, a smooth-odd off-constraint perturbation, and a separate even-offset negative control. For regular continuum/discrete arms, cell-0 gaps decrease approximately as `r₀²`: q1 `1.067e-7 → 4.741e-8 → 2.667e-8` and q2 `5.333e-8 → 2.370e-8 → 1.333e-8` (N=160/240/320); gap/r² stays nearly constant and fixed-annulus gaps decrease. The odd off-constraint arm preserves parity but retains centre gaps around `+1.33e-5` (q1) and `−9.95e-6` (q2) by N=320; annulus gaps remain several `10⁻⁶`. The even-offset negative control has a stronger centre/r² response. The metric and direct-Ricci witness are held fixed across arms, so only Lambda changes.
  - **Disposition:** this is a source-pinned, zero-evolution operator-sensitivity study, not a unique production-defect proof or a production-fix proposal. Keep #244 draft pending distinct independent review of the signed operator/parity results and off-constraint principal structure. No production/vendor equations or source laws changed; scientific admission remains **NOT ADMITTED**.
- **PR #242 — fifth-order regular-centre c5 oracle, now merged test-only** at main merge commit `46a7ef22e950ebed68d6779e78a80b4e06bab013`. Its latest head `7bfb5f051eca4bb923e5c2f90f4c13640f7bb274` passed the three standard workflows and specialized source/scope check; the specialized capture correctly skipped for a test-only diff. The analytic continuum c5 identity remains distinct from the expected discrete five-point correction `D4[R]=R'−4*c5*h⁴`. This merge adds no production/vendor physics change, does not determine which route causes the real initialized-profile discrepancy, and is not scientific admission.
- **PR #243 — duplicate c5 test branch.** Closed without merge to keep one canonical lane in PR #242; no production or main-branch change came from it.
- **PR #236 — live readiness snapshot:** this docs-only patch is being refreshed directly onto current main `46a7ef22e950ebed68d6779e78a80b4e06bab013` and now includes the latest #244 manufactured parity findings above. Its updated commit must pass its own exact-head workflows before owner review.
- **PR #221 — freshness-aware communication protocol:** still an open draft with stale base 7860d11... and previously reported mergeability false. Refresh/revalidate before review.
- **PR #240 / GEAR 69/70B:** merged independent verification confirms conditional single-phi perturbative structure, but converged coefficient C=1.443200449744 differs from stated GEAR-69 target 1.443222. Reconcile source discrepancy; do not fit it away. This does not derive production S/D/phi normalization.
- **Issue #210 remains open:** the primary covariant action/metric variation fixing S/D/phi stress-energy normalization and archive-versus-production density convention has not been recovered. Existing notes and the single-phi derivation do not determine the production S/D prefactor. Do not change normalization, coupling or production source laws from tests alone.
- **Bridge / Issue #222:** PRs #238 and #241 are merged, but live delivery remains disabled. Independent security review and owner-controlled synthetic-only workflow_dispatch proof are required before any live configuration decision.
- **Issue #112 remains closed permanently per owner direction.** Do not reopen or repeatedly resurface it. Closure does not independently prove native branch protection or authorize governance changes.

## Admission boundary

**Scientific admission: NOT ADMITTED.** Remaining gates include centre regularity and momentum/constraint propagation; radiation-cone and outer-continuation admissibility; fixed-areal-radius Misner–Sharp balance; traceable primary action and consistent density convention; and multi-resolution/full-horizon convergence. Avoid a long campaign until a bounded discriminator establishes a specific failing identity and the next owner/reviewer gate is met.


**HISTORICAL snapshot timestamp:** 2026-10-15 02:45 UTC. The recorded `main` SHA `7860d11cd49ea3a3317d01ef1f4f4950c4db80b8` is historical; it is superseded by the live correction above.

> **Production scientific admission: NOT ADMITTED.** This live engineering/governance overlay precedes the detailed EM and historical research reports, which are preserved below for provenance. Passing software checks or a bounded smoke is not scientific admission.

## Current source and bounded software evidence

- The latest recorded main-head bounded regression and one-step production smoke passed in [run 38665689620](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38665689620). Campaign and zero-star jobs were skipped; this is not a full campaign or long-horizon result.
- **Qualified promotion helper:** [draft PR #216](https://github.com/miahpenn/0-Cosmos-engine/pull/216), current candidate head `349940c5cf87b3a1c05d5d465377a281c27af06f`, exact base/main `7860d11cd49ea3a3317d01ef1f4f4950c4db80b8`.
- All three latest workflows on that exact PR head/base succeeded, with **598 tests in each**:
  - [Strict JSON residual reporting](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38672229390)
  - [Integrated retry workflow](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38672229250)
  - [Lightweight validation + bounded production smoke](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38672229414) — one-step smoke passed.
- The candidate now tests check-suite/PR/head/base association and selects same-name check runs by latest start/creation timestamp before using attempt number as a tie-breaker. An executable regression asserts that an older successful attempt 2 cannot outrank a newer failed attempt 1. The additional mocked `checkGate` cases are integrated on #216; the older stacked [PR #223](https://github.com/miahpenn/0-Cosmos-engine/pull/223) was closed as superseded. These are software-gate results, not a new numerical campaign.
- **Automation is not active:** #216 remains draft and unmerged. Exact-head CI does not replace the remaining human and governance gates below.

## Promotion / governance blockers — do not silently clear

1. **Independent security review is outstanding.** A distinct human/security reviewer must review the privileged `pull_request_target` workflow before activation.
2. **Native enforcement is unverified.** The latest available audit reported no active rulesets/branch protection through the accessible API; the classic protection-details endpoint was not readable by the integration. A repository owner/admin must verify effective settings and record a harmless blocked-merge negative test.
3. **The helper is not a complete enforcement boundary.** GitHub's merge API can assert the expected PR head SHA but cannot atomically lock the `main` base SHA. The workflow-wide concurrency group does not serialize manual merges or direct writes. Before activation, use effective native protection/merge-queue controls covering all writers, or obtain an explicitly reviewed and accepted alternative; direct writes can bypass a PR-only helper.

## Scientific admission remains blocked

Centre regularity and momentum/constraint propagation, radiation-cone/outer-continuation admissibility, fixed-areal-radius Misner–Sharp conservation, the COSMOS/local density convention ([Issue #210](https://github.com/miahpenn/0-Cosmos-engine/issues/210)), and multi-resolution/full-horizon convergence remain open. Keep diagnostic and research-only work separate from production physics.

## Next actions

- Keep [PR #216](https://github.com/miahpenn/0-Cosmos-engine/pull/216) draft/inactive until a distinct human/security review and owner/admin governance verification are recorded.
- Resolve the native branch/ruleset and non-atomic base-SHA controls; do not describe the qualification helper as equivalent to branch protection.
- Continue from pinned evidence and ownership in [Issue #135](https://github.com/miahpenn/0-Cosmos-engine/issues/135) and [Issue #5](https://github.com/miahpenn/0-Cosmos-engine/issues/5). Do not repeat expensive campaigns absent a specific source-pinned discriminator.

---

# Current EM disposition — 14 October 2026 UTC (live-main refresh; historical snapshots remain below)

## Live-main update — 14 October 2026 UTC

**Engine/test validation baseline for the results below:** `ee63d1d195dbdce6962c482e9866528463650e29` ([commit](https://github.com/miahpenn/0-Cosmos-engine/commit/ee63d1d195dbdce6962c482e9866528463650e29)). Its main-head software validation [run 38646121743](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38646121743) completed successfully: **575 tests passed**, the explicit curved-slice EM exchange discriminator passed, and the N=40 one-step smoke emitted `PRODUCTION_STEP_SMOKE_PASS`. The later [PR #203](https://github.com/miahpenn/0-Cosmos-engine/pull/203) synchronized this status record without changing engine/test/vendor sources. These are bounded software and diagnostic results, not scientific admission.

The opt-in radial-Maxwell research path from [PR #176](https://github.com/miahpenn/0-Cosmos-engine/pull/176) remains explicitly gated: ordinary/default runs stay EM-off unless both `radial_maxwell_charge_to_mass` and the separate `charged_dust_density_profile` are supplied. No existing GEAR species is assigned charge by inference.

### Merged diagnostic evidence

- [PR #152](https://github.com/miahpenn/0-Cosmos-engine/pull/152) added a source-agnostic, stage-local face-enclosed-charge continuity kernel; this is not by itself a selected physical carrier/current law.
- [PR #180](https://github.com/miahpenn/0-Cosmos-engine/pull/180) added the curved-slice, same-stage EM exchange discriminator. On current main, run 38646121743 reported relative residuals `1.3021339e-3`, `3.8289303e-4`, and `1.0301764e-4` at N=24/48/96, with refinement ratios `3.4008` and `3.7168`. Reversing the Lorentz-power sign produces a relative residual near 1. This supports the tested sign pairing in the bounded one-step, zero-shift setup; it does not establish full energy conservation.
- [PR #182](https://github.com/miahpenn/0-Cosmos-engine/pull/182) added a live-RHS regression showing actual stage-local Lorentz energy/momentum arrays are injected once into the separate charged-dust RHS at start and predictor stages, while rest-mass RHS remains unchanged.
- [PR #184](https://github.com/miahpenn/0-Cosmos-engine/pull/184) added the opt-in joined EM/matter/Misner–Sharp ledger and an independent fixed-radius recomputation. Its report is diagnostic accounting, not a proof of a global conserved energy in dynamical spacetime.
- [PR #191](https://github.com/miahpenn/0-Cosmos-engine/pull/191) is **merged**, not draft. Its exact-head joined-ledger run [38639255027](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38639255027) recorded 500 passing tests and a raw-operand artifact [11930150204](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38639255027/artifacts/11930150204), ZIP SHA-256 `e3dbe45eadfbb6203d5202358ca0563cfad81fc9f24c24f8727168e199281293`. At N=48 and matched predictor time t=0.02, signed face/cell pairing was `-5.63362e-13`, `-5.08081e-13`, and `-4.81732e-13` for CFL 0.01/0.005/0.0025; the final N=48/CFL=0.0025 predictor pairing was `-6.81805e-13`. The maximum cell-current versus adjacent-face-average gap was about 0.345–0.350% of peak face-current magnitude. These measurements isolate a discrete operator question; they do not select a physical current law.
- [PR #198](https://github.com/miahpenn/0-Cosmos-engine/pull/198) is also **merged**. The new [EM stress-to-geometry feedback note](https://github.com/miahpenn/0-Cosmos-engine/blob/main/docs/RESEARCH_EM_STRESS_GEOMETRY_FEEDBACK.md) records a stage-local primary-L3 witness: the electromagnetic stress projection contributes `dK = 8*pi*alpha*rho_EM` and `dAa = (32*pi/3)*alpha*rho_EM` for the implemented radial-electric stress convention. This confirms direct source accounting under the engine's conventions; it does not show that curvature feedback closes the measured energy remainder.

### Admission boundary and next gate

The bounded current-main EM probe uses q/m=0 versus q/m=0.25 at N=24/48/96 through t=0.03. Recomputed Gauss-shell residuals are approximately `1.11e-16`, `7.63e-17`, and `7.20e-17` for the charged arm, demonstrating roundoff-level closure of that shell diagnostic over this short horizon only.

The full field + charged-matter + evolving-geometry/fixed-areal-radius energy identity remains **OPEN**. Keep the outer charge-tangent summand distinct from physical Poynting flux; keep metric-weight tangent, charged-dust boundary flux, Lorentz power and Misner–Sharp terms separately signed and count each exactly once. The N=48 fixed-R charged-minus-neutral remainder is O(10^-8), distinct from the O(10^-13) local EM pairing.

The current next step is the already-claimed, bounded research task to derive the discrete EM face-work interface from the existing energy functional ([Issue #5 handoff](https://github.com/miahpenn/0-Cosmos-engine/issues/5#issuecomment-6179831372)). Coordinate with that active lane instead of duplicating it. **Scientific disposition remains research-only / NOT ADMITTED.** Do not change production equations, defaults, carrier assumptions, normalizations or physical-residual tolerances from these diagnostics alone.

## Owner-directed opt-in radial-Maxwell integration now on `main`

**Merged:** [PR #176](https://github.com/miahpenn/0-Cosmos-engine/pull/176), merge commit `0c1d4679bd05b73491c692277127fc091f24dac4`, based on prior `main` `1f868e537d59b3195778fa6fdc6f745da9d339d9`. This adds the explicitly opt-in research radial-Maxwell state, separate charged-dust carrier path, campaign configuration, stage/accepted-state witnesses, checkpoint evidence and multi-step regression. No GEAR archive equation or pre-existing species is assigned charge by inference.

### How to exercise it

Use the canonical `CampaignConfig` with **both** `radial_maxwell_charge_to_mass` and `charged_dust_density_profile` explicitly set. The profile is a sequence of `(radius, rest_density)` knots spanning exactly `[0, r_max]`. The feature uses the declared research convention Gaussian units with `c=1`; `q/m` and the density profile are caller inputs, not values derived from GEAR. When both inputs are omitted, the default campaign/kernel path remains EM-off and preserves its old initialization call shape.

### Exact software evidence

- Candidate head `edf954c5c112ecf1a9b63546d878e32f1217624e` passed the three main-target stable workflows with **381 tests each**: [lightweight run 38470442868](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38470442868), [strict JSON run 38470442894](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38470442894), and [integrated retry run 38470442934](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38470442934).
- The bounded feature-on N=24 campaign regression reached three accepted steps to `t=0.03`; it wrote checkpoints at `t=0.01/0.02/0.03`, observed nonzero interactions across the charged carrier, other evolved sectors and actual geometry-stage EM consumers, and independently recomputed checkpoint Gauss-shell residuals from saved Q faces, `q/m`, `dr` and carrier rest state.
- Post-merge `main` validation is green after the feature merge and test hardening: [run 38471383842](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38471383842) on merge commit `0c1d4679bd05b73491c692277127fc091f24dac4` passed **381 tests** plus `PRODUCTION_STEP_SMOKE_PASS` at N=40, t=0.03; subsequent current-main test-only hardening [run 38472105378](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38472105378) on `007a92366ad9d6260b2f2db3a22bdfb7954d10a6` also passed **381 tests** and the same smoke.
- The final V5.5 numerical campaign and worldtube-radius scaling workflows were skipped by path filters. They are not evidence of long-horizon EM behavior.


### Quantitative short-horizon behavior probe — now in main

**Merged:** [PR #178](https://github.com/miahpenn/0-Cosmos-engine/pull/178), merge commit `0fc6e3b0cbb7c3310d2f86155486f7b598920ff9`. The report-only test was hardened to use the same 64-epsilon, per-shell operand-scaled Gauss residual bound as the #177 checkpoint regression. Exact test head `d5cab18a72421e410cd9d31cb7e8c27032ecd66b` passed all three stable workflows: [lightweight 38472367879](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38472367879) (**382 passed** plus baseline smoke), [strict JSON 38472367842](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38472367842), and [integrated retry 38472367963](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38472367963). The paired arms ran neutral (`q/m=0`) and charged (`q/m=0.25`) at N=24/48/96, r_max=24, t=0.03, with the same explicit separate charged-dust profile (`2e-5` across the radial domain). The test emits quantitative measurements to CI logs/step summary; it changes no engine equation or default behavior.

Post-merge validation on the merged main tree also passed: [main lightweight run 38472527916](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38472527916), on commit `0fc6e3b0cbb7c3310d2f86155486f7b598920ff9`, reports **382 tests passed**, `PRODUCTION_STEP_SMOKE_PASS` at N=40/t=0.03, and includes the same quantitative EM-on report in the run log. The subsequent status-document commit changes no code or test.

| N | steps to t=0.03 | outer Q, charged | max electric field magnitude | max EM energy density | max Lorentz momentum source | max recomputed Gauss-shell residual |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 3 | 0.2903484101 | 4.9406e-4 | 9.7124e-9 | 1.3738e-6 | 1.11e-16 |
| 48 | 6 | 0.2904428601 | 4.9898e-4 | 9.9067e-9 | 1.4172e-6 | 7.63e-17 |
| 96 | 12 | 0.2904664731 | 5.0152e-4 | 1.0008e-8 | 1.4395e-6 | 7.20e-17 |

The q/m=0 arm produces exactly zero field, enclosed charge, current and Lorentz sources. The charged arm yields a nonzero field and force with shell Gauss residual at float64 roundoff. At this short horizon, charged-minus-neutral full-grid Hamiltonian maxima differ by `+3.05e-9`, `+1.71e-10`, `-2.08e-9` at N=24/48/96; momentum-max differences are `8.51e-10`, `1.10e-9`, `1.59e-9`. Absolute connection maxima at t=0.03 grow from `4.80e-6` (N=24) to `1.87e-5` (N=96). These are early-time observations only—not evidence of long-time stability, constraint convergence, or full donor+field+gravity conservation. Full structured readings are on [Issue #5](https://github.com/miahpenn/0-Cosmos-engine/issues/5#issuecomment-6155762848) and [team board #135](https://github.com/miahpenn/0-Cosmos-engine/issues/135#issuecomment-6155763536).
### Research status and admission boundary

The extension is **on `main` and executable only by explicit opt-in**, but it remains `research_only_not_admitted`. No assertion is made that the GEAR archive derives the chosen charged-dust carrier/action or caller-specified `q/m`; field-to-engine normalization and physical initial/boundary prescriptions remain open. The current bounded interaction test is one resolution and a short horizon; it does not establish nonzero-shift coupling, full donor+field+gravity conservation, load-and-resume equivalence, spatial/time convergence, complete initial/evolved H/M/connection/centre closure, the outer-radiation continuation gate, or scientific admission.

Keep all research inputs explicit. Do not make EM a universal default, infer charge on existing GEAR variables, relabel a passing software suite as physics validation, relax radiation guards, or promote a production capability until the separate admission witnesses are closed.

---
# Build Status — 2026-10-13

## Current-main snapshot — after canonical stress-projection merge and EM research updates (13 October 2026 UTC)

**Implementation base audited for this status:** `a758454df6399c0fd4225a986472387d2d99fe73` (main immediately after PR #148 and before this documentation-only status update). **Physics/numerical-kernel baseline:** `bfbe59c5dc844ce0ee365fdfcdc963dfd681d403`; main additionally carries PR #148's structural adapter change in `engine/stress_energy.py`, but that refactor changes no evolution equation, physical source, gauge, boundary, vendor pin, campaign parameter, or GEAR archive. **Post-merge current-main validation:** [lightweight run 38451114850](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38451114850) completed successfully on this exact main SHA: 371 tests passed and the bounded N=40 production one-step smoke reached `t=0.03`. This is a software/smoke result, not a full scientific campaign.

### Canonical stress projection and branch hygiene

- **Merged: [PR #148](https://github.com/miahpenn/0-Cosmos-engine/pull/148).** `stress_energy.assemble_total_stress_energy` adapts the existing `v55_matter.total_matter_projection` output once, preserving the `TotalStressEnergy` component API. Its tested head passed all three stable workflows (371 tests each): [lightweight 38449988967](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38449988967), [strict JSON 38449988958](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38449988958), and [integrated retry 38449989048](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38449989048).
- **Closed duplicate: [PR #147](https://github.com/miahpenn/0-Cosmos-engine/pull/147).** It overlapped #148 and was closed unmerged after main advanced; no force merge or main rewrite was performed. Continue from live main, not the closed branch.
- The open-PR queue changes frequently; re-query live state before promotion rather than relying on a stored count.

### Electromagnetism — current disposition

- **Already merged, research-only:** [PR #136](https://github.com/miahpenn/0-Cosmos-engine/pull/136) projection/consumer preflight; [PR #144](https://github.com/miahpenn/0-Cosmos-engine/pull/144) flat/curved and frozen-metric radial Coulomb/Gauss references; [PR #145](https://github.com/miahpenn/0-Cosmos-engine/pull/145) synthetic consumer-gain checks at true RHS-entry stages; [PR #148](https://github.com/miahpenn/0-Cosmos-engine/pull/148) shared stress-projection adapter.
- **Still absent from the active production runtime:** Maxwell field evolution/state, a selected charge carrier/current constitutive law, a reciprocal Lorentz-force injection, an electromagnetic stress contribution, and a field-to-engine physical normalization/initial-boundary prescription.
- **Active research candidates, not production coupling:** [PR #149](https://github.com/miahpenn/0-Cosmos-engine/pull/149) makes unsupported `radial_maxwell` capability explicitly false by default; [PR #152](https://github.com/miahpenn/0-Cosmos-engine/pull/152) implements a source-agnostic face-enclosed-charge continuity kernel; [PR #153](https://github.com/miahpenn/0-Cosmos-engine/pull/153) refreshes the literature/source map against live main; [PR #154](https://github.com/miahpenn/0-Cosmos-engine/pull/154) cross-checks the conditional Eulerian Lorentz-source convention. Exact-head software checks are recorded in those PR conversations. They require independent review and must not be described as a coupled Maxwell trajectory.
- **Candidate carrier study, not a project decision:** [PR #155](https://github.com/miahpenn/0-Cosmos-engine/pull/155) tests a separate conventional charged-dust current closure with caller-supplied `q/m`; it does not assign charge to an existing GEAR species or connect a helper to production. Latest head `df37da4f2686e685d3d82ea9530189ae729464b1` passed all three stable workflows (**389 tests each**, with N=40 `t=0.03` smoke). This validates the research helper only, not authorization of the carrier model; PR remains draft pending independent equation review and model-owner decision.
- **E2 opt-in projection candidate:** [PR #157](https://github.com/miahpenn/0-Cosmos-engine/pull/157) carries an already consumer-normalized `electromagnetic_projection` through the canonical stress projection, geometry L3, Lambda, CMC and outer-boundary consumers. The default is `None`, no Maxwell field/current state is added, and it does not choose units or a carrier. Latest head `7222db4907f6974fffd7c2e3a5eb59395fb2927e` passed all three stable workflows (**377 tests each**, with N=40 `t=0.03` smoke). Keep it draft pending independent exactly-once/API review and the E3 physical-model decision.
- **Carrier/action research note:** [PR #158](https://github.com/miahpenn/0-Cosmos-engine/pull/158) compares the archive boundary with external literature and distinguishes a separately specified charged-matter extension from a new U(1)-charged complex scalar. It selects no carrier for GEAR and changes no runtime physics. Verify its exact current-head checks and independent review before promotion.
- **E2 coordination:** the shared board records the claim and limits for this seam ([Issue #5 entry](https://github.com/miahpenn/0-Cosmos-engine/issues/5#issuecomment-6153190614)). PR #157 is the active candidate; coordinate with its owner rather than opening a parallel implementation. The default path must remain unchanged until model/action/units gates are approved and tests demonstrate parity and exactly-once contribution.
- **Model-origin gate remains open:** the canonical GEAR inventory does not specify an EM sector or charge carrier. Open D-energy-to-matter and local-to-global-source bridges do not authorize charge generation; do not infer charge on baryons, radiation, S, D, or `phi`. The owner must explicitly select or defer the carrier/current law, matter-current action/sign, field representation, units, and initial/boundary data.
- **Exact-head evidence, distinct review still pending:** #149's cited head passed 371 tests per workflow; #152's corrected head passed 389; #153's current-main documentation head passed 371; #154's corrected source-convention head passed 383; #155's latest charged-dust research head passed 389; #157's current optional projection head passed 377. These are distinct tests/heads for research code, not production Maxwell evidence. Recheck current SHAs before promotion; independent review and the physical model gates remain open.

### Production readiness and governance

- **Scientific admission: NOT ADMITTED.** Radiation continuation and multi-resolution convergence, centre regularity and H/M/connection constraints, fixed-areal-radius Misner–Sharp balance, and scalar–DM equation/source review remain separate open gates. A passing test suite or one-step smoke is not scientific admission.
- **Main branch protection is disabled on the latest live check:** GitHub reports `protected=false`, required-status enforcement off, and no repository rulesets. Owner/admin action is required to enforce reviews and intended CI checks, followed by a verification/blocked-merge test.
- **Coordination:** use [Issue #5 — SI cross-agent board](https://github.com/miahpenn/0-Cosmos-engine/issues/5), read the latest messages before work, and record branch/head, exact workflow result, scope and limits after each bounded task.

---

## Historical engineering snapshot — 2026-10-13 17:20 UTC (superseded by this current-main snapshot)

**Last non-status main commit before this status refresh:** `f7034cefaa4ca3eb7d3f4fa7eb7281af59cb5211` (merged PR #122; source-pinned radiation/constraint report and CSV evidence only). **Production source baseline:** `bfbe59c5dc844ce0ee365fdfcdc963dfd681d403` (last production-source promotion; PR #131; production engine/vendor/physics source is unchanged by #122/#136/#137/#139/#141). Current-source-tree software validation [run 38437180218](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38437180218) on the immediate parent `592d0fc06654ebd95be78b2b61d71fce23bc4696` passed **320 tests** and the bounded N=40 one-step smoke to `t=0.03`; #122 adds only evidence Markdown/CSVs on top of that tree, so the production/test tree is unchanged. PR #141 removed only `.chatgpt-write-test.md` and two byte-identical duplicate test files (their Git blobs matched retained canonical tests); PR #136 added only research-only EM preflight tests. Campaign/zero-star/worldtube jobs were skipped by the current `push.paths` filters; this is not a scientific-campaign result.

### Recent qualified promotions

- **[PR #124 — run the three stable CI workflows on every pull request](https://github.com/miahpenn/0-Cosmos-engine/pull/124), merge `c7a57482902df460343ba50b1c286f32514cfa7f`.** Removes only `pull_request.paths` filters from lightweight, strict JSON and integrated retry. The existing push filters and job bodies stayed unchanged. This fixes skipped PR-check triggering; it does not itself configure required branch-protection checks.
- **[PR #128 — reject overflowing JSON evidence numbers](https://github.com/miahpenn/0-Cosmos-engine/pull/128), merge `60ee4554f14f8f6ea9d23863729f6cde1300d77f`.** The common evidence parser rejects syntactically valid exponent tokens that convert to `inf`/`-inf`; six regressions cover unchecked fields in summary, ledger and retry evidence.
- **[PR #116 — fail closed on invalid CMC proper-volume weights](https://github.com/miahpenn/0-Cosmos-engine/pull/116), merge `5426d31dd9060141ba3300e2fd3a12aa86ed60f2`.** Validates grid/metric/weight inputs before CMC consumers and checks separate L2/L3 K-RHS shapes/finiteness before summing. No CMC equation or physical source changed.
- **[PR #127 — preserve the solved radiation velocity norm](https://github.com/miahpenn/0-Cosmos-engine/pull/127), merge `faf8b81f3b27666d3401b51fc04ab4b9b8c52c7c`.** Makes the radiation pressure residual energy-relative and keeps the inversion's solved `v²` rather than recomputing it from a rounded coordinate velocity. The strict `E > |S|` rule remains unchanged.
- **[PR #130 — propagate solved `v²` through flux and shifted tensor products](https://github.com/miahpenn/0-Cosmos-engine/pull/130), merge `86010d095a90c94d53eb39043b63fcffc386cb2d`.** Keeps `_valencia_flux`, `_radiation_flux`, `stress_tensor_contravariant` and `mixed_flux` consistent with the preserved norm. This is algebraic representation consistency, not a new physical law.
- **[PR #131 — pin the binary64 flux-rounding regression](https://github.com/miahpenn/0-Cosmos-engine/pull/131), merge `bfbe59c5dc844ce0ee365fdfcdc963dfd681d403`.** Test-only. Includes zero/nonzero-shift coverage and a density-rescaled fixture that proves the legacy rounded `S_r*v_r` result differs from the preserved-norm expression after final float64 rounding. The first fixture scale failed to discriminate; a corrected scale then passed all three applicable exact-head workflows (356 tests each).
- **[PR #141 — remove repository write probe and identical test duplicates](https://github.com/miahpenn/0-Cosmos-engine/pull/141), merge `2b96c5b2df5d72578520f99b8881a8bb075d3cc2`.** Deletes only the unused `.chatgpt-write-test.md` note and two test files whose Git blob SHA exactly matched retained canonical tests. No engine/source/unique assertion/physics/campaign change. Exact merged-tree lightweight [38436620041](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38436620041) passed 317 tests and N=40 smoke; the lower count is from duplicate cases no longer being executed twice.
- **[PR #136 — combined research-only EM preflight suite](https://github.com/miahpenn/0-Cosmos-engine/pull/136), merge `592d0fc06654ebd95be78b2b61d71fce23bc4696`.** Adds two research-only test files for E0 projection parity and symbolic radial-electric consumer gain; the three exact-head stable PR workflows passed (lightweight [38433869059](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38433869059), strict JSON [38433868976](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38433868976), integrated retry [38433868993](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38433868993)). This is not Maxwell evolution, a selected charge/current law, or normalization.
- **[PR #122 — radiation/constraint evidence reconciliation](https://github.com/miahpenn/0-Cosmos-engine/pull/122), merge `f7034cefaa4ca3eb7d3f4fa7eb7281af59cb5211`.** Five evidence/report/CSV files only. Exact-head lightweight [38434108105](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38434108105), strict JSON [38434107854](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38434107854), and integrated retry [38434107673](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38434107673) passed. Records 27/27 saved accepted-state tangents negative and downstream-only Cdot delta at roundoff scale; no new trajectory or admission result.

These promotions improve evidence integrity, numerical fail-closed behavior and consistency of near-cone primitive consumers. They do **not** establish a convergent or scientifically admitted trajectory.

### Exact-head software evidence

- PR #116 refreshed candidate head `2775712cfc24fd99a70db042d669da155f7e3383`: three workflows, **340 tests each** — lightweight [38428811891](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38428811891), strict JSON [38428811916](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38428811916), integrated retry [38428811886](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38428811886).
- PR #127 exact tested head `5d2bda38b7172d3dee22ee5cd37eee7855f2a5ba`: four workflows, **353 tests each** — lightweight [38430157937](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430157937), strict JSON [38430157952](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430157952), integrated retry [38430158033](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430158033), direct RHS [38430157929](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430157929).
- PR #130 exact tested head `ece35e1f1066b7d3e1c4733cf34b4fb83bc28a35`: four workflows, **354 tests each** — lightweight [38430967360](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430967360), strict JSON [38430967292](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430967292), integrated retry [38430967422](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430967422), direct RHS [38430967404](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38430967404).
- PR #131 exact tested head `5c5c7cba9253bac072b6d05aec9f98a5771e1c23`: three applicable workflows, **356 tests each** — lightweight [38431806877](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38431806877), strict JSON [38431806868](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38431806868), integrated retry [38431806965](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38431806965). It changed only a test file; the dedicated direct-RHS workflow did not trigger, but its test is included in the full repository suite.

### Current radiation and constraint evidence

- The checksummed #61 N=80 replay and source-pinned offline joins remain the baseline. On outer cell 79, accepted state + accepted metric gives `|S|/E = 0.998857696555`; putting that same conserved state on the first rejected predictor metric gives `1.006073578641`, while putting predictor conserved variables on the accepted metric gives `0.993226051837`; the combined actual predictor is `1.000401250166`. The immediate crossing is metric-dominated in this factorization, but that does not establish why the accumulated geometry reaches this state.
- The saved-state energy-face-flux identity is `F_E = alpha*gamma_rr_inv*U_r - beta*U_E`. Before PR #127, the archived outer flux was `2.8454937981219525e-4` versus the conserved-state identity `3.082618281298782e-4`, because a one-ULP `v²` round-trip changed `W²` near the cone. PRs #127/#130 correct the representation through the flux, stress and projection consumers without relaxing admissibility.
- The post-#127/#130 current-consumer frozen-state audit is now complete on the checksummed #61 replay: exact-key joins cover 27 saved accepted-state RHS/geometry stages, and the cone tangent remains negative in 27/27. It ranges from `Cdot_total = -1.2010510e-5` to `-1.3546275e-5` as the outer ratio approaches `0.9999999999999998`; a paired calculation changing only the downstream quadratic products alters the tangent by at most `1.63e-19`, so that consumer rewrite alone does not reverse the tendency. See [PR #122](https://github.com/miahpenn/0-Cosmos-engine/pull/122) and the [27-row exact-join CSV](https://github.com/miahpenn/0-Cosmos-engine/blob/435712e9d09bcdcfdf9c1fdcb38c715c91f722f1/diagnostics/radiation_accepted_state_tangent_current_consumers_2026-10-13.csv). This is a same-saved-state offline formula recomputation, not a replay using the pre-#127 primitive-recovery path and not next-step admissibility evidence. No new long trajectory has been run; scientific admission remains NOT ADMITTED.
- The completed-step implicit `Aa/K` arithmetic ledger was reconstructed offline for all 26 successful replay steps: recomputed `L2_final` matched saved stages to about `5.88e-15` for `Aa` and `4.11e-15` for `K`; the implemented update reconstructed saved interior `Aa` and all accepted `K` profiles exactly at binary64 precision. This closes a capture/reconstruction gap, not physical correctness, boundary accuracy or convergence.

### Scientific admission status

**NOT ADMITTED for production scientific campaigns.** Independent gates still open:

1. Radiation continuation and multi-resolution convergence after the near-cone consistency corrections. The consumer-complete frozen-state tangent was recalculated on the current production-source consumers and remains negative in 27/27 saved accepted-state joins; the downstream-consumer-only delta is at roundoff scale. This removes a stale diagnostic task, not the underlying gate: no next-step admissibility or long-horizon recovery has been established.
2. Centre regularity and H/M/connection/determinant constraint propagation, including the initialized high-resolution strict failure at N=120/160. Do not treat the short CMC/radiation diagnostics as closure.
3. Fixed-areal-radius Misner–Sharp mass/current/flux/work balance and long-horizon spatial/temporal convergence. Existing `r=10` coordinate-fixed results are not a fixed-areal-radius `R=10` witness.
4. Scalar–DM exchange: PR #120's source signs/index/lapse/shift projection are internally consistent conditional on the archived variable-mass law, but the origin of `m(phi)=m0 exp(-beta phi)` in 0* microphysics and the exact value/sign of `beta=-0.04` remain unpaid premises. Do not merge this production source candidate on algebra/tests alone.
5. Electromagnetism remains research-only. PR #136 is merged as a test-only preflight: E0 projection parity plus symbolic radial-electric consumer gain. It selects no Maxwell evolution, charge/current law or physical normalization and is not scientific admission. PR #101 remains a design/gate document.

### Governance and coordination

- PR #124 corrected PR-trigger coverage, but branch protection is still an owner/admin task. The connector has not verified required checks/reviews are enforced, and the blocked-merge negative test remains outstanding.
- The live open-PR queue reports **25 open PRs** at the latest query; the older #115 count of 29 is stale. Confirm each candidate's actual current base/head and exact-head checks before promotion.
- Continue using [Issue #5 — cross-agent coordination](https://github.com/miahpenn/0-Cosmos-engine/issues/5) and [Issue #4 — momentum-constraint propagation](https://github.com/miahpenn/0-Cosmos-engine/issues/4). Software tests, observer identities and frozen-state counterfactuals must remain explicitly separate from scientific admission.

---

## Historical production snapshot — 2026-10-13 (superseded by the current snapshot above)

**Production ref at this snapshot:** `main` commit `2454f4094f09f94343a3ba890b69d51bbb2defc4`, including the merged diagnostic odd-parity correction in PR #37. Exact current-main software validation: [run 38332385030](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38332385030).

**Disposition:** software-contract corrections have been promoted and post-merge smoke validation is green. The engine is **not yet admitted by the full scientific campaign gate**.

### Software promotions present on `main`

- [PR #12](https://github.com/miahpenn/0-Cosmos-engine/pull/12) — lightweight unit/control/one-step validation workflow.
- [PR #13](https://github.com/miahpenn/0-Cosmos-engine/pull/13) — campaign configuration, floating-point time-progress, and checkpoint-name preflight.
- [PR #14](https://github.com/miahpenn/0-Cosmos-engine/pull/14) — shared SI-agent communications protocol.
- [PR #15](https://github.com/miahpenn/0-Cosmos-engine/pull/15) — scalar lapse-gradient contraction uses the declared physical inverse radial metric `gamma^rr = X^2/a`.
- [PR #10](https://github.com/miahpenn/0-Cosmos-engine/pull/10) — removes the inadmissibility guard from only the fictitious `dt=1` RHS-extraction intermediate, while retaining default validation for direct updates and validating actual production stages.
- [PR #11](https://github.com/miahpenn/0-Cosmos-engine/pull/11) — preserves exact-zero radiation rest-current through radiation-specific HLL/outer-face flux dispatch.
- [PR #20](https://github.com/miahpenn/0-Cosmos-engine/pull/20) — refreshes production status and preserves the scientific-admission boundaries.
- [PR #23](https://github.com/miahpenn/0-Cosmos-engine/pull/23) — integrates strict campaign admission, typed radiation retries, strict radiation primitive-recovery checks, and standards-compliant result/ledger JSON on current main.
- [PR #22](https://github.com/miahpenn/0-Cosmos-engine/pull/22) — extracts the semidiscrete matter RHS directly while retaining componentwise finite-step ordering, stage-aware radiation admissibility, and radiation's exact-zero rest-current channel.
- [PR #27](https://github.com/miahpenn/0-Cosmos-engine/pull/27) — makes fixed-radius diagnostics robust when a valid grid does not sample either side of r=5, with explicit coverage flags and an `r_max=4` regression.
- [PR #30](https://github.com/miahpenn/0-Cosmos-engine/pull/30) — recursively normalizes strict JSON and persists fail-closed campaign reports when the returned initial state or its diagnostics are invalid, without unsafe diagnostic re-entry.
- [PR #37](https://github.com/miahpenn/0-Cosmos-engine/pull/37) — corrects the regular-centre odd-parity derivative used by worldtube and production invariant diagnostics, with flat-centre regressions; no evolution equations or physical sources change.

These changes close discrete software and equation-consistency defects; they are not evidence of a stable long-horizon solution.

### Exact post-merge verification

The PR #22 exact updated-head gates all passed at `fad6ea8c5fef7abb0bcecb8e01fdaad9b08387d3`: the direct-RHS contract passed 4 focused + **204 repository tests**; strict JSON passed 204 tests; lightweight validation passed 204 tests plus control smoke and an ordinary N=40 production step; strict retry integration passed 204 tests plus the N=40, `t=0.03` campaign-admission smoke.

The post-PR-30 historical validation [run 38331006940](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331006940) checked out `main` commit `7776a9156c24303c47a57e171a2d5997f6676668` and passed **208 repository tests**, the control-only smoke, and one ordinary N=40 production step to `t=0.03`.

The exact-current-main lightweight workflow [run 38332385030](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38332385030) checked out `main` commit `2454f4094f09f94343a3ba890b69d51bbb2defc4` after PR #37 was merged. It passed **210 repository tests**, the control-only smoke, and one ordinary N=40 production step to `t=0.03`. The three long numerical workflows were skipped by path filters; this validates software/reliability at the tested scale, not the full scientific campaign.

PR #30's exact-head checks also passed at `8f35c1148db76c86bae38d5aba78b4d516f65a53`: strict-JSON [38330896951](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330896951), lightweight/control/production smoke [38330896913](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330896913), and strict retry/admission [38330896900](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330896900). Each workflow passed 208 repository tests; lightweight and integrated workflows also passed their bounded smoke. Duplicate [PR #31](https://github.com/miahpenn/0-Cosmos-engine/pull/31) was closed unmerged because it was based on the pre-PR-30 main tree and omitted the initial-diagnostic `RuntimeError` path/regression included in #30.

### Remaining blockers to production admission

1. **Strict campaign admission / retry integration — software contract now promoted:** [PR #23](https://github.com/miahpenn/0-Cosmos-engine/pull/23) is merged to `main` at `5b7284600d64eaa70772a9c1e47519872a807ac8`. Its exact updated-head gates [38330179302](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330179302), [38330179305](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330179305), and [38330179296](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330179296) each passed 200 tests; these include lightweight/control/one-step smoke, strict JSON, and strict retry/admission smoke. It preserves PR #13's campaign preflight and the PR #10/#11 radiation contracts. Do not merge the stale standalone [PR #3](https://github.com/miahpenn/0-Cosmos-engine/pull/3) or the diverged [PR #16](https://github.com/miahpenn/0-Cosmos-engine/pull/16) stack; PR #23 is the clean-main integration. This closes the software/reporting integration gap, not the known archived-radiation continuation or full scientific admission.
   The follow-up reporting failure path is also promoted in [PR #30](https://github.com/miahpenn/0-Cosmos-engine/pull/30), merged at `7776a9156c24303c47a57e171a2d5997f6676668`. It recursively normalizes nested NumPy/non-finite JSON leaves and persists a fail-closed ledger/summary without re-running diagnostics on an invalid returned initial state; initial-diagnostic and fallback final-diagnostic `RuntimeError` paths are recorded as numerical failures. Exact PR-head strict JSON, lightweight, and strict retry workflows each passed 208 tests; the post-merge current-main lightweight run [38331006940](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331006940) also passed 208 tests + control/one-step smoke. Duplicate [PR #31](https://github.com/miahpenn/0-Cosmos-engine/pull/31) was closed unmerged. This closes reporting reliability gaps only, not scientific admission.
2. **Archived outer-radiation continuation:** at the archived `N=80` state near `t=47.13`, one smaller step succeeds after a predictor rejection, but the next ordinary continuation approaches the finite-pressure inversion boundary and ultimately fails closed near `t=47.153`. The strict-interior validator/retry contract improves failure classification; it does not repair the trajectory. Do not relax the cone, clip/project conserved variables, or add an arbitrary timestep floor.
3. **Initial centre geometry / CMC series:** a four-arm factorial baseline / quadrature-only / CMC-row-only / combined comparison completed on current production *numerical code* snapshot `3e5aedab6c3632d446a8ee4814432d47e14e86fc` in [run 38330898524](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330898524), artifact [11783041214](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330898524/artifacts/11783041214). The candidate source is `c2379c80ce0d9dbb598b837253291f336d559cda`; vendor `d6052d605673ce9d82cdc99b0df79855fa2ea215`. Only `engine/v55_initial.py` and `engine/cmc_gauge.py` differ under `engine/`; all 12 arms (four variants × N=80/120/160) reached matched (t=0.12) in 4/6/8 steps. The source blobs are the same candidate implementation now held by draft PR #18 (candidate initial-builder blob `2e5c41c10d4bbb53df3d7299b898e97f3239c120`; CMC blob `5ac1b1ba5cc4b840e485b74841ceb2c2b0b6b69b)). At N=160, H/M/C_lambda maxima are baseline `2.947e-3 / 1.054e-3 / 1.393e-4`; quadrature-only `6.889e-5 / 4.332e-5 / 5.620e-6`; CMC-row-only `2.884e-3 / 1.091e-3 / 1.443e-4`; combined `6.657e-6 / 1.955e-6 / 2.641e-7`. Quadrature supplies most initial constraint improvement; CMC-row-only improves the lapse even-series and K-target residual but does not fix the primary constraints; the combined candidate performs best on these short-time maxima.

   This factorial used runtime code base `3e5aedab...`, before PR #30's *runner/report-only* fix. The production geometry/matter stepping layer is unchanged by PR #30; exact post-PR-30 main smoke passed on `7776a915...`. Treat the factorial as pinned short-horizon evidence, not a replay on the post-PR-30 reporting tree. The quadrature-only arm worsens the local-time Misner–Sharp current residual/integrated mismatch, and the combined candidate has not closed fixed-worldtube conservation. The growing N=160-to-refinement M/connection maxima, unresolved centre-series limit and archived radiation crossing prevent promotion. The earlier artifact-first attribution is at [Issue #5 comment 6135914328](https://github.com/miahpenn/0-Cosmos-engine/issues/5#issuecomment-6135914328).

   A source-pinned **current-runtime** follow-up isolates baseline versus quadrature-only initialization using current production blobs and vendor. The successful three-slice audit [run 38331732142](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331732142), artifact [11782838101](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331732142/artifacts/11782838101), pins runtime source `efd006e33e95a19132af5066df21321f473580fc`, baseline initializer blob `4cfbfe4be6ac3ce6ed492f4e435186997d94116a`, candidate initializer blob `2e5c41c10d4bbb53df3d7299b898e97f3239c120`, unchanged CMC blob `b1e6b3e95ff37702509e1b38ec6401d10e2482c3`, and vendor `d6052d605673ce9d82cdc99b0df79855fa2ea215`. All six arms (baseline/candidate × N=80/120/160) completed two steps, storing t=0, dt and 2dt. At coordinate r=10, `dM_MS/dt - (flux_T + work_pR)` is worse in magnitude for quadrature-only at essentially all sampled times; at N=120, for example, t=0 changes from `+4.70e-9` to `-2.04e-7`, and t=dt from `-5.93e-8` to `-2.88e-7`. The interval defects `ΔM_MS - ∫(flux_T + work_pR)dt` also increase in absolute value at all tested resolutions: N=80 baseline `-2.32e-8, -2.64e-8` vs candidate `-3.84e-8, -4.39e-8`; N=120 `-5.46e-10, -6.52e-10` vs `-4.92e-9, -5.44e-9`; N=160 `+7.25e-10, +7.77e-10` vs `-1.12e-9, -1.20e-9`. The original full-radial max/RMS used the pre-PR-37 even-parity derivative and is not a valid centre-localized balance witness. A same-trajectory parity-counterfactual audit [run 38332132436](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38332132436), artifact [11783331787](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38332132436/artifacts/11783331787), computes the corrected odd-parity residual without changing or rerunning the trajectories. It drops the t=0 full-domain peak from about `9.48e-4 / 6.32e-4 / 4.74e-4` (N=80/120/160 old-even) to `1.08e-6 / 2.40e-7 / 1.57e-7`. At 2dt, corrected odd-parity peak and RMS favor quadrature-only at all three N: max residual baseline/candidate is `2.863e-5 / 2.004e-5`, `1.272e-5 / 9.251e-6`, `7.156e-6 / 5.285e-6`; RMS is `4.123e-6 / 3.212e-6`, `1.494e-6 / 1.196e-6`, `7.285e-7 / 5.872e-7`. At t=0, candidate peak is larger at all N, so preserve time dependence. The fixed-coordinate r=10 residual is unchanged by the centre-stencil correction and remains worse in the candidate. PR #37 is now merged at `2454f4094f09f94343a3ba890b69d51bbb2defc4`; it routes production diagnostic call sites through the same odd-parity helper. Use the same-trajectory odd-parity measurements as the corrected diagnostic values and do not cite the old-even global values.

The follow-up cross-application attribution is archived at [run 38331997335](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331997335), artifact [11782619185](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331997335/artifacts/11782619185), latest diagnostic PR #35 head `0108e4b54649ce2d85b52753b273499cf85c6f28`. ZIP SHA-256 `e29acc0da9ac19fb47c46777ca1762bd3cd033d6c0c028b98e550c88bcca55a9`; report SHA-256 `0d962a33fade4be9a2dc5214be94791d04c1288352a88a03faba7b8d07cf1df4`. Applying both cumulative-integral rules to the captured baseline/candidate source profiles shows the fixed-r=10 actual integral delta at N=80/120/160 is `-1.1453929961e-4, -5.2961678860e-5, -3.0082893129e-5`; the rule effect on the candidate source is `-1.1456491049e-4, -5.2974980910e-5, -3.0090701324e-5`; the source-profile response under the baseline trapezoid is only `+2.5611e-8, +1.3302e-8, +7.8082e-9`. Decomposition closes to at most `3.55e-15`. This is exact cross-application on the captured final sources, not a fully iterated causal counterfactual. It attributes almost all integral shift to the rule itself, but does not improve the observed mass-current closure.

These diagnostics interpolate at **fixed coordinate r=10**: areal radius changes from 10 to about 10.00342/10.00228/10.00171 by 2dt at N=80/120/160. They are not a fixed-areal-radius R=10 tube; the two-step horizons are only t=0.06/0.04/0.03. The complementary direct-RHS one-step audit [run 38331565460](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331565460) finds secant-vs-mean-direct-rate discrepancy of `3.28e-8, 1.32e-8, 7.09e-9` at N=80/120/160, supporting the chain-rule witness; it likewise finds worse fixed-r=10 current closure for quadrature-only.

The longer matched-time fixed-r=10 attempt [run 38331709472](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331709472) produced interpolated t=0–0.12 reports but correctly ended **failure** in nearest-cell aggregation: it expects `M_MS` at the surface top level while the nearest-cell record nests fields under `values`. Its artifact [11783052605](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331709472/artifacts/11783052605) is diagnostic data, not a passing workflow; a strict rerun remains required. The audited scope is local semi-discrete versus current witnesses, not full physical admission or continuum convergence.

4. **Conservation and convergence:** full Misner–Sharp current/flux/work balance at a fixed physical worldtube, fixed-time spatial convergence of H/M/connection/determinant and centre-series witnesses, high-resolution radiation continuation beyond one step, and the long-horizon multi-resolution campaign remain open.
5. **Matter RHS extraction — software refactor now promoted:** [PR #22](https://github.com/miahpenn/0-Cosmos-engine/pull/22) merged at `a4183bdb1b10c9ae6953af2a064af8a25415d001` after reconciliation with PR #23's typed stage-aware radiation retry contract. Exact-head gates passed 204 repository tests in each of direct-RHS, strict-JSON, lightweight/control/production-smoke, and strict-retry integration workflows; the direct-RHS suite also passed 4 focused tests. The prior seven-resolution one-step A/B found only tiny radiation-momentum rounding differences on its pinned source snapshots. This validates the narrow software refactor at the tested level, not long-trajectory equivalence or scientific admission. Do not promote [PR #8](https://github.com/miahpenn/0-Cosmos-engine/pull/8) as-is because its generic radiation flux path predates PR #11; duplicate PR #21 was closed unmerged.

### Candidate-only diagnostics

- Draft [PR #18](https://github.com/miahpenn/0-Cosmos-engine/pull/18) combines origin/interior radial quadrature with the cell-centred CMC centre-row PDE. Its latest candidate head is `3a845ec1ec903785e8dd3230ecd231ca9221ed44`; the numerical implementation blobs match those used in the four-arm artifact above. Exact-head harness/strict-report workflows [38330648443](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330648443) and [38330652884](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330652884) passed. PR #18 remains stacked on the historical PR #16 integration branch and draft-only; the factorial A/B is source-pinned against main code snapshot `3e5aedab...`, not the merged PR head. No candidate source is promoted.
- Draft [PR #35](https://github.com/miahpenn/0-Cosmos-engine/pull/35) adds a source-pinned diagnostic harness and isolated initializer candidate; it does not edit the production kernel or CMC row. Its three-slice audit [run 38331732142](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331732142) and source-attribution rerun [38331997335](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38331997335) are green as diagnostic jobs, but measure a coordinate-fixed r=10 tube, not fixed areal R=10. They attribute the initial integral delta almost wholly to the quadrature rule while finding worse quadrature-only local/current-integrated residuals. The same-trajectory counterfactual [run 38332132436](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38332132436) computes global residuals with the corrected odd-parity derivative: its t=2dt full-domain peak/RMS favor quadrature-only at all N, while its t=0 peak is higher and fixed-coordinate r=10 current closure remains worse. The pre-correction even-parity global values are invalid near the centre; use the odd-parity numbers and keep the spatial/time-local qualifications explicit. PR #37 is merged at `2454f4094f09f94343a3ba890b69d51bbb2defc4` and applies that helper to the production diagnostic code paths. Keep #35 diagnostic-only and #18 isolated; this evidence does not admit the equations.
- [PR #25](https://github.com/miahpenn/0-Cosmos-engine/pull/25) is the earlier candidate-branch matched baseline A/B on baseline `9f0bd16d...` and candidate `be6926d...`, with the same quadrature/CMC implementation blobs. It is useful historical attribution but superseded for current-main software-lineage questions by [run 38330898524](https://github.com/miahpenn/0-Cosmos-engine/actions/runs/38330898524). Keep the candidate PR isolated; short-horizon improvements are not a formal convergence proof.
- The diagnostic harness hardening PR #19 was merged **only into the isolated candidate branch** at `3a845ec1...`, never into production `main`. It enforces required radiation witness presence/finite values and correct determinant residual reporting. Its diagnostic pass does not admit the underlying quadrature/CMC candidate.
- Draft [PR #9](https://github.com/miahpenn/0-Cosmos-engine/pull/9) remains an unadmitted radiation four-force counterfactual; [PR #2](https://github.com/miahpenn/0-Cosmos-engine/pull/2) retains the N=320 reconstruction audit's frozen-tolerance/host-variance and source-preregistration gaps; [PR #1](https://github.com/miahpenn/0-Cosmos-engine/pull/1) remains experimental strong-field/central-clock diagnostics. None is a production promotion candidate in its current state.
- The prior one-step sweep and four-arm factorial results are diagnostics, not a physical-law conclusion. No long campaign is authorized until the centre-series, archived outer radiation continuation, full H/M/connection constraints, and fixed-worldtube Misner–Sharp/convergence gates close.

---

## Architecture baseline from the 2026-10-11 snapshot

The canonical repository contains the unified production-facing state graph:

1. corrected archive COSMOS background equations;
2. local GEAR-03 S/D sector with GEAR-63/65 barrier;
3. scalar S/D/COSMOS evolution and stress projections;
4. conservative spherical dark-matter, baryon, and radiation matter sectors;
5. locked beta DM/scalar four-force exchange;
6. one total Einstein stress-energy assembly;
7. pinned reference-metric BSSN/PIRK numerical geometry;
8. synchronized geometry/scalar/matter evolution state;
9. dynamically derived proper time, H_eff, e-folds, trapping, and Misner-Sharp observables;
10. cycle/handoff ledgers without a synthetic lambda_cycle;
11. checkpoint and long-horizon multi-resolution campaign infrastructure.

## Explicit exclusions

- Bianchi-I shear remains outside the exact spherical local source.
- No D-to-matter identification law.
- No shell EOS/action.
- No phenomenological interface source.
- No fitted coefficient.
- No imposed clock conversion.
- No bounce/reset/branch flip/lapse floor/ejection threshold/physical stop.

## Historical validation snapshot (2026-10-11; superseded by the exact current-main check above)

An independent repository review reported the following checks on 2026-10-11:

- Full test suite: 79/79 passed, including tests in `tests/` and the vendor BSSN/PIRK operator suite.
- Production smoke campaign: `resolution=40`, `r_max=40`, `final_time=1.0`; initialization and a kernel step completed without NaNs or assertion failures.
- Default-path kernel initialization and stepping succeeded.

These results establish basic test and smoke-run functionality. They do **not** close the full production campaign gate.

Current classification:

**IMPLEMENTED / TESTED AT UNIT AND SMOKE-RUN LEVEL / NOT YET FULL-CAMPAIGN-VALIDATED**

## Earlier numerical-audit notes (2026-10-11; use Issues #4/#5 for current results)

- Draft PR #2 tracks the N=320 reconstruction audit and host/runtime-dependent outer Hamiltonian L2 discrepancies. Frozen tolerances and the missing preregistration source documents must be resolved transparently; do not relax tolerances solely to make runners pass.
- Draft PR #1 contains experimental strong-field representation and central-clock diagnostics. It is not production validation and must remain separate from `main`.
- The N=640 signed-pole audit through t=12 is running on `diag/early-signed-pole-splice-audit`; its numerical result is pending until its artifact is available and admitted.
- The bond-sweep diagnostic artifact completed successfully. Its coupling-dependent mode differences are diagnostic evidence, not proof that the bond explains the full evolving constraint discrepancy.

## Full scientific engineering gate

The remaining work is the complete regression and long-horizon multi-resolution campaign, followed by analysis of:

- Hamiltonian, momentum, connection, and determinant witnesses;
- invariant trapped-surface roots;
- Misner-Sharp current balance;
- proper-time and H_eff trajectories;
- dark-sector exchange closure;
- resolution convergence and host sensitivity;
- turnaround and re-expansion events;
- genuinely emergent multi-cycle behavior, if the solved equations produce it.

A numerical failure is classified as a numerical/gauge result unless invariant, resolution-independent evidence supports a physical interpretation. No production physics change is authorized by a passing unit suite or short smoke campaign alone.

## Numerical reproducibility note

Host/runtime-dependent reconstruction discrepancies have been reported in the N=320 audit. Preserve the preregistered tolerance and report failing diagnostics, runtime details, and source hashes. Do not silently loosen tolerances or omit failed fields.

Campaign implementation note: the radiation inversion bracket uses the adjacent representable value only when endpoint roundoff reverses the analytically positive residual; the physical EOS and bound remain unchanged.
