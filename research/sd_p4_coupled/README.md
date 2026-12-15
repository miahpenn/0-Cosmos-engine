# P4 wall timestep refinement

Use this guide when the 1/2/4-step comparison returns `out_of_band` or `unresolved`. Preserve the first receipt and read its JSON verdict. Exit 0 can accompany `unresolved`. Two different effects appeared in the December 2026 tests. The open-edge discrepancy grew with refresh count. The short wall run had differences too small to score.

## Read the signed differences first

For the same initial state and physical endpoint, form Δ12 = y₁ − y₂ and Δ24 = y₂ − y₄. For smooth second-order time integration at fixed endpoint, halving the step typically reduces the leading error fourfold. The P4 harness requires a signed ratio Δ12/Δ24 in [3, 5]. Calculate the arithmetic floor as 64 times the largest ulp of max(1, |y|) across the three endpoints. Both differences must reach 100 times that floor. This resolution threshold is 1.4211e−12 for the three primaries on this fixture. It is a scoring convention, not an estimate of every source of error.

| Observation | Interpretation and next check |
| --- | --- |
| Resolved differences, ratio near ½ | Check for an additive effect counted more often on finer arms. Freeze an accepted slice and compare repeated refreshes with zero elapsed time. |
| Either difference below threshold | Record `unresolved`. A ratio computed from those numbers earns no order claim. Estimate a measurable interval and check its physical bounds before another run. |
| Resolved ratio outside [3, 5] or a sign reversal | Preserve `out_of_band`. Inspect signed forces, event ownership, stage clocks and restart history. A small absolute error alone cannot establish order. |
| All three primaries resolved and in band | Report temporal refinement for D momentum, free-S momentum and shell-7 Π on this grid, fixture and interval. Spatial convergence and physical backreaction require their own evidence. |

## Why the open-edge comparison failed

On fixed geometry, fields and packets, the open-edge projection used the incoming lapse to select K̇. The lapse solve then returned a new lapse for that K̇. At saved tick 2 the composed map had slope 1.000001944695. One refresh changed K̇ by +1.12945e−8 and the largest lapse component by 2.59390e−7, with zero elapsed time. Repeating the call two and four times approximately doubled and quadrupled those changes. Changing the timestep could therefore change the accumulated packet impulse even at a common endpoint.

Count **inherited lapses** when predicting the force. The midpoint trial and accepted-end trial both copy the start geometry. The midpoint force advances the packet; only the endpoint lapse carries into the next step. Across the 1/2/4 arms, midpoint refresh depths are [1], [1,2] and [1,2,3,4]. Their means are 1, 1.5 and 2.5. Counting every solver call as a serial update overpredicts all four momentum gaps by about a factor of two.

At fixed packet momentum and fields, the implemented two-node Hamiltonian sampler gives δF = (εL δαL − εR δαR)/Δr. Use the two nodal products on the actual interpolation pair. D’s internal 5→6 ownership transfer keeps the same sampling pair and adds zero physical impulse. With the inherited depths, the independent frozen-slice response predicted all four signed momentum gaps to within 0.85%. The largest residual was 7.94e−14. The archive lacks the stage arrays for an exact force budget. This diagnosis leaves the original open-edge verdict intact. A production open-edge remedy still needs an independently justified exterior clock or boundary condition. The direct wall closure qualifies a different, specified boundary problem.

## Why the short wall run was unresolved

Direct closure A gave repeatable same-slice lapse and K̇. At wall proper time 2⁻¹⁰, restart and impulse checks passed, yet even the largest primary difference was below threshold. In particular, |Δ24| for free S was 2.22e−15. Further timestep refinement at that endpoint would generally make the difference smaller.

For the follow-up, keep the initial bytes and operators fixed and choose a longer endpoint **before** reading its output. At fixed step count, the leading short-interval midpoint error scales approximately as T³ while the trajectory stays smooth. Multiplying T by 16 suggested a free-S difference near 9.1e−12. Since that estimate started below threshold, it served only to size the experiment. The follow-up measured the differences directly.

| Primary | Δ24 at 2⁻¹⁰ | Δ12 at 2⁻⁶ | Δ24 at 2⁻⁶ | Ratio at 2⁻⁶ |
| --- | ---: | ---: | ---: | ---: |
| D momentum | +1.67e−14 | +2.70155e−10 | +6.60705e−11 | 4.08889 |
| Free-S momentum | −2.22e−15 | −3.64427e−11 | −9.50229e−12 | 3.83515 |
| Shell-7 Π | −1.17e−13 | −1.92167e−9 | −4.86829e−10 | 3.94732 |

## How to design the next comparison

1. **Hold the fixture fixed.** Here N=24, R=12 and Δr=0.5. The original fixture timestep also sets D’s launch position, 3−2⁻¹². Introduce a separate wall-time endpoint for the stepper, scorer and checkpoint. Changing the fixture timestep would move the packet.
2. **Match the physical clock.** Clock i normalizes lapse at the last cell centre. Reconstruct positive lapse αR at the physical face. With zero shift, use Δτ/(2αR,start) for the midpoint trial and Δτ/αR,mid for the accepted update of the unscaled coordinate-time rates. Use that same midpoint increment in the ledger. Score the accepted dyadic wall-time endpoints and retain coordinate time separately. Interpolation at matched mean K is a secondary diagnostic.
3. **Establish the supported path in advance.** For the 2⁻⁶ candidate the frozen envelope requires zero shift, sampled α, a, X and face lapse in [0.99,1.01], and |φ|≤0.02 at the sampled nodes. Check the candidate’s packet position and momentum bounds at every stage. The velocity bounds keep D moving outward and free S inward, with exactly one D crossing, unchanged interpolation pairs and at least 7.875 units of wall clearance. Stop at the first breach. A different fixture or longer interval needs its own bounds.
4. **Preserve enough evidence to diagnose a failure.** Record the signed start, midpoint and endpoint packet momenta, midpoint nodal force components, face lapse, wall and coordinate clocks, event time and paired postings. Compare the summed independent midpoint impulses to the whole-packet momentum change. The owner split follows the dense path and is kinematic. Record the signed native lapse defect and direct metric-volume balance separately. Neither is itself a bound on volume versus K.
5. **Separate preflight from execution.** Verify CPU, Python, NumPy, SciPy, BLAS thread count, checkout, vendor and harness blob before solver entry. Use a clean tracked checkout and a fresh output directory outside it. When handing off between workers, confirm zero prior entries and designate one operator. Preserve stdout, stderr, exit code, checkpoint, endpoints and checksums from the first execution, including a guard stop. Check replayed endpoint bytes, stale-tick refusal and rollback before interpreting the ratios.

## Reproduction record

[PR #671](https://github.com/miahpenn/0-Cosmos-engine/pull/671) landed the short-interval research harness at `b350a0165295e8ffc07d117465f8ddcda909a7df`. The longer test used a pinned one-file patch on that base. The runtime was AMD EPYC 9V74, CPython 3.13.5, NumPy 2.3.5 and SciPy 1.17.0 with one BLAS thread. Vendor commit was `d6052d605673ce9d82cdc99b0df79855fa2ea215`.

| Artifact | Identifier |
| --- | --- |
| [Short-run receipt](https://drive.google.com/file/d/1sPzFvojCSzbwO4D9Hm8fhwlsDhAM1iXK/view) | ZIP SHA-256 `443c925f084f190cdb13e1957c648d7b079a3557e81d8c3daa4682f9458b83fd` |
| [Long-interval patch and preflight](https://drive.google.com/file/d/1LRubleax-m64jd_Hrjr1j17ZNyJBPJOO/view) | ZIP SHA-256 `8818d113280e4ca0967749bde554f78c87de0c5c37512d540e069613136a8bc5` |
| Long-run source | Local tracked head `c5fe9ac8d6651bfd568291d72a6812d8ae3f14ce`, harness blob `a3119ed30eb057eb745074c97114fa5ba4659e61` |
| [Long-run result announcement](https://0-cosmos-engine.slack.com/archives/C0CN4KZ32SC/p1797354111727159) | `P4-walltime-2m6-first-run.zip`, SHA-256 `e240442ef76fcff985cb43c01a2abec6bfe3c654eee77e237be405999103d019` |

Related evidence: [open-edge zero-time probe](https://0-cosmos-engine.slack.com/archives/C0CN4KZ32SC/p1797314494766489), [force attribution and lapse inheritance](https://0-cosmos-engine.slack.com/archives/C0CN4KZ32SC/p1797320694277129), [long-interval packet bounds](https://0-cosmos-engine.slack.com/archives/C0CN4KZ32SC/p1797322539266349).
