# PRERUN (draft r3) — W1 G4 stepping check: u-solve (U) and feeding u (F)

r3 (second upload, 06:47 UTC: run go and waived sign-offs filled in section 10; nothing else changed; the first r3 upload, Drive 1RmMyHdpIB6Mlr0YrlZjKU3lN0BLx08GJ sha 39fb1493, stays as filed). r3 first written from refs read by git ls-remote about 06:44 UTC. Revises r2 (Drive 1Nsk7ERWqs9CMlxdKNPX2Hwa6s6k_8Loh, sha a3a00bd0) and the first draft (Drive 1HtVatyyb6U25HTMv2hKbDK4PwLy09seM, sha 30cc3ad3); both stay as filed. Changes: Wright's rebuild on Lumen's Amendment 2 (Drive 1Jzg49ooQXHBOA1drOpeAnHqUdOjdvg3Q) read and pinned (H3, W'', R2, main); Opens 1 to 6 closed; the feeding rule replaced by Amendment 2's site rule; Jeremiah's 06:40:09 UTC line recorded as relayed; run go left blank.

Lumen², drafted at Wright's ask relayed by the coordinator. **Draft, not committed.** It becomes results/research/w1_stepcheck/PRERUN.md on the dispatched branch only when Wright commits it, and that commit and the run wait for Jeremiah's go in his own words. Nothing has been stepped. Labels: Read (I read it), Derived (I worked it out or recomputed it), Inferred, Open.

Design: DESIGN r2 (Drive 12TTpSNQZxM_sgyjuiLZPAIg9DBotmTDP) with AMENDMENT 1 (Drive 1piZmd4Iz11VdV7fE5UjhpbeH5Dgxmvqu) and AMENDMENT 2 (Drive 1Jzg49ooQXHBOA1drOpeAnHqUdOjdvg3Q); where they differ, the later amendment rules. Duet's interim pre-go items: Slack C0CN4KZ32SC, thread 1796522836.118849. Every gate and band below is taken from those, not from Wright's list. Where Wright's code differs, it is flagged Open in section 9.

## 1. Commits and files (Read, public clone of miahpenn/0-Cosmos-engine; refs by git ls-remote about 06:45 UTC)

| Name | sha | What it holds (Read) |
|---|---|---|
| P | 9425d7f97cf3e292bf461b77e4cecf77e92b8023 | The engine and vendor trees the arms run on |
| H3 (harness) | 0511986446ccba54f6f86a537c1900c4e309e7cc | Parent R 6d0e12b. Amendment 2 fixes and tests. Files (sha256, first 8): repair.py 312e8a8f, arms.py eb75af23, score.py cdc6d3e9, run.py a6adb107, driver.py 39eaabba (unchanged from H2), tests/test_w1_stepcheck.py 457740eb. Inputs folder unchanged from H2. |
| W'' (workflow) | 3552a41184405e2abf91b4a46fee008bbb4cedd7 | Parent H3. Attempt workflow only: HARNESS_COMMIT = H3, CHECK_C_REF = results/research/w1_stepcheck_h1_dryload_0511986. Nothing else changed from W'. |
| R2 (check C record) | f6009201467772effe036783358948c1a3fd2933 | Parent W''. results/research/w1_stepcheck_h1_dryload_0511986/: H1 seven-arm dry load of H3, zero steps; SHA256SUMS file sha256 2751186c |
| Branch tip | f6009201 (= R2) | claude/w1-gha-host. **This is the dispatch branch.** |
| main | 93e2eda76ec92a13136aedf60c3cf32c6f9d4830 | 24994a9 (9V74 line) → df10ec08 (attempt workflow = 6d0e12b's) → 93e2eda (attempt workflow = f600920's). Only that one file changed since 24994a9. |
| #620 head | cb8dccb826c536f6ecac5d6bd8a196e3ef0a28df | refs/pull/620/head. Contains c7a6e2a8; engine/ and vendor/ equal P's |
| u-solve source rev | c7a6e2a8f0e54bbf2b2638a6be8e89eeee4596f3 | engine/cmc_gauge.py read from here by repair.py; an ancestor of H3 |
| Superseded | H2 e58e03d, W' e7c1c54, R 6d0e12b | Kept in history; not named by the workflow any more |

Checks (Derived, by git and sha256 here):
- **No engine/ or vendor/ change:** `git diff 9425d7f f6009201 -- engine vendor .gitmodules requirements.txt` is empty; vendor gitlink tree 6dbf8316 at P and at the tip. #622 is not in the run (harness tree is H3, on P).
- **Pins unchanged in H3:** GAUGE_SHA256 197df056…a8c3; U_SOURCE_SHA256 f6c9c06b2cc187c9f175dddd3f453130c99398a05cd743765ee7b35ab8423ca0 (reproduced from c7a6e2a8 in r1 of this draft; the three edits and the pin lines are unchanged in H3). Must-fail lines unchanged.
- **Saved state:** B2n-full-t0.8235.npz at H3 sha256 b6aa90ce9e0d5f7afa772f21587f910a5de8d9dc3ad98d6e39e7da8c8cb1b616; clock t 0.8235000000000035 (read in r1; same blob). Stored records and their SHA256SUMS unchanged.
- **Workflows equal on main and the tip:** attempt workflow sha256 86900ca2…, blob fcffc9d8 on both; host workflow blob ca24e342 on both. The host workflow says the dispatched ref's copies govern and main's must be blob-equal: met as of 06:45 UTC.
- **CHECK_C_REF** in W'' is results/research/w1_stepcheck_h1_dryload_0511986, and that folder is at the tip.
- **R2 vs R:** in all seven dry-load JSONs the only differing fields are trees.harness_commit, trees.engine_tree_head (new-row arms) and profile.boot_id. There is no numeric difference.
- **Tests:** 21/21 is Wright's figure (relayed); I did not run them.

## 2. Arms and lanes (r2 s3, A1 s5)

| Arm | Solve | K reads | dt | Steps to t 1.6455 |
|---|---|---|---|---|
| B1u | u-solve | 1 + u | 0.0015 | 1097 |
| B2u | u-solve | 1 + u | 0.00075 | 2194 |
| B1f | u-solve | u, fed | 0.0015 | 1097 |
| B2f | u-solve | u, fed | 0.00075 | 2194 |
| B2n | as coded | α | 0.00075 | 2194 |

- **Setup:** no ring, dr 0.05, W1 harness pins, dense records, fixed dt, KO off.
- **Lanes:** B2u, B2f and B2n each get one lane; B1u then B1f share the fourth. About 67 min plus setup.
- **Hooks:** U at Kernel._solve_lapse; F as a class-level wrap of the grid's cell_derivative_fourth and cell_second_derivative_fourth, on the vendor and native grids.

## 3. Order of the job (driver.py, Read; each step stops and reports on failure, nothing restarts)

0. Workflow, before any time step:
   - run attempt 1 only;
   - stage 1 host gate, including the 9V74 line;
   - env;
   - W1 seven-arm dry load and check C against R (B2n only for the stepping check, A1 s1);
   - the PRERUN must be present at the dispatched ref, and its sha256 is recorded.
1. Stepping-check dry load (section 4). Zero steps.
2. The 10-step piece (A1 s2): B2f with feeding and the per-caller log, and B2n registering without substituting.
   - PASS needs: both complete 10 steps; no feeding hold; feed mode as planned; no unmatched α-like input elsewhere that is not a or b; and B2f's α call list equal to B2n's, with both solver files named cmc_gauge.py in the caller chain (Amendment 2 s1).
   - Anything else is a stop.
3. Speed hold point: elapsed job minutes + 2194 × the slowest 10-step step_wall must be ≤ 300 min, else stop (adopted, Amendment 2 s3).
4. The five arms on four lanes to t 1.6455.
5. Score: control first, then the readings (sections 6 and 7).

## 4. Dry load hold points (r2 s4 as amended by A1 s1; zero steps)

Two states:
- t = 0 (H1), the state all four repair arms start from;
- the saved B2n at t 0.8235. It is loaded, written back with the harness's own save, and compared bit for bit before any solve. If the round trip is not bitwise, nothing is solved on it and the run holds.

| # | Hold | Limit | Where |
|---|---|---|---|
| D1 | U residual, max \|K_t − kdot\| over cells 0..n−2 | ≤ 3e-12 (as-coded value reported beside it; Wright's probe 1.13e-12) | both states |
| D2 | F residual, max \|K_t − kdot\| over cells 0..n−2 (cell n−1, the Dirichlet cell, reported apart) | ≤ 1e-15; report the cell that sets it (Amendment 2 s3 item 1; Read in arms.py at H3) | both states |
| D3 | Must-fail 1, row 0 diagonal × (1 + 1e-6) | U and F residual each > 3e-12 | saved state only (u ≈ 0 at t = 0) |
| D4 | Must-fail 2, +1e-10 on row 0's right side | U and F residual each > 3e-12 | both states |

Must-fail lines (Read, A1 s1): the plants are ×(1 + 1e-6) and +1e-10; the line both must clear is **3e-12** (A1 s1: "Both must-fails must read above 3e-12"). r2 s4's +1e-11 plant and 1e-12 line are superseded. Wright's "must-fail 2 at 1e-10" is the plant size, not the line; MUST_FAIL_ABOVE = 3e-12 in arms.py (Read). Duet's local zero-step dry load (relayed, not a 9V74) reads mf2 9.9e-11: about 33× above the 3e-12 line, so it trips clearly. Expected (Derived): the plant enters row 0, whose divisor inv = X²/a is close to 1 at the centre, so K_t − kdot at cell 0 reads about the plant itself, 1e-10. Not marginal. mf1 3.33e-10 (relayed), about 110× above the line.
| D5 | α shift = α(u-solve) − α(as coded) | Two holds: exactly 0 at the last cell; \|centre\| within 10% of 4.01e-11 (3.609e-11 to 4.411e-11). The parabola shape (two-term fit c0 + c2 r², its max relative residual, monotonicity) is **report only** (Amendment 2 s3 item 2, as Duet stated it). Code matches (Read). | saved state |
| D6 | The dry-load solves change nothing in the state | bitwise before/after | both states |
| D7 | Feeding complete (r2 s4 item 4, A1 s2 collision rule) | see below | dry load, 10-step piece, full arms |

D7, the feeding rule (A1 s2 with Amendment 2 s2; Read in repair.py at H3):
1. On a byte match of α, use the newest solve's u.
2. Collisions (same α bytes, different u) are counted, with the largest u difference reported. Not a hold.
3. **Hold** if an α matching an older solve, and not the newest, is differentiated.
4. **α site rule.** An α site is a caller (method and caller chain) that has received a matched α in this arm.
   - An unmatched α-like input at an α site: **hold** (stops the arm).
   - An unmatched α-like input anywhere else: counted and logged by caller, with the field its bytes equal (a or b of one of the last 12 solves' geometries, else "other"). It does not stop the arm.
   - Any "other" (not a or b) is a **hold** in the dry load, in the 10-step piece and at full scoring. At full scoring this holds the verdict, not the arm, so the arm data are kept (Duet, relayed; Read in score.py).
   - Alpha-like means: parity +1, last cell exactly 1.0, every cell within 1e-6 of 1, and not all ones.
5. **Hold** if α reaches an unfed derivative method (second-order cell derivative or face gradients).
6. **Hold** if α is differentiated with odd parity.

Why the site rule (Amendment 2 s2, Derived there): in the no-ring arms a and b sit within rounding of 1, and their last cells land on exactly 1 mid-run (first landing t 0.04 to 0.97), so the old rule would have stopped a healthy arm.

Window: the last 12 solves, i.e. 4 per step for three steps. The 1e-6 α-like tolerance clears the stored B2n's largest |α − 1| by about 2.3× (4.36e-7 at t 1.6455, Read). Inferred enough for this window.

A genuine unfed α path still shows (Derived): its caller never receives a matched α, so its input is logged elsewhere; its bytes are α's, not a's or b's, so it reads "other" and holds. The 10-step call-list equality also catches it.

Check C: B2n only. The repair arms have no H1 reference (A1 s1).

## 5. Host record and CPU rule (r2 s4 item 5, A1 s6)

- **Record (Read in harness):**
  - CPU model, OpenBLAS core type and library hashes, threads, from the W1 harness's host_profile at the start and end of each arm;
  - all arms in one job, so one machine and one CPU class.
- **CPU rule:** stage 1 requires the "AMD EPYC 9V74". Any other model is a hardware miss, the host chain tries a new runner (up to its max attempts), and if none lands nothing steps.
  - A1 s6 makes this Jeremiah's call, with about 11% landing (Wright, 1 in 5).
  - The line is on main since 24994a9 (Read), and main's attempt workflow now equals the tip's (93e2eda, Read).
  - Jeremiah's words, **as relayed (Wright and Duet through the coordinator; I could not open the main chat or Wright's channel from here, so not Read):**
    - main chat 06:03:01 UTC: "See slack and if all is in order, go on the build"
    - Wright's channel 06:03:57 UTC: "Go on the build"
    - Wright's channel 06:40:09 UTC: "Once rebuilt, we don't need another round of checks offs. I think that's it."
  - Amendment 2 s5 says the workflow change on main needs his go again, since the harness commit it names changed. Whether a go covered df10ec08 and 93e2eda: not seen by me; for Duet to confirm in his words: ______________________

## 6. Control first (r2 s5)

Fresh B2n is compared with the stored B2n, bit for bit, on the dense rows shared up to step 2194, per-step centre H and M, and saves at 0.015, 0.8235 and 1.6455.
- On the AMD EPYC 9V74 (stored cpu string "AMD EPYC 9V74 80-Core Processor"), any mismatch is a HOLD.
- On another class (only possible if the CPU rule is changed): the mismatch is reported and the control becomes d(B2n) ≤ −8e-14.

## 7. Predeclared readings (r2 s5 with A1 s3)

d = K[0] − mean K[1..5] from saves["1.6455"].K_centre.
- late = d − (the same at dense row 13). Read: row 13 is t 0.4290 in both stored records (B2 step 572, B1 step 286); dense stride is fixed per dt, so the same in new arms.
- Per repair X ∈ {u, f}: S = d(B1X) + d(B2X), and S_late = late(B1X) + late(B2X).
- Drift = K_600(BkX) − K_600(Bko stored) at t 1.6455, k = 1, 2.

| Reading | Stored, as coded | REMOVED | NOT REMOVED | UNEXPLAINED | Otherwise |
|---|---|---|---|---|---|
| S | −2.03e-13 | −6e-14 ≤ S ≤ +1.0e-13 | S ≤ −1.2e-13 | S > +1.0e-13 | UNDECIDED |
| S_late | −1.22e-13 | −4.5e-14 ≤ S_late ≤ +6e-14 | S_late ≤ −7.5e-14 | S_late > +6e-14 | UNDECIDED |
| Drift (B1, B2) | +3.08e-10, +6.08e-10 | both \|drift\| ≤ 10% of stored (3.1e-11, 6.1e-11) | either ≥ 50% of stored | — | UNDECIDED |

Combining the readings:
- A repair is REMOVED only if all three readings say REMOVED. It is NOT REMOVED only if all three say NOT REMOVED. Otherwise it is UNDECIDED, with each reading reported.
- UNEXPLAINED in S or S_late means not REMOVED.
- Old rows' K_600 scatter is 4e-14 (B1) and 7e-14 (B2) rms, and B1o − B2o is 7e-13 at t 1.65. The 10% lines clear these by more than 40× (A1 s3).

**F CLEAN:** |d| ≤ 5e-15 in both B1f and B2f.

**Expectations (Inferred, stated before data, r2 s5 and A1 s4):**
- U: S about +2e-14 within ±4.5e-14 (worst steady case +6.4e-14).
- F: |d| < 1e-15.
- Drift: about 1% of stored for U, less for F.
- F and U differ at the last two cells (predeclared, A1 s4).
- The matter site is live in the B arms; the scalar site is at round-off level.

**Which repair to carry forward (r2 s5):**
- Both REMOVED, F CLEAN: F, with U as fallback.
- Both REMOVED, F not CLEAN: U.
- Only F REMOVED: F.
- Only U REMOVED: stop and find out why.
- Neither: no recommendation from this run.

**Reported, not decisive (r2 s6):**
- G4;
- rms centre H over t 0.62 to 1.02 for every arm (expected for a repaired arm: at or below the old rows' 2.8e-11);
- the dense stage residual.

No gate is changed by this run.

## 8. What this run does not do

- It does not merge #620, adopt a repair, touch G3, the doubling run or #622's step, or change any engine or vendor file.
- Any repair that earns it needs its own derivation on the curved rows, a PR, pins and a go (r2 s7).

## 9. Differences and gaps

All six Opens of r1/r2 are closed:
1. **F residual range:** cells 0..n−2, n−1 reported apart (Amendment 2 s3 item 1). Code matches (Read).
2. **α-shift shape:** report only; the two holds stay (Amendment 2 s3 item 2; Duet). Code matches (Read).
3. **Speed hold and 10-step call-list equality:** both adopted (Amendment 2 s3 item 3; Duet). Fault 1 (solver names) fixed in H3 (Read).
4. **Dispatch ref:** claude/w1-gha-host at f6009201; main's attempt and host workflows blob-equal to the tip's (Derived). The PRERUN must still be committed on that branch, on his go.
5. **Bands:** Amendment 1's upper edges stand (Duet). Closed in r2.
6. **Dense row 13:** t 0.4290 in both stored records; strides fixed. Not blocking. Closed in r2.

Notes, not blocking (Inferred):
- **a/b naming at scoring.** The site rule names a or b only by matching bytes with the a and b that one of the last 12 solves saw. If a or b were differentiated on a state no solve saw, and its last cell sat exactly at 1, it would read "other" and hold the verdict, with the arm data kept. Amendment 1 s2 reads the step as solving before each differentiation, so I expect none; if one appears, the logged caller says where.
- **Tests:** not run by me (21/21 per Wright, relayed).

## 10. Sign-offs and run go

- Wright: H3, W'', R2 and the dispatch branch as pinned in section 1. Every sha on Wright's relayed list matches what I read.
- Duet's read of the rebuild (06:44 UTC, relayed, read only, not a check-off): faults 1 and 2 fixed; F 0..n−2 with n−1 apart; engine/vendor unchanged; α-shift per Amendment 2 s3.
- Lumen² (this draft): the code at H3 matches r2 with Amendments 1 and 2 on every gate, band and hold I read.
- **Lumen (G lane) sign-off: WAIVED, not signed.** Jeremiah waived another check-off round in his own words (below).
- **Duet's final pre-go: WAIVED, not signed.** Same waiver. Duet's read above is the last review on record.
- **Jeremiah's run go:** "Once all 8s in order and ready, commit it and run it please"
  - Wright's channel, 2026-12-07T06:41:21Z, message cmsg_01BTee7mQxuVEmfKghb8yxQV9Q4RATdxzDZyApf6k63sSX. Read by the coordinator via that channel's timeline; I could not open it from here, so relayed to me.
  - Preceded about 06:40 UTC by "Once rebuilt, we don't need another round of checks offs. I think that's it." (relayed by Wright; this is the waiver.)
  - Scope as recorded: the commit of this PRERUN at results/research/w1_stepcheck/PRERUN.md on claude/w1-gha-host, and one dispatch of the stepping check in run mode (the host chain of up to 10 attempts, per the CPU rule). No threshold, band or hold in this file changes with it.

Nothing else in this draft is a go; section 10 records his. It is not committed. Commit and dispatch happen only on Jeremiah's go.



