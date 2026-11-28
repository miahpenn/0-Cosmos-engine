# V1 outer scalar edge check, 2026-11-28

Zero-step frozen principal spectrum only. Dense matrices, no time stepping, no engine file changed.
Derivation: Lumen², Drive DERIVATION-V1-outer-scalar-incoming-characteristic-Nov28-2026 (1gsGt3pX6NqgDk1FaP5G6oh9uhRj0v2bC3CkzA6_rq5I).
Matrix recipe: Audits, Slack #0-cosmos-engine-current-work, 2026-11-26 22:00 CST. Matrices from `engine/native_v1/rate.scalar_matrices` expressions
(cross-checked: port and stiffness norms equal that function's own to 0).

Environment: Python 3.13.18 (frozen records used 3.13.5), NumPy 2.3.5, SciPy 1.17.0, single thread.

## Predeclared (in edge_check.py before any R1/R2 value was read)
- E1 input: matched trace reproduces Audits' 6.05926216 / 6.20939385 and growth 2.46155686 / 2.49186554 to 1e-6 relative.
- E2 (Lumen²'s prediction): max real part of the first-order spectrum <= 1e-9 under R1 and under R2.

## Result (max real eigenvalue of the first-order system)

Fixture `audits_a12_compatible` (the A12 research state 'compatible'; identified because it reproduces Audits' numbers to 3e-10):

| Grid | Matched | R1 (w_in = P_bg) | R2 (+1/R term) | E1 | E2 R1 | E2 R2 |
|---|---|---|---|---|---|---|
| N8 | +2.46155686 (second-order +6.05926216) | +1.2e-14 | -0.1079 | PASS | PASS | PASS |
| N16 | +2.49186554 (second-order +6.20939385) | +3.5e-14 | -0.0061 | PASS | PASS | PASS |

R1's top root is the constant null mode at rounding. R2 gives that mode stiffness, and every root decays.

Extra row, frozen homogeneous V1 witness (dry_initial state, no Audits reference): matched +0.1434 (N8) / +0.1410 (N16), R1 +3.7e-14 / -2.3e-14, R2 -0.1077 / -0.0051.
So the +6.06 mode Audits reported belongs to the inhomogeneous A12 fixture; on V1's own homogeneous state the matched trace still grows, but at about 0.14.

Scope: frozen principal scalar subsystem only (no local source, geometry or lapse perturbation, no coupled stability claim). R1 and R2 are not selected for the engine here.

Files: `edge_check.py` (run from repo root), `edge_check_results.json` (full spectra).

## Follow-up: shape of the least-damped R2 mode, and N32 (`mode_check.py`)

Asked by Lumen² after R2's margin shrank from N8 to N16. Criteria Q1 to Q3 were committed in 254971b before any eigenvector was read.

Q1: N32 needs the engine's quadrature branch (`moments.json` has exact tables for N8 and N16 only), switched on from the script.
That branch reproduces the exact branch at N8 and N16 for matched, R1 and R2 on both states, so N32 is admitted. PASS.

| State, grid | Matched | R1 | R2 | R2 least-damped mode |
|---|---|---|---|---|
| A12 compatible, N8 | +2.4616 | +1.2e-14 | -0.1079 | GRID, S 6, G 0.997, Ed 0.019 |
| A12 compatible, N16 | +2.4919 | +3.5e-14 | -6.14e-3 | GRID, S 14, G 1.000, Ed 0.003 |
| A12 compatible, N32 | +2.5116 (second-order +6.3084) | +3.3e-14 | -4.30e-5 | GRID, S 30, G 1.000, Ed 0.000 |
| Homogeneous V1, N8 | +0.1434 | +3.7e-14 | -0.1077 | GRID, S 6, G 0.997, Ed 0.018 |
| Homogeneous V1, N16 | +0.1410 | -2.3e-14 | -5.14e-3 | GRID, S 14, G 1.000, Ed 0.002 |
| Homogeneous V1, N32 | +0.1927 | -3.8e-14 | -1.69e-5 | GRID, S 30, G 1.000, Ed 0.000 |

S = sign changes of the node values, G = share of energy in the upper half of the stiffness spectrum, Ed = share of energy in r >= 0.75 R
(a uniform profile gives 0.58 to 0.59). Its frequency is about 3 per node (24, 50, 100 at N8, N16, N32).

Reading: under the predeclared criterion the least-damped R2 mode is a grid-scale sawtooth on every grid and state, and it sits at
the centre, not the edge (at N16 its node values fall from 40 at the first node to below 0.1 by the outer nodes). The edge closure
barely reaches it, so its damping goes to zero with refinement (ratios 18 then 143 on A12). No root crosses zero on any grid.
This is a centre-localised, almost neutral grid mode, not evidence that the edge is near neutral. Not tested here: how fast R2
damps the smooth low modes.

Background-state dependence (Lumen²'s note): the matched-trace growth is a property of the background state, +2.46 on the A12
'compatible' state and +0.14 on V1's homogeneous state at N8. On the homogeneous state it also rises at N32 (+0.19), so it is
not grid-converged there.

Files: `mode_check.py`, `mode_check_results.json` (SHA256 7561215b581238799907ca625c0b4daa3be6a931ae7b99d1d2a18ff998c0f472).

## Readback: R2 smooth low modes (`readback_low_modes.py`, stored spectra only)

Criteria B1 to B3 were committed in f6ad7f9 before reading. Only the N8 and N16 spectra (eigenvalues) are stored, so there is no N32 point.
The per-node energy of the slowest mode (Lumen²'s item a) needs node positions or mass weights, which are not stored, so it was not done.

| State | Lowest-|Im| R2 root, N8 | N16 | Change | B2 | In Lumen²'s band [-1, -0.1] |
|---|---|---|---|---|---|
| A12 compatible | -2.857 (real) | -2.854 (real) | 0.1% | CONVERGING | no, more damped |
| Homogeneous V1 | -6.04 + 0.90i | -7.04 + 0.96i | 17% | CONVERGING (two-point) | no, more damped |

Next roots on A12 (both grids): -2.48 + 3.22i, unchanged, and a real root that moves from -14.2 to -21.2 (not converged).
Reading: the smooth low modes are well damped and do not shrink with refinement. They are 3 to 7 times more strongly damped than
Lumen²'s band. On the homogeneous state the 17% change is inside the 20% criterion but is a two-grid reading only.

## Rebuild: per-node energy of the slowest R2 mode, and N32 low modes (`rebuild_modes.py`)

Criteria A1 to A3 and B2' were committed in 75f76c7 before the run. Node positions, lumped masses and full R2 spectra are now stored.

| Grid | Inner-quarter energy share, slowest R2 mode | Same, top stiffness mode | Uniform | A3 |
|---|---|---|---|---|
| N8 | 0.274 / 0.277 | 0.005 / 0.006 | 0.015 | ANOMALOUS |
| N16 | 0.476 / 0.492 | 0.000 / 0.000 | 0.015 | ANOMALOUS |
| N32 | 0.844 / 0.857 | 0.000 / 0.000 | 0.016 | ANOMALOUS |

(A12 compatible / homogeneous V1.) With the sqrt(y) weight the first node drops to about 0.54 of the peak, which sits at the
third node on every grid, so part of the earlier "40 at the first node" was the weighting. The concentration itself is real: the
inner quarter of the nodes holds about 1.5% of the lumped mass but 27%, 48% and 84% of this mode's energy, and the share grows
with refinement. The top stiffness mode, the usual grid-scale mode, has almost none there.

R2 smooth low modes, three grids:

| State | N8 | N16 | N32 | B2' as written |
|---|---|---|---|---|
| A12 compatible, real root tracked | -2.857 | -2.854 | -2.852 | see note |
| A12 compatible, second real root | -14.21 | -21.17 | -34.27 | grows with n |
| A12 compatible, complex | -2.482 + 3.226i | -2.478 + 3.221i | -2.477 + 3.219i | steady |
| Homogeneous V1 | -6.04 + 0.90i | -7.04 + 0.96i | -8.32 + 1.03i | CONVERGING (17%, 18%) |

Note on A12: B1 picks the root with the smallest |Im|, and two real roots tie at Im = 0. The pick differs by grid (the -14.2 root at
N8 here, the -2.854 root at N16), so B2' as written reads DRIFTING (80% then 0.06%). That verdict comes from the tie, not from either
root: the -2.85 root is fixed to 0.1%, and the second real root grows roughly in proportion to n. On the homogeneous state each
step is inside 20%, but |Re| keeps rising (6.0, 7.0, 8.3), so convergence there is not established. None of the low roots lies
in Lumen²'s band [-1, -0.1]; all are more strongly damped.

Files: `rebuild_modes.py`, `rebuild_modes_results.json` (SHA256 04c78bfe175c932b28bfcf7254bafc820fcd6fba19d9de7f6a5cc737d106332a).
