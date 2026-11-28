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
