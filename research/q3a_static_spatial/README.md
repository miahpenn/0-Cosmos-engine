# Q3a static spatial controls (build only, not run)

A standalone exact-rational test of the Q3a C reader's spatial energy, built from the
proposals in Slack C0CN4KZ32SC, thread ts 1797089557.581119 (after the Q3a dry-control
run). It is separate from the sealed fixture in `research/q3a_dry_control/`, which is not
changed. No sealed capture, no state loading, no evolution, no engine import.

**Status: built, not executed.** Only `py_compile`, an import of the module (no checks
run) and a compile-only check of the extracted reader text and both mutations were run.
Running it needs a separate go.

## What it checks

The reader's own `r`, `V`, `U` and `estar` are taken verbatim at run time from
`research/q3a_dry_control/reader_c.py` (lines 34-35, 47-50, 52-63; file pinned by sha256
`76c09bc3e4dbb9021eccd9b71ee5167ad0743ad1e3eca8caa496e2a7ad5ae291`, unchanged since
30750b67) and run on exact Fractions of the pinned binary64 `dr`, `c`, `pi`. The expected
values come from an oracle in the test file with its own affine radii `r_k = (2k+1)d/2`; it
does not use the reader's radius, volume or link helpers. Every comparison is exact rational
equality, by named part (kinetic, U, links, half_link, face_S, face_g) and in total.

| Control | Proposal | Expected |
|---|---|---|
| 1a S-link negation | Aster r1, index set r2 {0,199,299,499,799,800}, Finch's i=0 | `W_i m(i,J)`, `W_i = p d (2i+1)(2i+3)/2048`, `m` = 1, 1/2 at i=J-1, else 0; baseline 0; reversal `-W_i m` |
| 1a J800 mutant | Aster r1, Finch | skip link 499 in the end-state sum only; mutant minus intact `(0, -W_499)` |
| 1b adjacent mixed | Aster cross-check, r2 set | `-2 W_i m(i,J)` for S/S and D/D, exactly 0 for S/D and D/S |
| 2 diagonal oracle | Aster r3 | `G` equals the transformed form; impulse `G/h^2 = (p/d) r_k^2` x 6/4/3/1/0; G same-cell S/D mixed 0 |
| 3 same-cell total | Finch | `(3/4) V_k a^2 (2cb+b^2)` for k<J (in U only), 0 for k>=J; b = +h and -h |
| 4 distance-two | Finch | mutant `+ eps S_0 g_2` (eps 1/1024) passes 1a, 1b, 2, 3 and fails the S@0/D@2 probe by exactly `eps h^2`; intact gives 0 |
| 5 same-cell G mutant | Finch (coverage gap) | mutant `+ eps S_199 g_199` passes 1a, 1b, 4 and single-field diagonals; fails only the same-cell checks at 199, by `eps h^2` (G) and `eps h b` (total, b = +h, -h) |

**Second expected source.** Finch's exact table (same Slack thread, posted after ts
1797101843.958449) is hard-coded in units of `K = pi_repr dr_repr / 4096`
`= 3185953450396557943612684691335 / 83076749736557242056487941267521536`: mixed
differences -12/-12, -639996/-639996, -719998/-1439996, 0/-3999996, 0/-5119998, 0/0
(J300/J800 at i = 0, 199, 299, 499, 799, 800); impulse multipliers 6, 36, 1076403 / 7670403
(last interior), 361201 / 2563201 (first exterior), 0 beyond; J800 mutant +3999996 K
(four-corner) and -1999998 K (single jump). The test compares this table with its own
oracle first; the reader and the mutants are still evaluated afterwards, and a mismatch
makes the final verdict FAIL (it does not stop the test early). Wright's paper derivation
agrees on every entry.

Increments are `h = 1/32` and link amplitude `1/64`, both exact in binary64 (so is
`c + 1/32`). Mutations change the extracted source text, never the expected values.

## Scope

Covers the extracted pure expressions at faces 300 and 800 only. It does not test
capture-to-state indexing, conversion of captured rows, start/end selection, trapezoid
weights, flux, the omission switch, manifest or seal, R, KDK evolution or runtime
arithmetic. The six links are a targeted sample, not a proof of all `7J+3` quadratic
coefficients (Aster's separate full-map source audit covers that). Not included here:
Dot's symmetric and odd single-cell D checks and the r3 flux identity, which were
proposed separately.

## Run (needs a go)

    python3 -I static_spatial_controls.py --out result.json

Exit 0 and `"verdict": "PASS"` only if every intact check passes, the 499 mutant shows
exactly `(0, -W_499)` and nothing else, and the distance-two mutant fails only control 4,
by exactly `eps h^2` at both faces, the same-cell G mutant fails
only its predeclared same-cell rows, and the two oracles agree.
