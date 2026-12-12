# Q3a named-map controls (build only, not executed)

Built on Jeremiah's "Build all of it" (Dec 12, 19:21Z). Build only: nothing here has been run
except `static_check.py`. Running `run_named_map_controls.py` needs his go in his own words.

Specs: Slack #0-cosmos-engine-current-work (C0CN4KZ32SC), thread 1797089557.581119:
Finch ts 1797102875.093349 (named map and three mutations), Dot ts 1797102885.106549 (term
counts, single-cell D oracle), Aster ts 1797102958.411379 (flux identity and matrices, audit
hash), Finch ts 1797102980.723109 (three-tick reader fixture), and Aster's paper oracle for that
fixture (post "Wright - Jeremiah clarified the three builds", after ts 1797103400).

Scope: reads the pinned C reader `research/q3a_dry_control/reader_c.py` (sha256 76c09bc3...,
unchanged since 30750b67). It uses none of the reader's helpers as an oracle; every oracle is
exact rationals from the r3 formulas with its own radii. It never reads the sealed capture,
`engine/`, `q3a_dry_control/` data or `q3a_static_spatial/`, and writes only `--out`.

| File | Part |
|---|---|
| `base.py` | pins, reader extraction (r, V, U, estar, phi, verbatim), exact sparse polynomials, own radii and weights |
| `named_map.py` | 1. Full named sparse map at J300 and J800 in the order kinetic, U, links, half_link, face_S, face_g, phi; collected G and total as secondary sums; Dot's counts; Aster's hash for information only; Finch's three mutations (eps = 1/1024, both faces), each requiring its predeclared first differing named coefficient and exact difference set |
| `d_flux.py` | 2. Dot's D oracle at k = 0, L, J (one-sided, symmetric and odd, all named parts) and Aster's flux matrices, cross-field and off-face zeros, and the identity DG[P] + B = Phi |
| `three_tick.py` | 3. The whole reader main() run on in-memory synthetic captures (fake capture loader and seal): Aster's single-face cases at J300 and J800 with his posted values, and a varied two-field three-tick case with six reader-source mutations (end row, S/D swap, P_S/P_D swap, one-cell shift, left and right rectangle weights); q1[0] == q0[1] checked separately |
| `run_named_map_controls.py` | runner: `python3 run_named_map_controls.py --out result.json` from this directory |
| `static_check.py` | build-time checks: compile, import, compile of every extract and reader mutation, undefined-name scan |

Verdict: PASS (exit 0) only when every gating check passes and every team value equals the own
derivation. A failed check gives FAIL (exit 1). A team value that differs from the own
derivation gives TEAM_DISAGREEMENT (exit 2) and is reported as found, never adjusted. Aster's
audit hash is informational because its serialisation is not pinned.

Units: K = pi dr / 4096 with the pinned binary64 pi and dr; it is also checked against the value
posted in the thread. The impulse a = 1/32 is not the time step h = 0x1.999999999999ap-6.
