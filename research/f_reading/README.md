# Centre lapse precision • archived F experiment

[Build design, Amendments 1–5](https://docs.google.com/document/d/1YkqnSFX5LU9Aga2h7t8AcxU-vHxd-82e7JefrQSrGNo/edit)

Pinned engine 6ea3ea990c851671cadc4fbd48717ca05d394af7. Research only. No default integration or scientific admission. For packaging checks require exact source digests, valid Python syntax, a complete local manifest and a research-only Git diff. No new numerical runs. Future runs require predeclared inputs and bands.

[Design and original record](https://docs.google.com/document/d/16jb1hiQrbX_JeK260hIzPsgHqWr9HCZsmBy8cdAjvBU/edit). Lumen, Dec 13. Local Intel Xeon, not 9V74. Proposed, solo, reread pending. See INPUTS.sha256 for the original ZIP. PREDECLARATION_F_reading.md records prior exposure, including N0's ten-step register-only comparison.

| Row | Original verdict | Observation |
|---|---|---|
| N0 | PASS | Register-only matched off over the ten-step check |
| N1 | PASS | F push rates −2.30e−18 and −3.05e−19 |
| N2 | PASS | Peak centre absolute H fell from 4.17e−11 and 8.30e−11 to 2.96e−13 |
| N3 | FAIL | mf1 on different matrix unknowns is not the same physical perturbation |
| N4 | FAIL | The 1e−14 band omitted solve conditioning |

Diagnostics only. mf3 gives matching push and K responses. The two step sizes agree about 47× better for central lapse and 190× for K under F. No regrading of N3 or N4. No ring run. An engine proposal would use alpha_minus_one and cover all nine sites, four in vendor. No engine implementation here.

The original fread.py performs in-memory instrumentation. It assumes an exact pinned checkout as working directory. Historical command shape is python research/f_reading/fread.py MODE DIVISOR STEPS OUT.json [MUSTFAIL]. The scorer now resolves runs/off_B1.json, runs/F_B1.json and B2 counterparts relative to this folder. Run python score_f.py B1 B2 there only with those full files. The supplied ZIP contains logs and recorded scores but not the raw JSON series. Re-scoring from logs alone is unavailable.
