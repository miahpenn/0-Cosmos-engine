# Field layer v3: feed D's edge. Predeclaration (before any run), Dec 13 2026, Lumen.

The only change from v2 (arm A, no chi sponge): D's edge ghost carries sqrt(2 u_edge), with u_edge = exp(-2 chi) at the last cell, instead of sqrt(2). g = 1e-3.
- Run 1: R 120, T 400.
- Run 2: R 200, T 1200.

Bands (fixed now):
- T1: the period-averaged r*chi at r = 60 over the late window (t 100-400 for R 120; t 900-1200 for R 200), divided by 10.589 g, is within 3% of 0.988. 0.988 is the enclosed time-averaged source (v1 diagnostic).
- T1b, box independence: the two runs agree within 1%.
- T1c, shape: the end profile r*chi is flat to 2% from r = 20 to 100, so no uniform offset remains.
- C2: ledger drift < 1e-3 in both runs.
- Diagnostic only: the drain rate, and the edge-shell charge.
