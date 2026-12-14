# Field layer v2: is the far-field phi deficit a slow transient or the edge? Predeclaration (before any run), Dec 13 2026, Lumen.

Same model and fed start as v1 (field_layer_v1_R.py). g = 1e-3, R = 200, sponge for S and D over r 170-200, dt 0.025, T = 1200.
- Arm A: chi edge unchanged (first-order outgoing ghost).
- Arm B: same, plus a chi momentum sponge (sigma applied to chi_t, the same ramp as S and D). It damps only waves, never the static tail. Its loss is added to the ledger.

Readout: the period-averaged r*chi at r = 60, divided by the prediction 10.589 g, in windows of 100 from t = 100 to 1200.

Bands (fixed now):
- T1: the mean over t = 900-1200 is within 3% of 1, or within 3% of the enclosed-source value 0.988.
- Reading:
  - A passes → slow transient, and the edge is innocent.
  - B passes and A does not → edge.
  - Both fail → neither; cause stays UNRESOLVED.
  - Both pass → transient, and the sponge is harmless.
- C2 ledger drift < 1e-3 in both arms.
- C0: the drain over t = 100-1200 is reported. The band of 6.20e-4 ±5% applies to the g = 0 physics only, so here it is a diagnostic, compared with v1's R 200 value 5.90e-4.
