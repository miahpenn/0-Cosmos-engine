# T-B simple: does feeding the stone its own D line, phase-locked, keep it ringing? Predeclaration (before any run), Dec 13 2026, Lumen.

Script tb_simple.py.
- Field layer v3: S, D, chi live; g = 1e-3; D edge fed sqrt(2u_edge); R 200; T 1200; fed HB start.
- Return: the stone's own outgoing 2w line, injected at r_f = 165 by a total-field/scattered-field split. Amplitude eps = 0.5 x the stone's outgoing amplitude, tracking (a/a0)^2. Ramped on over t 50-70.
- Arms: base (no return); mirror (in step with the outgoing line at r_f); inverted (half a cycle off).
- Which arm credits S is NOT predicted: the free-wave overlap is about 0 (-7e-4).

Injector check (empty sea, fixed 2w, before the main runs):
- I1 leakage: the max |q| in the scattered strip r_f < r < 169, over t 70-300, is < 1e-2 of the incident amplitude.
- I2 arrival: the incoming |q| at r = 60 over t 200-280 matches the incident amplitude within 2%, and its phase matches the discrete-dispersion prediction within 0.05 rad.
- If I1 or I2 fails, the main runs do not go.

Main runs (scoring window t 400-1200; drain = slope of the stone energy, r < 30):
- B0: the base drain reproduces v3 R200 (6.13e-4) within 1%.
- C2: ledger (E_total + sponge + chi edge - injector work) drift < 1e-3 in every arm.
- Reading per return arm (only if B0 and C2 pass):
  - MAINTAINED: |drain| <= 0.1 x base drain, AND the stone's period is within 0.5% of base.
  - SLOWER RINGDOWN: drain reduced by > 10% of base but outside the maintenance band.
  - FASTER: drain increased by > 10%.
  - NO RESOLVED EFFECT: otherwise.
- Reported, not scored: injector power (injected work per time) and the stone's period.
