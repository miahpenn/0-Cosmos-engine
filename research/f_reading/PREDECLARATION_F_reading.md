# F reading on today's main: scoring detail. Written before the full arms, Dec 13 2026, Lumen.
Bands are the DESIGN's (Drive 16jb1hiQ...), with these specifics and with what was already seen stated:
- Seen before this file (10-step checks):
  - register-only arm = main bit for bit;
  - F holds 0; the site log has 9 sites, 4 of them in vendor vacuum_bssn.py;
  - N4 identity 5.5e-13 against its 1e-14 band: N4 FAIL as written (my band ignored the solve's rounding; kept).
- Arms: B (no ring), main origin/main 6ea3ea9, this machine (Intel Xeon, not the 9V74). To t 1.6455: B1 = 1097 steps (dt 1.5e-3), B2 = 2194 steps (dt 7.5e-4). Modes: off (pure main) and F.
- N0 guard: the reg arm equals off bit for bit (done at 10 steps; reg is a no-op by construction beyond that).
- N1 push: P(t) = K[0] - mean K[1..5], binned to 0.033 in t. Rate = the OLS slope over the whole span. Error = the spread of slopes over blocks of five intervals / sqrt(number of blocks).
  - PASS for F if |rate| < 1e-15 per unit t AND |rate| < 2 x error, at both dt.
  - The off rate is read and reported (Dec 7 record for the old rows: +0.3 +- 0.4 and 0.0 +- 0.3 e-14).
- N2: max centre |H| (cells 0-5), every 10 steps. PASS if F <= off x (1 + 1e-6) at the comparison points (max over the run, and the end).
- N3 must-fails: mf1 (row-0 diagonal x(1+1e-6)) and mf2 (row-0 rhs + 1e-10), 100 steps of B1, in off and F. The effect is the max |alpha_mf - alpha_clean| at step 100 and the max |P_mf - P_clean|. PASS if F's effect is within a factor 2 of off's for both faults (F hides nothing).
