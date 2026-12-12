# A0 effective v9 code: build record (BUILD ONLY, nothing run)

Built by Wright, 2026-12-12, on Jeremiah's relayed go "Draft r7 and build" (21:47Z).
No engine run, no capture, no dry load. No packages installed. Text substitution only:
build.py never imports or executes the code it rewrites.

## Inputs (all hashes checked against the archive manifests)

| Item | sha256 |
|---|---|
| ringkit_v9_chk-b7-hb2.tgz | 08937f542c97372ace9e6f6de61879bdbd310d74d65c334589bcaacac9e59b11 |
| run_hb2.py (v9 member) | e01f548c75dc54e8a2500a369034dd9eb296895c22e439aea89b45ad2f0cf7e7 |
| fixed_box.json (v9 member) | ba5915b5d7444269ee4d22689f21438c6093e9b3fa0668ff3eb9c0500c7b2c84 |
| ringkit_v7.tgz (Drive 1wfK3zdRj0R6KYJ-KU87V8E-tPdVhBHEl) | b4e5bc0736f6f4c4e9a418530b25fe809a0c6b88bbe3dfb23e1c5c724807840a |
| evo.py (v7 member) | 96bf3bbf (full hash asserted in build.py) |
| dressedstart_w18995_dr005.npz (v7 member) | f3675f7111507a530b78694979d5c37f6ef57cfb7dfaec46270cab6d9a43cf95 |

## Outputs

| File | sha256 | bytes | status |
|---|---|---|---|
| effective.py | a8666c743f5dc90a22a4e7468a71c6a42a9e0ccb05516ceee0810e5d3afffa8d | 2065 | equals Finch's historical-route reference a8666c74 (independent rebuild) |
| effective_capture_PROPOSED.py | 3287bb41d6a35ecd860a6ebdf77c04d7e028a4a3faa6bccf31f361f432bd6d60 | 2098 | PROPOSED, never executed, review OPEN |
| initializer.json | per-array t0 hashes, grid check | | |
| ghost_constants.json | k, cos_phase, sin_phase, omega_v (decimal + hex) | | container values; re-record on host |

## effective.py vs v7 evo.py (the whole v9 change)

1. `run(...)` signature takes `rmax, sponge, observe` (run_hb2 passes rmax=120, sponge=90).
2. Sponge: `sig=0.3*np.clip((r-sponge)/30,0,1)**2` (onset 90 baseline; 80 for the second ruler).
3. Outer ghost: outgoing-wave condition on the D field only
   (`lap(d,np.sqrt(2),pd)`), using cos_phase, sin_phase, omega_v from the namespace.
   S keeps the v7 ghost `(r[-1]+dr)*bg` with bg=0.
4. Observer hook `if i%re==0: observe(i*dt,r,s,d,ps,pd)`, re = 8 ticks.

Integrator, diagnostics, grid and dt are unchanged from v7.

## Capture variant (PROPOSED)

One line before the observer: `capture(i,s,d,ps,pd,a,b)`. It sees the state and the
cached accelerations at every tick i before that tick's step. The historical observer
runs only every 8 ticks, so a per-tick capture needs this observer-only change.
Whether it is acceptable as the capture route is OPEN for Finch/Dot/Lumen review.

## Checks done

- Grid: npz `r` equals `(i+0.5)*0.05` exactly, 2400 cells; evo.py builds the same
  grid and uses `vol=4*pi*r**2*dr`. Matches Lumen's contract §2 convention.
- t0 arrays: float64 [2400] each; run_hb2 `--only-outgoing` passes them directly
  (no HB solve, hbfull.py exec'd but unused on that path).

## Not verified here

- Runtime on either named host; ghost constants on the host's libm.
- That drift velocities rebuilt from (ps, a/b, dt) match the in-loop values bitwise.
- NPY header length (128 B expected) for the capture file.
- The historical run ended at T=350 (n=14000). Recording tick 14001 needs T >= 350.025.
