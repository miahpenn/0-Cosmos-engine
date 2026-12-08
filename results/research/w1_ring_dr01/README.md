# W1 ring: dr 0.1 slice (data only)

Made Dec 8 2026 by Wright on Jeremiah's go (grid 0.1 ring data only), committed here on his build go for DESIGN r2 FINAL (Drive 1OiCh4pM3mT8Su9Gr327RgrehVZcxjm1l). Read by research/w1_ring2/arms.py (sha256 pinned there).

## File
- `slice_dr01.npz`, sha256 `337e8286585de62aee3123eea9208d8ac2c778874468ebc16a43ea0383d135c6` (738706 bytes).
- Keys `dr0.1_{S,PS,D,PD,x}` (600 cells, r = 0.05 ... 59.95) plus `dr0.05_*` and `dr0.025_*` rebuilt by the same call.
- The solver log and the comparison script are kept with the project files copy (w1-ring-dr01), not here.

## Derivation
Same route as dr 0.05, 0.025 and 0.0125: `research/w1_fring_a6/prepare_spatial.py` at branch `claude/w1-ring-dr025` head 87cca534, clean tree, pinned env.

    OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 env/bin/python -I \
      research/w1_fring_a6/prepare_spatial.py <v10 kit> <Aster native.npz> slice_dr01.npz 0.05 0.1

- Harmonic-balance Newton solve (v10 hbfull_u.HB, harmonics (1,3)/(0,2,4), R fixed from dr 0.05), then the static phase through mapped(). Not interpolated or resampled.
- Seed: even cubic spline of the archived A1 member harmonics (hb_members.npz x_A1, g_A1), as for dr 0.0125.
- Kit manifest and Aster's native.npz / native.py sha256 checked against their build records.

## Solver residual
| dr | Newton iterations | residual |
|---|---|---|
| 0.1 | 2 | 1.513e-12 |
| 0.05 | 1 | 1.900e-11 |
| 0.025 | 2 | 1.196e-12 |

Controls: the dr 0.025 and dr 0.05 arrays from this call equal the committed `results/research/w1_static_slice/native_static.npz` bit for bit, and dr 0.025 equals native.npz dr0.025_x.

## Comparison with dr 0.05 at matching radii
dr 0.1 cell centres are dr 0.05 cell faces, so dr 0.05 is read at those radii as the mean of its two neighbouring cells (comparison only; the slice itself is not resampled). The dr 0.05 vs dr 0.025 column is the same reading one level finer, for reference. Max |difference|:

| field | band r | dr 0.1 vs 0.05 | dr 0.05 vs 0.025 | ratio |
|---|---|---|---|---|
| S | < 0.1 | 6.51e-7 | 1.63e-7 | 4.0 |
| S | 1 to 58 | 4.29e-7 | 1.07e-7 | 4.0 |
| PS | < 0.1 | 1.06e-7 | 2.51e-8 | 4.2 |
| PS | 1 to 58 | 6.33e-8 | 1.49e-8 | 4.3 |
| D | < 0.1 | 4.38e-7 | 1.30e-7 | 3.4 |
| D | 1 to 58 | 1.94e-7 | 4.99e-8 | 3.9 |
| PD | < 0.1 | 6.76e-7 | 1.49e-7 | 4.5 |
| PD | 1 to 58 | 1.72e-7 | 4.10e-8 | 4.2 |

Relative to each field's maximum, the largest is PD at 2.1% (centre); S and D are under 0.05%. The ratios near 4 are what second-order cell-centred data gives, so dr 0.1 sits on the same sequence as 0.05 and 0.025. A cubic-spline reading gives the same picture (checks.json).

## Entry numbers (last five cells, as engine/v55_initial.py checks them)
| dr | D - D_rest | S | PS | PD |
|---|---|---|---|---|
| 0.1 | 2.04e-8 | 6.2e-10 | 3.70e-9 | 1.100e-7 |
| 0.05 | 2.25e-8 | 7.8e-10 | 3.66e-9 | 1.112e-7 |
| 0.025 | 2.13e-8 | 3.6e-10 | 4.03e-9 | 1.060e-7 |

## Edge tolerance used
DESIGN r2 FINAL s1: dr 0.1 enters with 1.943e-7, the tightest value in the code (W1's dr 0.025 value). The largest
dr 0.1 entry number above is PD 1.100e-7. Lumen²'s word on the value is owed before the dry load.

From Wright
