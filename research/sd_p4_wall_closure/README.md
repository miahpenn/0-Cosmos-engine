# F23 wall closure: detached degree-five candidate

**Research-only, no engine import of this candidate, no change to CB2/F23/F20 pins, no recipe/fixture data, no evolution, no qualification or admission.** The moving-φ lane remains on the accepted operator. This folder is a candidate for independent review, not a new selector.

Control main: `22adf84051c9d198b238c767de05b499e3aeddee`; control `engine/sd_p4_weak_shift/wall_ops.py` blob `3abd71d0ef6d40b29e3bb1a9b6315b0b8f64ab96`. `geometry_solver.py` blob `c4887b779c31063722b243c9c82654dc71e7d04a`.

## Derivation

An outside review identified a valid wall concern but misidentified the four face weights as a derivative. They sum to one: the face row interpolates a **value**. The derivative condition is built into the ghost polynomial, and both D1/D2 use those ghosts. With dimensionless coordinate z=(r-R)/h, the current span is {1,z²,z³,z⁴}. Missing a generic fifth-order term produces O(h⁵) ghost error and O(h³) D2 error in the two outer rows.

Add z⁵ and use five interior centres z=-1/2,-3/2,-5/2,-7/2,-9/2. The same linear moment system at 0,+1/2,+3/2 supplies the face value and exterior ghosts. The Neumann condition remains zero slope, not zero value. The face weights, wall inward, are [99225,-44100,23814,-8100,1225]/72064. Compose the ghost and centred stencil exactly with rational arithmetic; round once and divide by h or h². This avoids evaluating large extrapolated ghosts as intermediate floating-point values. For DA use the same reconstruction on r³A; convert each ghost back to A with the existing (r_i/r_g)³ factor. At a quiet wall where X'=0, M=0 implies (r³A)'=0, without imposing A=0.

Only the last two D1/D2/DA rows and face interpolation change; earlier rows are byte-identical. The control is imported, not modified.

## Diagnostic evidence, not a new acceptance gate

Two independent analytic smooth profiles, both signs, nonzero shear at the wall satisfying A'=-3A/R, exact signed continuum H/M/CMC sources (not an EOS or a matter solution), and a deliberately wall-incompatible polynomial. No source is tuned to a stencil. Outer-four maxima on the polynomial positive arm:

| rows | control H | candidate H | candidate M | candidate CMC |
|---:|---:|---:|---:|---:|
| 32 | 2.8766e-7 | 1.4875e-8 | 5.7203e-9 | 5.5738e-9 |
| 64 | 3.5675e-8 | 9.2792e-10 | 2.0362e-10 | 3.4788e-10 |
| 128 | 4.4404e-9 | 5.7961e-11 | 7.0183e-12 | 2.1734e-11 |
| 256 | 5.5383e-10 | 3.6220e-12 | 2.4476e-13 | 1.3582e-12 |

H and CMC converge fourth-order; M exceeds fourth-order for this particular profile (do not claim a higher global design order). The wall-incompatible profile's H grows, from 1.71e-2 to 1.35e-1: the candidate is not a certificate of admissibility. All H/M/CMC signed profile/refinement magnitudes and face residuals are in `evidence.json`.

At 128 rows the dimensionless linear bordered radial-Laplacian condition number is ~1.20e6 for either closure; the candidate/control ratio is 1.00000033. No resolved positive eigenvalue in this sampled linear Neumann Laplacian (constant mode at roundoff). The *raw* second ghost L1 amplification rises from 25.55 to 64.25; the collapsed D2 wall row dimensionless L1 norm rises only from 5.24 to 5.35. This is not a proof of nonlinear, finite-time, or coupled stability.

A separate small **fixed analytic source elliptic algebra check** calls the unchanged `geometry_solver.equations` and `jacobian` with either operator. Starting from the same prescribed perturbation of exact geometry, five Newton updates at 32/64/128 rows give residuals below 4e-15 on this runtime. Candidate maximum solution errors 5.16e-8 / 3.37e-9 / 2.15e-10, versus control 1.85e-7 / 1.14e-8 / 7.10e-10. This verifies the operator ABI on a fixed source, not `solve()` or the coupled Action/shift refresh, and is not a physical state or time step. See `fixed-source.json`. The absolute global solved improvement is smaller than the local residual improvement.

## Repeat and integrate

Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0; BLAS/OMP threads=1. Five standalone assertion tests passed, including exact moments, byte-identical interior rows, analytic convergence, boundary-mismatch negative, radial shear and the fixed-source algebra. No pytest installed on the test machine; standalone invocation is equivalent to calling these test functions.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m research.sd_p4_wall_closure.test_candidate
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m research.sd_p4_wall_closure.audit
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m research.sd_p4_wall_closure.fixed_source
```

Next gate (separate candidate review): verify an independent implementation of moments and curvature; then bind a **new explicit operator identity**, face value and DA together. Existing `geometry_solver.solve` guards the old four-weight face, and the constrained step pins its operator bytes; neither may be quietly changed. Check manufactured full same-stage source/shift solve, wall-rate/current balance, two-reader H′/M′ and restart/veto parity on the separate candidate. Nonzero wall flux is not a reflecting-wall test; general reflected-wave eligibility and transmitting boundary are separate derivations. No accepted CB2, N1 or F20 verdict is changed, and no new long run is requested.
