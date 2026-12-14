# X2 | One held stone, one emitted line
14 December 2026 • Proposed for independent reread • Ruler-dependent

[Predeclaration](https://drive.google.com/file/d/1mjX4h3chsLPkW_I3cQABU5ch_TTdsOV0/view) · [Design, A2–3 and ruler note](https://docs.google.com/document/d/1YkqnSFX5LU9Aga2h7t8AcxU-vHxd-82e7JefrQSrGNo/edit)
Base miahpenn/0-Cosmos-engine 6ea3ea990c851671cadc4fbd48717ca05d394af7. No protected writes, production evolution or acceptance. The experiment evolves a reduced model explicitly. The static family is an input. No statement about actual ring-down over a resolved cycle follows from T=1.

## What closed

The stone lost 0.00032675435134 action units. The signed radiative debit and birth credit were equal and opposite. At 128 steps a single stone emitted 0.0006206998030 toy energy units. Total comoving energy plus pressure work closed to 2.642e-12 of initial energy, and the emitted sector separately closed to 3.511e-10 of injected energy. The latter matters because the injected energy is only about 7.49e-7 of the initial total.

The measured family with only X2 switched off does **not** recover the old cosmology to 1e-10. Final Pi differs by +3.06808e-6 relative. Amendment 3's matched sea-law control does recover it. Both controls are saved.

## Source audit and action reconstruction

Inputs are copied under archive from [folder 4](https://drive.google.com/drive/folders/1jCsTRJx5WvPaZGJx8cuU1Vr1Gfmnvguo), with hashes in SHA256SUMS. family.npy and family_out.txt give E within 25, N=E25/w, and total D power at 40. Neither J nor the isolated second harmonic is stored. The solver's D flux sums n=2 and n=4. The N=95 proxy and the 0.70 charge were excluded.

build.py uses the archived hbu.py fields and diagnostics and a NumPy block-tridiagonal Newton solve for the same equations. SciPy was unavailable. A Gaussian seed was followed by continuation, with no evolution or fitted rate. The harmonic basis is S1,3 and D0,2,4, 48 phase samples, dr=.05 and box 120. All 21 knots passed the filed comparisons. Maximum fractional total flux discrepancy 6.23e-11. The restricted local branch has decreasing J with w. This is a branch-selection test, not a new stability proof.

For each knot J60 = integral of cycle-mean S_t²+D_t² over r<60 divided by w. E60 is archived E25 plus reconstructed aperture correction. P2 is archived total D power less reconstructed D4. At the host J=90.4273120332 (N=94.8226249205), E60=180.139008722, E25=180.115576036, P4=9.42473e-11, P2=6.20271090537e-4. The J and E anchor matches Dot's fine grid. The coarser grid in the supplied readback gives total D power 5.85383e-4, about 5.6% below the fine-grid value. Time refinement does not remove that spatial uncertainty.

Cubic Hermite E(J) uses tabulated w as the slopes. w is the derivative of that interpolant. P2 is linear in J. Quadratic interpolation across u=.98,1,1.02 supplies the analytic fixed-J derivative. No extrapolation. Initial 2u E_u/E = .738768079. For comparison the archived direct explicit potential integral gives about .73863. The full energy includes the pocket once and subtracts the same-u sea. The global floor remains in the pinned cosmology. X1, X6 return, X7 conversion, X8 and S leakage contribute no transfer in this test. No uptake coefficient was used.

## Clock and ruler

Production lambda = 1568887.2835676211, K=8 pi, beta_D=-.04. The law in stone units contains no lambda. The gravitating energy weight is W = (K/lambda) n_com, with n_com=0.00828835136226 fixed by matching the represented stone density at this ruler. Changing lambda with n_com fixed and renormalizing n_com to hold density fixed are different experiments. No lambda scan was performed. This is one representative type of stone in a homogeneous population. No packing, isolation, spatial interaction or physical abundance result is inferred.

We used one toy time per cosmology time as a test convention. H/m_S is open. a=1, phi=0 gives u=1. Pi and spectators are taken from the pinned present-day constructor. Stone and cold populations use the .93/.07 weights transported from today's phi, replacing all effective dust. H starts on the positive constraint root. This is an artificial matched initial slice. Initial H=.0060557194362. T=1 is shorter than one stone cycle. The power is a cycle-averaged closure assumed throughout.

## Signed ledger

For each explicit midpoint birth j, Omega=2w, q_j=a_birth sqrt(Omega²−2u_birth), dN_j=W P2 dt/Omega. Each q stays fixed. Provisional half-step births enter the midpoint force only and are discarded. The accepted population gains one distinct cohort per step. Initial k=3.525961004. First and last accepted q at 128 steps are 3.526045646 and 3.547575442.

With epsilon_j=sqrt((q_j/a)²+2u), hot comoving energy U_h=sum N_j epsilon_j, comoving pressure C_h=sum N_j (q_j/a)²/(3 epsilon_j). Q_h=beta_D (U_h−3 C_h). The hot comoving rate is W P2 −3 H C_h − Pi Q_h. The scalar receives the reciprocal charge. Stone Jdot=−P2/w and U_st dot=−W P2 + W E_u udot. No extra moving-share Gamma or separate floor is charged to the stone.

Finest signed amounts in gravitating units per unit comoving volume:

| Account | Change |
|---|---:|
| Stone X2 | −8.24134087966e-11 |
| Hot births | +8.24134087966e-11 |
| Hot redshift | −2.13924707912e-13 |
| Hot mass work | +7.85385657374e-16 |
| Hot ending energy | +8.22002694454e-11 |
| Stone medium work | +2.42412518418e-9 |
| All-sector energy change | +1.25161654777e-6 |
| Integrated pressure work | −1.25161654806e-6 |

The medium increased stone energy while emission lowered J. Inferring emission from the sign of total stone energy alone would give the wrong answer. Do not subtract hot redshift a second time in the all-sector ledger.

## Filed bounds and refinement

| Steps | dt | Worst step / U0 | Worst cumulative / U0 | Hot mismatch / injected | Matched off max relative |
|---:|---:|---:|---:|---:|---:|
|16|.0625|1.066e-11|1.695e-10|2.246e-8|3.733e-13|
|32|.03125|1.331e-12|4.233e-11|5.615e-9|9.277e-14|
|64|.015625|1.664e-13|1.057e-11|1.404e-9|2.294e-14|
|128|.0078125|2.120e-14|2.642e-12|3.511e-10|5.194e-15|

U0=.00011001521367046723. Total uses delta(a³ rho) + integral 3H a³ p dt. All grids met 1e-6 and finest met 2e-8. Hot finest met 1e-6. Residuals fall by about four per halving. Endpoint J differences are below the declared 1e-11 floor. Hot endpoint changes shrink by about four. No claim of a rigorous continuum error enclosure.

Stage and accepted-state checks use 1e-10 relative plus the filed absolute floors. Eight measured-row faults per grid were detected, including balanced double transfer and duplicated mass exchange. Faults are synthetic reader challenges, not engine mutations. readback.py separately reconstructs midpoint family values in a cardinal basis and each endpoint's cohorts from birth records. The post-run integrated stone residual divided by emitted energy was 3.82e-10 on the finest grid.

Two off tests address different hypotheses. The matched comparison runs Patch B's independent sea-law RHS, inverting and projecting the split at each midpoint stage, against pinned cosmos_rhs in the same nine coordinates. All ticks passed. The second keeps the X2 runner's full stone law, with P2=0, no births and unchanged J. Its final Pi discrepancy persists under refinement because the initial charge fraction is .738768 rather than .75. The corresponding initial Pi derivative offset is (−.04)(.738768−.75) rho_st. No parameter was adjusted to suppress this signal.

## Reproduce

Use an exact LF checkout of the pinned engine. Unzip in a separate directory and enter X2. Work on a copy to preserve the receipts. CPython 3.12.16 and NumPy 2.3.5 were used with one OpenBLAS and OMP thread. Verify SHA256SUMS before running. The source loader verifies six pinned Git blobs. The solver verifies hbu.py and family.npy before loading their code and object data.

    python -B build.py
    python -B law.py
    python -B evolve.py /absolute/path/to/checkout/engine
    python -B readback.py

build.py regenerates knots.json. evolve.py regenerates receipt.json with all stages, accepted records, cohorts and controls. The opt-in entry point is run(N, True). run(N) leaves emission off. No simulation occurs merely by importing the module. No production files or defaults changed. No independent reread of this new run has yet been claimed.
