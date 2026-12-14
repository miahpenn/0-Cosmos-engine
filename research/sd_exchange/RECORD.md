# S/D exchange on 6ea3ea9 • 14 December 2026

Research only. Pinned miahpenn/0-Cosmos-engine at 6ea3ea990c851671cadc4fbd48717ca05d394af7.
[Design and amendments](https://docs.google.com/document/d/1YkqnSFX5LU9Aga2h7t8AcxU-vHxd-82e7JefrQSrGNo/edit) · [Bands filed before evaluation](https://drive.google.com/file/d/1t9KiCXQYTx7l7thoHKZZK0pIWJxmqUjN/view)
Amendment 2 controls. Amendment 1's fixed-action, matched-sea, hot-trace and independent-flux requirements still apply. The charge and return measurements in A2.3–5 were reviewed as reported, not rerun. Nothing here licenses a curvature run, calibrated population evolution or scientific admission.

## Reproduce

Use a clean checkout of the exact SHA with LF source bytes and unpack the research directory alongside engine. Preserve the supplied receipts or run in a copy. Windows tests used CPython 3.12.16 and NumPy 2.3.5. Run from the checkout root using UTF-8 redirection (PowerShell 7 or a POSIX shell).

    python -B research/ledger.py engine > research/A.json
    python -B research/check_b.py engine > research/B.json

Stop on nonzero exit. The first checks the signed legs and writes the A gate consumed by the second. The loader hashes the six source blobs before executing them in a separate package namespace. engine is read-only. No __init__, full ProductionKernel step, Native V1 replay, default registration, or vendor hook. The A gate checks the saved result and pins, not an authenticated receipt. A.json and B.json retain full precision values and the recorded runtime. SHA256SUMS records package contents except itself.

## A • the choke is a balanced error

A scalar exchange can conserve energy with the wrong amplitude. A source paired with its negative is therefore insufficient. On 19 eight-cell flat, homogeneous fixtures we evaluated scalar_rhs_arrays, scalar_projection and species_rhs at frozen inputs. Both lapse and field/density scale varied together, and all eight sign combinations of PS, PD, Pi were used at each scale, plus three zero controls. These synthetic states test local operators, not constraint satisfaction. Matched subtractions isolate the forces. The signed oracle differentiates an independent polynomial, exponential and mass law by complex step. Its constants use the production ruler. Every cell and reference leg passes the predeclared mixed tolerance. No fitted band.

Positive power credits the account. Normal field velocities in coordinate time are alpha times normal momenta. K here denotes 8 pi, L denotes the production quartic, b = beta_D and u = exp(-2 b phi).

* SD. Subtract the S force at D=0 and the D force at S=0. Multiply by PS and PD. The stress inclusion-exclusion E(S,D)-E(S,0)-E(0,D)+E(0,0) measures the shared store X. Its rate is 2 X (Sdot/S + Ddot/D), with zero limit at either axis. Add it once. Max |R_SD| = 6.353e-22.
* D–phi. Extract the D quadratic energy M from stress at S=0 after removing self quartic and common baseline. Its explicit rate is -2 b M phidot. Compare with Pi times the no-dust phi kick difference divided by K. Max |R_Dphi| = 2.275e-24.
* Dust–phi. Compare the rho-on minus rho-off Pi kick with the actual conservative dust energy derivative minus its zero-coupling counterpart divided by K r². The independent dust oracle uses d ln W/dphi, W = .93 sqrt((1+3u)/(1+3u_today)) + .07 sqrt(u/u_today). Rest current is not another energy credit. Max |R_mphi| = 1.655e-24.
* Separate floor and excess. At fixed phi, Dsea² = 2u/L in machine units. Uniform Vsea = -u²/(2L). Its derivative is 2 b u²/L. Add excess b u (D²-2u/L) to recover the full derivative. The explicit floor energy belongs only to the reduced description. Resolved fields already contain it. In a cycle average use mean D², including variance. The frozen tests do not measure an averaged charge.
* Faults are injected in measured rows, not engine code. Missing S work, doubled D work, doubled mixed store, omitted reaction, reversed dust, extra floor energy, nonfinite and three balanced duplications were all rejected. In each balanced duplication the sum passed and the legs failed.

Limits. The isolated fixture does not exercise shift, moving dust, fluxes, curvature, a wall or the stage caller. Do not equate local closure with a stone budget. For a fed edge retain signed energy flux of every field including phi, geometric work, imposed controller work and reference-subtraction changes on moving support. Count boundary power once if already in the measured flux. Neither a spectral line nor a census count is a second transfer. Vary the quadrature phases and edge radius before generalizing X6. The reported return fraction is not a capture coefficient.

## B • the choke is the representation

resolved.rhs delegates to cosmos_rhs unless explicitly enabled. It accepts a separate Population only in enabled mode and rejects retained effective dust. All densities in this module use cosmos units. Baryons, radiation and shear retain their original equations. No independent Gamma is added. The compatibility parameter exchange_Q in pinned cosmos_rhs is ignored by that function, so it cannot implement a transfer.

For unit comoving stone number normalization, supply a law(J,u) giving E, omega = partial_J E and partial_u E at fixed J. The reference law is J sqrt(1+3u), not a fitted stone. beta_st = 2 beta_D u partial_u E/E. Net stone transfer T = returned - emitted gives Jdot = T E/(rho_st omega) at fixed comoving number. This one-bin formula does not describe changes of stone count. Hot receives -T-C, cold receives C. X1 release, X2 family rates, X6 uptake and X8 remain uncalibrated. C is an artificial energy reclassification in the tests. Redshifting is already in the pressure work. A physical conversion needs a number and residual kinetic-energy rule to avoid charging cooling twice.

A single cohort with fixed q has k²=(q/a)², m²=2u and p_hot=rho_hot k²/[3(m²+k²)]. The phi source is Q = beta_st rho_st + beta_D (rho_cold + rho_hot - 3 p_hot). Each component pays -Pi Q_i. The phi equation receives +Q. The homogeneous check is sum of density derivatives plus Pi(Pidot+Vprime) + 3H(rho+p) = 0. V includes the global sea once. One q cannot describe continuing births at different a or different comoving momenta. Use multiple cohorts or a validated closure before such an application.

Matched recovery requires zero hot density, zero transfers, reference stone law, and the same composition as production at that phi. With g_s=3u/(1+3u), project c=cold+g_s stone, s=(1-g_s)stone. Differentiate both, including g_s dot = -2 beta_D g_s(1-g_s) Pi. This recovers moving-share bookkeeping. Adding Gamma again duplicates it. A different fixed-action charge changes the phi derivative even with every transition off. Hot pressure also changes Hdot independently.

54 states (3 a, 3 signed H including zero, 3 phi, 2 Pi signs) passed all nine projected derivatives, density and pressure. The maximum absolute error was 1.356e-20 rounded up and maximum nonzero relative error 1.491e-15 rounded up. Default calls agreed exactly. 72 synthetic checks covered q=.01,1,100, both Pi signs, three H and four power patterns. Maximum absolute continuity residual 3.177e-22 rounded up. Four invalid uses were rejected. These are RHS tests only, including deliberately off-constraint rulers. No integration or claim about accumulated drift.

## Open

At fixed beta_D varying L changes both gravity and phi response. Distinguish alpha-1 in F from the mass factor u above. The curved derivation's toy D boundary sqrt(2u) becomes sqrt(2u/L) in machine fields. The compactness extrapolation at 3 pi is a regime warning, not a trapped-surface calculation. No resolution of #623, Cassini screening or H/m_S is implied. No protected paths changed.
