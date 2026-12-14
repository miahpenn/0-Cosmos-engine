# Field layer v1: S, D, phi live, fed start. Predeclaration (written before any run), Dec 13 2026, Lumen.

Model (toy units, r2 field layer):
- U = S^2/2 - u D^2/2 + (S^4+6S^2D^2+D^4)/8 + u^2/2, with u = exp(-2 chi), where chi = beta_D (phi - phi_0).
- Equation for chi: chi_tt = Lap chi + 2 g u (u - D^2/2), with g = kappa beta_D^2.
- The phi self-potential slope is neglected on the stone's scale (Inferred). g is a knob; its physical value is OPEN.
- Energy: E = Int[ S,D kinetic + gradient + U + (1/g)(chi_t^2 + |grad chi|^2)/2 ].

Fed start, no kick:
- (S, D, S_t, D_t) come from the harmonic-balance stone (omega 1.8995, dr 0.05, R 120) at phase 0, with its outgoing radiation field already present.
- chi starts in the stone's own static field: the discrete Poisson solve of Lap chi = -2g<1 - D^2/2>, cycle-averaged. chi_t = 0.
- The D sea is shifted to sqrt(2u(r)).
- S and D have a sponge from r = 90 to 120 (as in Q5). chi has an outgoing (Sommerfeld) edge.
- dt 0.025, T 400. Runs: g = 0, 1e-3, 1e-2.

Bands (fixed now):
- C0 reproduction (g = 0): the ring-out of the stone energy inside r < 40, from a slope fit over t = 100-400, is within 5% of P = 6.20e-4 (HB, Q5).
- C1 smooth start (g = 0): the flux at r = 40, averaged over t = 40-60 (before any reflection), is within 10% of its mean over t = 100-400. That is, no start-up burst.
- C2 ledger: E_total + cumulative sponge loss + cumulative chi edge loss drifts by < 1e-3 relative over the run.
- T1 charge (g > 0): the period-averaged r*chi at r = 60 over t = 100-400 is within 3% of the prediction g * 2(dE/du)_J / (4 pi) = 10.589 g (from 2 * 66.53, charge_check). The t = 0 value is FORCED by the start; only persistence is earned.
- T2 back-reaction (g > 0): DIAGNOSTIC only. Change in ring-out rate vs g, compared in sign and rough size with the held drain u-slope (+4.67 to 5.0) times the stone-weighted d ln u.
