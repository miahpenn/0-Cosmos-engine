# Track A research entry point: checks before scoring

Reference checkout 4027f7255311db351d21cd23809d75c402c8fc04. The six
production source blobs are checked by the existing Patch A/B loader.
No field run, protected edits, clock selection or production activation.

- 54 matched A3 frozen states: exact legacy delegation, each projected
  derivative and rho/pressure independently within 1e-18 + 1e-10 |ref|.
  Matched composition is the sea limit and has zero hot/held contribution.
- Held-source counterexample: on the archived host, same density as cold
  free S but the signed change in Pi-dot must match the fixed-action charge
  difference. A3 must not erroneously cover this case.
- Finite momentum: match cohort density and independently differentiate
  energy at fixed q, a (delta phi 1e-5; absolute 1e-16 + relative 1e-7).
  Identical-q splitting, cold limit, inappropriate opt-in, duplicate dust
  and unsupported inputs are separate controls.
- Archive readback: seven original cell records, all 36 reported means
  across their own windows/apertures, extrema .7558/.7711. No fit; no
  inferred current composition. The fixed #508 0.76 is not the default
  phi-following reference in this harness.
- X2 optional regression only: explicit test clock 1, no new rates.
  Per-step arms and births are compared with the saved 16/32/64/128 A4
  records; require individual signed legs within 1e-18 + 1e-10 |ref|,
  reject the missing debit, missing credit and balanced duplication.
  Final state uses 1e-14 + 1e-10 |ref|. Bounded total/hot gates retain
  the A4 tolerances. No release, return, cooling or scientific admission.

## Design r1 alignment, before the revised check
Free S in this milestone is cold only. The fixed-q derivative ruler is
nonzero in hot D. Initial held fraction is an explicit input on the
production-matched S share, holding total density and cold D fixed.
At 0/.5/1, require the predicted signed source change within the A3
tolerance. Reject out-of-family starts rather than extrapolate. Compare
all projected steps over T=1 at 16/32/64/128 using the published midpoint
pattern, in identical nine-slot coordinates and the A3 tolerances.
During implementation the new composition oracle initially compared a
comoving weight to a density derivative. Corrected the oracle by dividing
by a³; no band changed. The first check stopped at C3, before C2/C6 below it.

Final additional controls: compare hot pressure and scalar charge against
each saved midpoint, check worst cumulative (not only endpoint) energy
closure against A4 bands, and reject the reversed birth credit.

## Review supplement for 2155f05

Exploratory replay already revealed coarse coordinate errors and an
undetected zero scalar credit. Keep all original gates and record these
additional regression criteria before scoring this revision.

* Start once per grid from the matched present state. Carry midpoint()
  with transfers off for T=1. Compare the nine mapped values after each
  step to legacy midpoint without resetting populations. Record maximum
  |difference| / (1e-18 + 1e-10 |reference|) and misses at each N.
  Require ratios 3–5 on successive doublings 16 through 128, and no
  misses at 128. This separate convergence test has known coarse misses.
  Require unchanged comoving populations and no spontaneous transitions.
* Independently calculate signed medium and expansion rates from input
  weights, momenta and fixed-action energy on a mixed fixture with
  both signs of Pi. Require original A3 absolute and relative bands for
  each ledger entry. Cross-check held charge by centered fixed-J
  differentiation with the same step and band as finite momentum.
  Require rejection of omission, reversal and duplication for each
  entry, including scalar credit, and balanced duplication of each
  medium exchange with its matching credit. Check aggregate credit
  against the sector transfers in the archived X2 midpoint loop too.
* A step leaving the supported action interval must raise ValueError.
  No static-fold release, conversion or extrapolation. No new physics.

Implementation note. The first supplement run stopped before the ledger
fixture because the projected loop had reused x as a tuple. Retain the
original mixed State separately. No thresholds or cases changed.
