# Track A: supplied, separate S/D populations

Research-only homogeneous adapter on main 4027f725. One held bin uses
the qualified fixed-action family; free S and cold D use their sea
rest laws; hot D keeps each conserved comoving birth momentum. The
global sea floor remains in the existing scalar potential. No change
to production, Native V1, vendor, defaults or scientific admission.

`supplied_mixture(legacy, params, held_fraction=..., J=...)` replaces all
represented legacy matter, holding its total density and cold-D share
fixed. The fraction is explicitly of the remaining S share; none is
inferred from the archived cells. `evaluate` delegates to legacy unless
explicitly enabled. With resolved state, `midpoint` takes no transition
unless `x2_clock` is explicitly supplied. Its units are toy time per
cosmology time; 1 is the archived test clock, not a physical selection.
X2 drops held action and assigns exactly that radiative power to new D
cohorts. Return, release and cooling do not have code paths. The held
table fails closed outside supported u and common J. No long-background
conclusion follows from the resulting censored domain. Free S is cold
only here; released finite-momentum S needs the later R2 qualification.

Run at the repository root, with Python 3.12 and NumPy (verified on
3.12.16/2.3.5). Commands:

```sh
sha256sum -c research/sd_track_a/INPUTS.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m research.sd_track_a.check engine
```

See PREDECLARATION.md and receipt.json. A3 has 54 frozen comparisons
and 240 bounded projected coordinate steps. The supplied-composition
test compares 0%, 50% and 100% held on the production chart without
changing energy. At 100% held the signed Pi-source change is about
+1.08e-8, not zero. The #508 window-means readback and the resulting
composition range overlap, so those archived cells cannot identify
the held fraction. Four bounded X2 resolutions reproduce the saved A4
endpoint and cohort moments to the stated tolerances. Failure cases
exercise the research reader and guards, not production mutations.

### Interpreting the two recovery tests

The original 240 projected steps use the same nine coordinates in both
integrators. The review supplement also carries physical populations
without rebuilding them. Midpoint integration need not commute with a
nonlinear coordinate change. The latter test records every coarse-grid
miss and requires second-order convergence and finest-grid agreement.
Its ratio to tolerance uses the absolute floor even for near-zero slots.

### R1 safeguard

The static family minimum and the initial action gap cannot certify
release or rescue. The [R1 reversal and dwell study](https://docs.google.com/document/d/1lZKprH4mO4SUdV-tuBnaAkapFR94jLJn/edit)
reports delayed dispersal and sensitivity to preparation in a forced
flat toy. Keep field history for a separately qualified dynamical
handoff. On unsupported input or step, stop at the last accepted state
and report missing coverage. Never use a lookup failure as authority
to delete the held bin or create a free population.
