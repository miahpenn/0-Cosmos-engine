F21 detached manufactured composition, exact engine base
fc1296b77195f505ef02c92a84d861aafe4cf618 (F23 merged).
Overlay only engine/sd_p4_coupled_step.py, supplied here; do not install as
a production caller. Python/NumPy/SciPy versions are recorded below.
PYTHONPATH=<overlay> OPENBLAS_NUM_THREADS=1 python stage_controls.py
PYTHONPATH=<overlay> OPENBLAS_NUM_THREADS=1 python composition_controls.py

Default off delegates byte-identically to the existing native vacuum PIRK
step. The detached field-only arm holds canonical q,p at the half-step
and re-evaluates F6 on every distinct PIRK operand. Shift remains zero.
For each half KDK, predict q,p halfway through that leg using the
starting lapse, solve W1 at the predicted q,p with fixed spatial metric,
and restart KDK from the leg's original q,p on that time-centred lapse.
The predictor produces a readback only. Rebind the endpoint lapse after
the last kick. K uses solved Kdot once; W4 and sourced trace residuals are
always separate. Lambda matter scales with lambda_m. Fixed-radius only:
traction readback, zero work, no effect on any checkpoint or ledger.
Fine grid light-crossing cap is a refusal, not a nonlinear stability proof.

The readback tracks 8 fresh geometry/endpoint receipts plus 2 kick-clock
predictors. The seven pre-final geometry inputs hold the same midpoint
canonical bytes. Stale receipt injection is rejected. No reproject at
stages. A qualification initializer must solve H/M against the identical
F6 source, declare background, and retain the exact accepted lapse.
Supplied manufactured time-convergence inputs are intentionally not such
an initializer. The 24/48/96 two/four/eight step ladder reaches tau=.012
on each fixed geometry width; full signed-state differences are recorded.
Nonzero constraint residuals remain visible. No science gate, physical
run, live fixture, deployment, acceptance or restart is included.
3.12.16 2.3.5 1.17.0
