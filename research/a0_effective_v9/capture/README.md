# A0 capture driver (PROPOSED, r7 Amendment 2). Build only: nothing here has run.

Built on Jeremiah's relayed "Draft and build" (22:06Z), after Finch's and Dot's reviews of r7.
Supersedes ../effective_capture_PROPOSED.py (3287bb41...).

| File | Role |
|---|---|
| build_capture.py | text substitution on ../effective.py (a8666c74), never runs it |
| effective_capture.py | the capture source; sha256 pinned in capture_driver.py |
| capture_driver.py | pin, gate, dryload (inert), capture (one ruler per command) |
| test_capture.py | 18 unit tests: build, recorder on a synthetic stand-in loop, seal wiring, gate |

effective_capture.py differs from effective.py by exactly four lines:
1. `capture_setup(r,sig)` after the sponge line: the actual runtime grid and sigma.
2. `capture_boundary(i,s,d,ps,pd,a,b)` before the observer: state and cached forces at boundary i.
3. `if i==n: break` before the F2 line: stop straight after the last boundary; exactly n steps.
4. `capture_drift(i,ps,pd)` after both first half-kicks and before either drift: actual drift velocities.

With T = 350.025, n = 14001: boundaries 0..14001, steps 0..14000, no step 14002.
Records: trajectory [4003,4,2400] ticks 9999..14001; q3_cache [4001,2,802] boundaries 10000..14000;
q3_drift [4000,2,802] steps 10000..13999; r.npy and sig.npy (actual runtime arrays).
The hooks copy into preallocated NPY v1 files and never assign to the live arrays. A missing,
duplicate or out-of-order boundary or step, or an extra step, stops the capture.
After the evolution each record is sealed and read back with ../readback_verify.py.

Runtime gate: reuses the hash-pinned Q3a checks (rounding, subnormal, x**3) and compares this
host with runtime_pin.json (CPU model, flags digest, cores, glibc, Python, NumPy, ghost-constant
hex). The pin is written by `pin` during the dry load, so the capture must run on the same
container as its dry load; a rebuilt container with another CPU fails the gate.

Run order, each on its own go: `pin` + `dryload` (inert, no evolution), then `capture --onset 90`,
then `capture --onset 80`, each one foreground command with OMP/OPENBLAS/MKL_NUM_THREADS=1.
