# Q3a dry-control fixture (build only)

Declared on paper first: DECLARATION r1, Drive `15tIfRo8JBzSHcVHXUtWvolJsaingv_zg`
(sha256 582dae8b0b6cba683ea3d87f92182421455903f76b751bb0a8c2d69c46ba77e7), under Q3a r3
(Drive `1b_ZxVpm5uaoI6if0t3dqQbhaowGBNViJoaL3V5e8QWo`), Amendment 1
(`19anUkeTKQkQXnxIhVsTIpmSto2frWrVn`) and Amendment 2 (`1Pz2aq8F0Qo4KwfXI0hp_P5PFlfhqBFDE`).

**Not run.** Nothing here has executed a physics step. Running it needs Jeremiah's run go.

## What it is
- Integrator: pinned `pinned/evo.py` (sha256 96bf3bbf…824c), lines 5-9, 23 and 29 used verbatim;
  the fixture drives its own 40-step loop and does not call `run()`.
- Data: uniform S = -0.0375, P_S = 0.164, D = sqrt(2), P_D = 0 on all 2400 cells.
- Frozen final step N_s = 40; scored end state is boundary 40. Faces J = 300, 800.
- Paper end state (declaration Sec 3): S in [0.0856685, 0.0947139] (+/- 1e-8 rounding) at
  cells 299, 300, 799, 800; F_S,end >= 0.69169 (J300, floor 0.0094247) and >= 1.84451
  (J800, floor 0.0251327).
- One sealed capture. The only reader change is dropping F_S,end = pi(r_L S_L^2 + r_J S_J^2)
  from C at the end endpoint (`reader_c.py --omit-fs-end`).

## Order (`run_all.sh --execute OUTDIR`)
1. `selftest_grad.py` algebra check of the allowance partials (no force, no step).
2. `capture.py --execute` one capture of every KDK stage, manifest, completion record.
3. `stagecheck.py` bitwise per-step stage checks against an independent exec of the evo lines.
4. `reader_r.py` exact R per face.  5. `allowance.py` B_update per face.
6. `seal.py` seals capture, stage checks, R, B_update and the fixture source.
7. `reader_c.py` intact C, then `--omit-fs-end`.  8. `verdict.py` scoring per A2 C3.

`capture.py` without `--execute` only checks the evo file sha and line text.

## Host (DECLARATION r1 Amendment D-3, Drive `1szwFeZNI_6pfQ5FXqbqGb5_AlC8LzrpK`)
This thread's own container: Intel(R) Xeon(R) Processor @ 2.10GHz, AVX-512, glibc 2.39, Python 3.13.18,
NumPy 2.5.3. It replaces D-1's EPYC (`1nu7ZUzY3t9egIEMJuJz9qnh0EazQ3vuM`). D-2's retries
(`1--aXmpXQF6C9OUd6uQUEnUVBtrRYpzzF`) and the two `.github/workflows/q3a-dry-control*.yml` files are unused
and stay as they are. Capture and replay run in one command, `bash run_all.sh --execute OUTDIR`, on the
same container, well inside the 10-minute foreground limit. `bash run_all.sh --preflight` takes zero steps.

## Pre-go items from Finch's review (D-3)
- `gate.py` runs before the first step (preflight, and again inside `capture.py`): exact host, versions,
  threads 1, round-to-nearest-even and no flush-to-zero or denormals-are-zero (scalar and array), and
  `x**3` within 4 ulp over the declared operand ranges. A failure stops with zero steps.
- `stagecheck.py` also checks the starting arrays against the declared constants and `x**3` on every
  captured operand (cells 0-802) within 4 ulp, the assumption of declaration Sec 2c.
- R holds a face-flux correction, -(h^2/4)(Phi(q1,a1) - Phi(q0,a0)), and no S end-storage term, so the
  one omission changes C only.
