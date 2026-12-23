# F23 constrained step: stage contract (Big L, r4)

Source draft: `engine/sd_p4_constrained_step.py`, off by default, called by nothing. No N1 or archived state is stepped, and no launch. The numbers come from made-up states and are **diagnostic, not evidence**. r2 takes in Finch's correction to section 2 (r1 was `d168efc6`) and refines rows, shells and time one at a time.

**In one line:** only the matter and one wall number are carried. On every stage the CB2 operator's own rows rebuild the geometry from that stage's matter.

## 1. What is carried

| | meaning |
|---|---|
| q | S and D at the n shell centres |
| p | canonical momentum on the action's own basis, p = M a. Extensive, so it takes no metric factor when the metric changes |
| X_w | X at the wall, r = 12. The metric is X^-2 (dr^2 + r^2 dΩ^2) with a radial shift B = r f, so the wall's areal radius is 12/X_w. X_w = 1 at the start |

Everything else follows on each stage: X, A, K, N, Kdot, and the shift coefficients b. The clock is wall proper time: N = 1 and B = 0 at the wall.

## 2. How the wall number moves, and why that agrees with the constraints

Isotropic form is kept if r f' = (3/2) N A. Then Xdot = X N (K/3 - A/2) - X f + B X'. At the wall N = 1 and f = B = 0, so

**dX_w/dt = X_w (K/3 - A_w/2).**

The solve asks for X(12) = X_w and X'(12) = 0. That is one condition more than X needs, and it fixes K. Is X'(12) = 0 kept by the motion? Differentiate Xdot at the wall, with X' = N' = f = B = 0:

(Xdot)' = -X (A'/2 + f') = -(X/2) (A' + 3A/r) = -(X/2) j(12).

The last step is the momentum constraint. The field has zero slope at the wall, so j(12) = 0, and in the continuum the wall law and the solve agree. With a current at the wall they would not, so the step refuses one.

**On the grid they agree only up to a defect (Finch).** The weak shift and point A are not identical. With delta = A - (2/3) r f'/N and R_M = A' + 3A/r - j at a wall where X' = N' = 0, the true rate of X'(12) is

-(X_w/2) (j_w + R_M - 3 delta_w/12).

Every stage reads A, A', X', N' and the rate of X' at the wall by a fit through the last six rows that assumes no slope, and records the rate and this expectation side by side (`Stage.wall`). Zero current alone is not taken as a pass, and a current is judged on its own, because in the sum it can cancel against delta.

**What the current check can't see.** The field basis has zero slope at the wall whatever its shells hold, so the current it gives there is always zero. Matter that leans would be bent straight without a word, which is the kink that failed the first F23 run. A fit through the last six shells can't settle it either: it sees a slope that isn't there (6.8e-5 on a smooth reflector at 1024 shells) and misses one that is (2e-6 on a polynomial that vanishes on those shells). Both cases are Finch's and are tests.

**So a start is qualified by a receipt.** `SlopeReceipt` holds the true slope at the wall of the function the samples came from, as intervals, bound to the exact samples, the chart and the code, made by one and checked by another. Inside +-1e-6 (the CB2 gate's cap on that same derivative) it passes, outside it fails, across the limit it is unresolved. No receipt means unqualified, and only a scope that begins "made up" may run that way. The fits (`q_lean`, `v_lean`, `j_lean`) are recorded on every stage as diagnostics.

**Not settled, and needed before N1 (Finch):** a boundary rule for later stages. A slope and current interval from the actual stencil, with a remainder bound and sample error, validated on smooth and planted-current controls with rows and shells refined apart, and frozen before use.

## 3. One stage, in order

1. Take this stage's (q, p, X_w).
2. Newton on the point rows H, M, X(12) = X_w, X'(12) = 0, lapse, N(12) = 1: `geometry_solver.equations` and `jacobian`, with density, current and stresses from `Action.point` at the current iterate.
3. Shift from the weak momentum row at that X and N. With p given it is linear and needs no iteration.
4. dq and dp from `Action.evaluate` with **this** stage's N, X and b. dX_w from this stage's K and A.
5. Form the sources again on the returned stage and judge every row there (`LIMITS`, the CB2 producer's own). A small last Newton update is not enough.
6. Ask CB2's own `candidate()` for the shift, from the velocity this stage has just found. It has to be the same shift.
7. Hand back one record: inputs, geometry, shift, rates, all under one digest, which also binds the residuals, the wall traces and the rates the drift is made from. The step may only use a record whose inputs are the ones it asked for.

The step is classical fourth order: four stages, then the update. Nothing is committed until all four stages and the end-state checks pass.

## 4. What is CB2's and what is new

Unchanged files used: `action.py`, `geometry_solver.py` (`equations`, `jacobian`, `split`, `blocks`), `shift_proposal.py` (to compare).

New lines, each to be reviewed:
* the wall value X_w in the spline to the shells and in one row. At X_w = 1 both are CB2's
* the shift from p instead of v. It matches `candidate()` to 8e-18 where the shift is 2.9e-6 (t1)
* warm start from the last stage. It is carried in the checkpoint, so a restart repeats the same arithmetic
* the wall law and the time step

CB2 tested X_w = 1 and a uniform background. It did not test X_w ≠ 1 or motion. That is what section 5 is for.

## 5. Checks that the solve does not enforce (made-up states)

"Carried" means advanced by its own evolution equation, which the solve never uses. "Solved" comes from the constraints at the end.

One thing refined at a time, T = 0.5 (`refine.py`, `refine.txt`):

| bump at the centre | 32 rows | 64 | 128 | 1024 shells throughout |
|---|---|---|---|---|
| X | 4.5e-8 | 2.8e-9 | 2.9e-10 | |
| A | 3.7e-8 | 2.4e-9 | 1.7e-10 | |
| K | 1.42e-9 | 1.41e-9 | 1.41e-9 | not a matter of rows |
| H′, engine's own reader | 2.8e-6 | 2.0e-7 | 1.3e-8 | fourth order |
| M′, same | 2.3e-6 | 3.3e-7 | 4.2e-8 | third order |

| same, 32 rows throughout | 256 shells | 512 | 1024 | |
|---|---|---|---|---|
| K | 2.25e-8 | 5.6e-9 | 1.4e-9 | falls by 4.0: second order |
| wall balance | 6.0e-9 | 1.5e-9 | 3.8e-10 | falls by 4.0 |
| X, A, H′, M′ | | | | unchanged |

So K's second order is the shells alone: the shell-wise constant metric, F23's declared limit.

**Matter at the wall:** H′ there falls only by about 2 per doubling of the rows (2.7e-8 at 64, 1.4e-8 at 128). In a one-step probe its largest value sat in the last two rows.

**Corrected Dec 23, 2026:** this section first called that slow fall "the open first-order wall remainder". It came from the made-up start, which breaks q''' = -(2/R) q'' at the wall. The slow part reproduces, and by T = 0.5 it sits at r = 11.16 and 11.39, so it has moved in from the wall. With a start of the same size that keeps the conditions, the three outer rows fall 6 to 8 times per doubling (`7_coupled.txt` in `F23-wall-rule-bigL-r3.zip`). So it's no evidence of a wall error in the step. The operator's own wall error (Neumann cubic) is separate and stays open.

The wall balance is signed: m = r_a U^2/2 at the wall (X' = 0 there), dm/dt = -(1/2) r_a^2 p_r U, with r_a = 12/X_w and U = -r_a (K/3 - A_w/2). Pressures carry the coupling.

Order in time, alone: 3.94 (bump) and 3.96 (matter at the wall).

**Planted faults, both caught**
* Each stage fed the previous stage's lapse, metric and shift: order in time drops from 3.98 to 0.98.
* The shear left out of the wall law: X carried less solved is 2.14e-6 at 32 rows and 2.13e-6 at 64. It does not fall.

## 6. Not covered

* a judged boundary rule for later stages (section 2)
* packets; the archived background or its evolution; a moving medium (held fixed here)
* long times, and a wave arriving from outside and focusing at the centre: T was at most 1 in the prototype and 0.5 here, and the bump already sits at the centre at the start
* the operator's own wall error (Neumann cubic): separate, open. This line first read "the first-order wall remainder: seen"; what was seen came from the start (section 5)

## 7. Before any N1 use (Finch, Dec 22)

saved CB2 inputs replayed on the integration commit; time and space refined separately; independent H′ and M′ readback; restart and late-veto tests on this path; full-row stop rules; sizing on N1's own box, coupling and spacing, including the first inward arrival. F21's and F22's gates stay pending for F20 and lend this path nothing.

## 8. Tests in the draft (22)

operator bytes; saved CB2 input through the installed solver, bit for bit on the pinned runtime (64/1024, both samples); the new stage on CB2's matter from p, within 1e-13 of the packet; off by default, no caller, F21's blob unchanged; same-stage inputs; order in time on two states; carried against solved, rows and shells apart; the engine's own reader for H, M, H′, M′; wall defect recorded; two planted faults (stale geometry, wall law without the shear); a start qualified by its receipt only; the two cases that fool a fit; the stage digest binds what it was judged on; a current refused even where it cancels in the wall sum; refusals; restart in a fresh process, byte for byte; stale, foreign, damaged and repeated checkpoints refused; late veto and a failed write change nothing.

The guard files (`tracefree-ricci-proper-radial.yml`, its audit tool and its test) list exact engine blobs. Going by F21 and F22, they will need entries for the new files. None is added here.

## 9. The wall rows by name (Dec 23, 2026)

`Settings.wall` picks the operator's last two rows and the face row. **"degree 4"** is `wall_ops.py`, the rows CB2, N1 and F20 ran on, and the default: every stage keeps its bytes. **"degree 5"** is `wall_ops5.py`, Finch's candidate from #696 with one more term in the ghosts. It has to be named, it is in the run identity and so in every checkpoint, and no CB2, N1 or F20 verdict covers it. A packet step uses its field's choice on every row.

One solved stage, the same q and p on every grid, 2048 shells, made-up matter that touches the wall and keeps its conditions. Error against 512 rows of the new wall:

| | 32 rows | 64 | 128 | 256 |
|---|---|---|---|---|
| K, degree 4 | 7.5e-8 | 5.5e-9 | 4.0e-10 | 6.0e-11 |
| K, degree 5 | 4.0e-8 | 1.1e-9 | 2.9e-11 | 7.0e-13 |
| mass at the wall, degree 4 | 4.0e-7 | 3.0e-8 | 2.2e-9 | 3.2e-10 |
| mass at the wall, degree 5 | 2.3e-7 | 6.5e-9 | 2.1e-10 | 6.9e-12 |

**That table is one matter only, and it does not generalise.** A second made-up matter, 1024 shells, error against 256 rows of degree 5:

| | 32 rows | 64 | 128 |
|---|---|---|---|
| K, degree 4 | 5.9e-8 | 1.3e-10 | 8.8e-11 |
| K, degree 5 | 1.5e-7 | 4.2e-9 | 1.2e-10 |
| mass at the wall, degree 4 | 2.0e-7 | 6.1e-10 | 3.8e-10 |
| mass at the wall, degree 5 | 5.3e-7 | 1.6e-8 | 5.1e-10 |

Degree 5 is the worse one here on every grid. Degree 4 is helped by errors that cancel: its K error changes sign between 64 and 128 rows. Degree 5 only makes the ghosts smoother. Neither wall asks H or the lapse equation to hold on the wall itself, so degree 5 is not a repair of the wall and is not to be used as one.

With a quiet wall K gains the same way (5.7e-11 to 2.5e-12 at 128 rows). X away from the wall does not change: the inside sets it.

In motion (T = 0.5, 1024 shells, step 1/128):
* H' in the outer four rows falls 10 times at 64 rows with matter at the wall (5.3e-9 to 5.2e-10).
* **Carried less solved gets worse on coarse rows.** At 64 rows K goes from 2.5e-10 to 8.9e-10 and the wall mass from 1.5e-9 to 5.0e-9. At 128 rows they are equal, and the shells set them. With a quiet wall nothing changes.

**The outside reader is not the solve's wall.** `readback()` closes the wall with `lattice_wall`'s own degree-four ghosts. On a degree-5 stage its raw H and M in the last two rows show the difference of the two: H 4.6e-10 and M 1.0e-11 at 128 rows with matter at the wall. Take off the difference of the two sets of rows on the same stage and 3.8e-12 and 2.5e-16 are left, what a degree-4 stage reads. Both readings are kept, and no limit was changed. A caller that judges the raw M there at 2e-12 will refuse this wall.

Not shown: a wave reflecting off the wall, long times, the archived recipe, or anything about a current at the wall, which the step still refuses.

## 10. The solved wall (Dec 23, 2026)

**What was wrong.** Everywhere inside, a row has neighbours on both sides. At the wall it doesn't, and the missing ones were made up from one rule, that the slope is zero. Nothing asked whether the equations hold there. That left truncation at the wall in three places: the geometry's last rows, A at the wall, and the matter's last shell. Section 9's degree 5 smooths the first and leaves the cause.

**`Settings.wall = "solved wall"`** (`wall_solved.py`) replaces all three together. It has to be named. "degree 4" stays the default and its stages keep their bytes.

1. X and N next to the wall are 1, z^2 .. z^6 through the wall value and the last five rows. H = 0 and the lapse equation, both at r = 12, fix K and Kdot. There are no face rows. With l = K/3 - A_w/2 and R_A the defect of A's own rate, these equations give dm/dt + R_a^2 p_r U / 2 = R_a^3 l (C_w/3 - H_w/12 - R_A/2). So with H_w = C_w = 0 the wall mass changes by the work done on it, up to R_A and the rate of K.
2. r^3 A / X^3 is the integral of r^3 j / X^3, by the stage action's own quadrature. That closes R_A.
3. The matter's basis keeps q' = 0 and q''' + 2 q''/R = 0 at the wall, with five-point slopes inside. The old one took its last slope from one side, and the momentum's rate at the wall was only first order in the shells. The shift keeps its old basis.

**One stage moved along its own motion**, made-up matter at the wall, 4096 shells. Solved rate of K less Kdot:

| | matter one, 64 rows | 128 | matter two, 64 | 128 |
|---|---|---|---|---|
| parts 1 and 2, old matter basis | 1.5e-10 | 9.6e-11 | -6.6e-10 | -2.2e-10 |
| all three | -2.7e-11 | 6.1e-12 | -1.6e-10 | 5.8e-12 |

With all three it no longer depends on the shells (1024 to 4096). The rows set it.

**A wave off the wall, gravity on** (`bounce.py`). The start was fixed and sent before either side ran. Finch's reference is a separate solver of modes and integrals, with no engine code, and he compared all 57 common times. Largest gaps over the whole run, candidate code at 1024 shells:

| | 128 rows | 256 rows |
|---|---|---|
| wall mass against Finch | 3.6e-6 | 5.5e-8 |
| wall mass less its own work | 3.6e-6 | 5.7e-8 |
| raw H at the wall | 2.0e-5 | 4.2e-7 |
| raw M on the rows | 3.1e-6 | 2.0e-7 |

At 256 rows S is within 5.9e-9, D within 2.8e-9 and the wall pressure within 1.8e-10 of 8.6e-4. The largest gaps come at t = 3.5, as the wave arrives, and not at the end.

That run was made with the test code the engine file was written from. `bounce.py` repeats the 256-row one through the engine's own `trial()`: K, the wall mass and the wall pressure agree with it to 4e-12 at every step, and q at the end to 2e-13. (Run on `a2c0f347`. What came after changed a name and a refusal, no arithmetic.) At t = 7, less Finch: K -3.0e-10, X_w 4.1e-9, A_w -5.0e-12, wall mass 7e-10.

**Standard: 256 rows, for now** (Jeremiah, Dec 23). 128 is too coarse for an arriving wave. It is the least this wall will take outside made-up scopes. The older walls are not held to it, so that what ran on them can still be repeated.

**Made-up scopes only.** A start's receipt vouches for its slope at the wall. This basis also takes q''' + 2 q''/R = 0 there and would bend a start to it without a word. Until that is bound to the start as well, any other scope is refused, on any number of rows.

**Worse in places.** At the moment of contact in flat space, the new matter basis is about 5 times further off at the wall point than the old one at 128 and 256 shells, and level at 512. After the bounce it is 60 times closer over all shells.

**The step's limit** holds: the largest frequency times the shell width is 3.191, was 3.189.

**Raw readers.** The residual `Aintegral` only says that A is its integral. It is not the momentum constraint. `H_raw` (a fit with no slope assumed) and `M_raw` (differences of A) are in every stage's wall record. The solve doesn't use them. `readback()` still closes the wall its own old way, as in section 9.

**Not covered.** Packets: the packet step refuses this wall, because their jumps are not in A's integral. A moving medium, strong fields, long times, the archived recipe, live or activation. No CB2, N1 or F20 verdict carries over. Every identity changes with the code, so checkpoints made before this do not resume, whatever their wall.
