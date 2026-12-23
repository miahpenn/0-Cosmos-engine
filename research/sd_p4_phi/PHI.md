# φ on the packet step: contract (Big L)

`engine/sd_p4_scalar_step.py`, off by default, called by nothing. All numbers here come from made-up states and are **diagnostic**. No recipe, N1, archived or live state was stepped, and nothing here approves a run.

**In one line:** the packet step with φ moving. φ waves on the shells beside S and D, sets what D and the packets weigh, and is pushed by both, all from one action.

## 1. What is new, and what is not

New: one file. Changed: `Kinks.__init__` in `sd_p4_packet_step.py` takes an optional argument, `step=None`, used in five of its lines. With the default the step gives the same bytes as main's (`b7806f1b`, with #699 in): 335 stage records, the states, three meetings and three readbacks, on both walls.

A φ that is zero and feels nothing (β = 0) goes through every line of the new file and leaves the packet step's bits, on both walls. With no packet it leaves the field-only step's.

Carried on top of the packet step: φ on the shells and its canonical momentum. A packet's mass is no longer a number but m² = bare + pull·u: 0 and 2 for a free D ring, 1 and 3 for a free S ring in the sea, as in `sd_p4_zero_step._mass`.

**What F30a gives and what it doesn't.** The equation and its sign come from there (Slack 1797785987.196179 and 1797786025.010469), and so do two choices: φ has no potential of its own here, and the fields keep their vacuum subtraction, so there is no floor. F30a itself closed at 106 pass, 48 fail, 175 unresolved, not a qualification pass, on the old step. No number of it is used.

## 2. The equations

In units with 8πG = 1, k = 8π × the source scale, u = medium · e^(−2βφ):

* φ's stress is a free field's: ρ = (Π² + X²φ′²)/2, j = −Πφ′, p_r = ρ, p_t = (Π² − X²φ′²)/2, with weight 1 beside k for S and D. It enters every row, the lapse, the shift's weak row and the wall balance.
* U = S²/2 + (S⁴ + 6S²D² + (D² − 2u)²)/8, so ∂U/∂φ = βu(D² − 2u).
* What one side gets the other gives, in the same sum:

| | φ's momentum gets | the other side gets |
|---|---|---|
| S and D | −k N βu(D² − 2u) | a u that moves |
| a packet | +4πc N β pull·u/E at r_a | dp/dt: +N β pull·u φ′/E |

There is no β ρ term: the matter is all here, and it would be counted twice.

**φ's slope breaks at a packet:** [φ′] = −c β pull·u X E / (r_a²(m² + X²L²/r_a²)), and its flow breaks with it, because φ is continuous along the packet's way. φ″ and the slope of the flow break too. φ's equation on the two sides and the change of the first two jumps along the packet's way leave no choice about how much. For a shell coasting at speed v in flat space: [φ″] = (4v² − 2)/(1 − v²) · [φ′]/r_a and [flow′] = −2v³/(1 − v²) · [φ′]/r_a.

## 3. Five things that went wrong first

1. **A bare delta on the shells is noise.** The shells shake as a packet passes, and where that comes together, at the centre, it doesn't get smaller with the shells: φ there was off by 2.4e-5 with 384 shells and 2.5e-5 with 768. So the push on φ is a smooth bump, and the packet reads φ with the same bump. That's still one Hamiltonian.
2. **A packet put into a φ without its own φ sends out a front,** and φ jumps where the front meets the centre. So a start adds each packet's own φ, moving with it. With only the first jumps right, a weaker front still ran in, and H′ rose when it reached the centre. So the start carries the second ones too.
3. **To the rows, φ's kink is a kink.** Its stress jumps at a packet. A central difference answers with a sawtooth in A on every row inside, and H′ at the start got worse with the rows: 4.6e-6 at 64, 1.7e-5 at 128. So the rows get the sharp kink, and the jumps in the stress and in its slope go to `Kinks`.
4. **The shells hold the bump's shape only to 1.5% of the jump,** and a row that stands in a bump read that. So the packet's own φ is taken off just as the shells hold it, and the sharp one put in. (Tried and dropped: rows that read φ only from outside the bumps. As good at 128 rows, a hundred times worse at 32.)
5. **A narrow bump sheds a ripple when it starts to move,** and it comes together at the centre, where H′ in the innermost row jumped about up to 1.1e-4 and got no better with the grid. The bump was twelve shells wide then. At eighteen the ripple is 3 to 4.5 times smaller. The price is in section 7.

## 4. What decides

| What | Held against | Result |
|---|---|---|
| the changed `Kinks`, argument unused | main's packet step | same bytes, both walls |
| φ zero and β = 0 | the packet step on both walls, the field-only step | same bytes, through a meeting |
| every rate and source, φ strongly coupled, no packet | the main engine's own `scalar_rhs_arrays` and `scalar_projection` | at 128 rows: rates of S, D and φ to 4e-8, their flows to 5e-4, the stresses to 1e-4. Each falls 3.5 times or more per doubling from 32 |
| a packet's mass and charge | `sd_p4_zero_step._mass` | 1e-15 |
| all of φ's rates and φ's force on a packet, geometry frozen | the slopes of one energy | 1e-6, the differencing |
| the books on every stage of the runs below: what φ gives, the fields and packets take | each other | 6e-16 |
| φ alone in flat space | the exact wave | 5e-4 of its size at 128 shells |
| packets too light to push, in a wave | their exact path | 2e-7 after one unit of time. The wave moves p by more than 3e-4 |
| a small ring over whole periods | β × share × its energy density: share 1 for D, 3/4 for S in the sea | 2% |
| the jumps in φ″ and in the flow's slope | the exact ones for a coasting shell in flat space | rounding |
| the same | worked out separately from the second code's equations, with gravity, a wave and L² | 2e-4 at 64 rows |
| the same, in motion | fits on 768 shells, t = 1.25 to 2.25 | φ″ within 1%, the flow's slope within 10% |
| order in time, through a meeting | the step halved twice | φ 3.8, the fields 3.7. The packets' error, on 24 rows, is what it is without φ |
| a restart through a meeting, a late veto, a failed write | | same bytes; nothing moves |
| the other wall, `degree 5` | | φ and a meeting go through, the books close, a restart gives the same bytes, neither wall takes the other's checkpoint |
| planted: the jumps kept from the rows; the blur left on the rows; packets that feel φ but don't push it | | each one shows |
| H′ and M′ at the start, on the solve's own rows | 32, 64 and 128 rows, 12 shells to a row | H′ 3.2e-5, 2.1e-6, 1.4e-7. M′ 2.4e-5, 2.0e-6, 1.6e-7 |

## 5. In motion

Three units of time with S, D, φ and two packets moving. The packets meet at t = 1.48. The second code (`reference.py`) shares nothing with the engine. Doubling its points moves it by 2e-7 or less. Largest difference over the run, β = −0.04 (over the same time S at the centre moves by 4e-2, φ there by 2e-2, a packet by 1.6):

| rows × shells | wall mass | K | S at the centre | φ at the centre | r of a packet | when they meet |
|---|---|---|---|---|---|---|
| 32 × 256 | 3.0e-6 | 9.0e-7 | 1.3e-6 | 3.2e-6 | 1.4e-6 | 7.7e-7 |
| 64 × 512 | 8.1e-7 | 2.4e-7 | 2.8e-7 | 3.7e-7 | 3.3e-7 | 2.8e-7 |
| 128 × 1024 | 2.0e-7 | 6.1e-8 | 1.7e-7 | 1.2e-7 | 9.8e-8 | 8.2e-8 |

Fields without packets, and packets without S and D pulses, do as well or better. All of it is in `compare.txt`. Those runs were made before the refusals in section 6 reached `solve_stage()` (the file was `7d27c31b` then). The file as it is now gives the same bytes: 335 stage records of three such runs.

**Rows or shells?** The same run with 1024 shells and the same time step, and only the rows changed:

| | 64 rows | 128 rows | 256 rows |
|---|---|---|---|
| K | 5.8e-8 | 6.1e-8 | 6.1e-8 |
| φ at the centre | 1.2e-7 | 1.2e-7 | 1.2e-7 |
| r of a packet | 6.4e-8 | 9.8e-8 | 1.0e-7 |
| N at the centre | 2.3e-7 | 2.3e-8 | 1.7e-9 |
| M′, largest | 4.1e-5 | 1.1e-5 | 2.8e-6 |
| H′, largest up to t = 2.4 | 5.5e-5 | 4.3e-6 | 2.4e-6 |
| H′, largest from 2.4 to 3 | 9.1e-5 | 2.9e-5 | 3.1e-5 |

So the shells set where everything ends up. 256 rows make N, M′ and most of H′ better, and don't change the motion. 256 is the standard for now (Jeremiah, Dec 23).

**H′ in motion** is largest where the waves come together at the centre: 1.1e-3, 1.0e-4 and 2.9e-5 at 32, 64 and 128 rows. Without packets it is 1.3e-3, 1.0e-4 and 2.1e-5.

## 6. Refused, with nothing changed

Everything the packet step refuses, and: any scope that isn't made up, because no slope receipt covers φ yet. Any wall but `degree 4` and `degree 5`, the two φ was tried on. Both hold when `solve_stage()` is called directly. A roster entry without a mass. A checkpoint without φ or its momentum, with another one, or from the other wall.

## 7. Not covered

* a potential for φ, a floor (F30b is off the board), release, return, cooling, transitions, live entry
* **The bump's own width.** A packet reads its own φ blurred, so its mass is off by a part that falls only with the first power of the shell width. It goes with cβ². With ten times the coupling (β = −0.4) it is the largest error there is: 4.5e-6 in u and 1.6e-6 in r at 128 × 1024, falling about 2.4 times per doubling. At β = −0.04 it is below the rest
* **H′ has a floor where packets are.** In a row beside one it is about 1e-6 here, 2e-6 at most, at 128 and 256 rows alike: the shells hold the kink's shape to half a percent (its flow's to 1.4%), and that error passes the row in the time the packet needs for a few shells. It goes with cβ times φ's own slope. And when what the start still gives off reaches the centre, at t = 2.9, H′ in the innermost row goes to 3e-5, or 7e-5 at β = −0.4, whatever the rows
* **A meeting is no longer at rounding.** The jumps in φ″ change at once when two packets change places, as the forces do, and the rows are told before φ itself has moved. The meeting's own check reads 1e-11, or 1e-10 at β = −0.4, against a limit of 1e-9. Without φ it is 2e-14
* **The wall.** No wave here reaches it: the runs stop before. The shells' last slope is one-sided, which the wall lane has shown to be first order there, and φ sits on the same shells with a weight 40 times that of S and D. The solved wall of #699 cures that for S and D alone. Neither φ nor packets are worked out for it, so both refuse it
* β = −0.04 is the borrowed coupling. This step takes it as given
* a start on a recipe: φ's slope at the wall needs a receipt first. Nothing here is sized for F20's recipe, where φ would move by at most 3e-4 (an estimate from its saved states)

## 8. Files

New: `engine/sd_p4_scalar_step.py`, `tests/test_sd_p4_scalar_step.py`, and this folder (`reference.py` is the second code, `compare.py` the comparison, `compare.txt` its output).
Changed: `engine/sd_p4_packet_step.py` (the optional argument), the three Ricci guard files (two exact blobs), a row in `docs/OPT_IN_INDEX.md`, and one line each in `tests/test_sd_p4_constrained_step.py` and `tests/test_sd_p4_packet_step.py`: their no-caller tests now know the new file.
