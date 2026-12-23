# F20 packet step: contract (Big L)

`engine/sd_p4_packet_step.py`, off by default, called by nothing. All numbers here come from made-up states and are **diagnostic, not evidence for F20**. No recipe, N1, archived or live state was stepped, and nothing here approves a run.

**In one line:** the F23 constrained step with thin shells of free particles in it. Each shell's jumps are carried as numbers, and the rows solve the smooth rest.

## 1. What is new, and what is not

`sd_p4_constrained_step.py` and the CB2 operator files are imported and unchanged. With an empty roster every start and step is handed to that file, so the no-packet arm is that step.

Carried on top of q, p and X_w, for each packet: r, the canonical radial momentum p, and its own clock. Also who is inside whom. Fixed: count, rest mass and L² per particle. The medium is fixed and there is no scalar force, so packets and fields meet only through the geometry (recipe ef6bb1e9 has `packet_beta` = 0).

A count c is 8πG times the particles per unit solid angle, as the recipe has it: 8πG ρ = c E X³/r² δ(r − r_a), E² = m² + X²(p² + L²/r²).

## 2. The slice

A thin shell leaves exact jumps, from the step's own H, M and lapse rows:

| | jump at r_a |
|---|---|
| X′ | c E X² / 2r² |
| N′ | N c X (E + X²(p² + L²/r²)/E) / 2r² |
| A | c p X³ / r² |

* **X and N.** Outside a packet they hold a kink k₁u + k₂u² + k₃u³ with u = 1 − r_a/r. The three numbers are the jumps of the first three derivatives. The second and third follow from the rows' own equations on the two sides, field sources included.
* **A.** Outside a packet it holds c p r_a X³/r³, which solves the momentum row by itself. The field's own part of A has a small kink through X′, carried the same way.
* **The rows** use the kinks' own derivatives and take differences only of what is left. The last two rows are closed by the wall and reach no packet, so they stay as they were.
* **The shift.** The packets' part of f is −Σ c p r_a ∫ (3/2) N X³/r⁴ dr from max(r, r_a) to the wall. Put into CB2's weak row, it gives exactly the packets' own current. What is left is the field-only shift problem, solved and cross-checked as before.
* **Limits.** The field-only step's own, on the returned stage, plus one: the jumps have to stand still to 1e-14 of themselves.

## 3. The motion

    dr/dt = N X² p/E − r f
    dp/dt = −N′E − N [X X′(p² + L²/r²) − X²L²/r³]/E + (f + (3/2) N A) p

X′, N′ and A are the means of the two sides. The force is linear in them, so for a thin shell that's exact. Classical RK4, the same four stages as the field.

**Two packets that meet** pass through each other. The force on each jumps there. The step is cut where they meet (radii equal to 1e-13), they change places, and the rest of the step follows. The slice after is held against the exact law from the slice before: each shell keeps its four-velocity and the metric is continuous, so the boost between them is one number in all four regions. Speeds and 2M/R in every region have to agree to 1e-9, or the step is refused.

**Which step a meeting belongs to** (Finch, Dec 23): the one in which the two were apart and then touch, or are past each other, its very end included. That step records the meeting, checks the law and publishes the new order. Packets that touch when a step starts have just met, so they have to be parting in the order they stand in. Anything else is refused as out of order. The first version (d04335e4) let a contact at the end of a step pass to the next one.

## 4. What decides

Outside references, not this file's own numbers:

| question | held against | result |
|---|---|---|
| does a count weigh the right amount? | the engine's own projection (`sd_p4_zero_step.py`), one made-up packet, three cases | all three jumps to 1e-13 |
| no packets? | the field-only step | the same bytes: states and every stage record. Also with two packets of zero count, which go through every line of the packet arithmetic |
| one packet, no field | the exact thin-shell law, 32 rows, 0.6 of a time unit | radius to 1.0e-9, own speed to 4e-10. The mass at the wall: 1.1e-7, 5.8e-9, 3.4e-10 off at 32, 64, 128 rows, so fourth order |
| two packets meeting | the exact law for it | 2e-14 or better |
| any slice | `packet.py`, a second code in integral form that shares nothing with the engine: 40 random ones, 1 to 4 packets with angular momentum, up to 0.09 in mass, a random field | speeds to 3.2e-7, 3.3e-8, 3.7e-9 and forces to 1.1e-6, 1.3e-7, 8.8e-9 at 32, 64, 128 rows |
| packets and a field in motion | the same second code | table below |
| the constraints | the engine's own reader where no packet cuts its stencil, the rows with their kinks everywhere else | table below |
| the jumps | `seams`: read from six rows on each side of a packet, with nothing from the packet | a momentum planted 0.1% wrong shows with its sign and size. It has no reading while another packet is within those rows. That gap is given as nan, never as a pass |
| each shell's balance | `junctions`: √(f + V²) drops by m/R across a shell. Needs no rows, so it covers that gap | 2e-13 or better at every stage, contact included. A jump planted 0.1% too large shows |
| contact at the end of a step | radii made equal there, or past each other by 5e-13 | that step has the meeting and the new order. Apart by 5e-13: the next step has it |
| time | the step halved twice, a field and a meeting inside | order 3.6 for the field, 3.5 for the packets |
| restart, late veto | a fresh process through a meeting; a veto after the trial, a failed write | the same bytes; file and state untouched |

**In motion.** Two packets (counts 1/64 and 1/128, masses √2 and 2) from r = 2.9 and 4.1 with p = 0.9 and −0.6, on a made-up pulse. Two units of time. They meet at 1.4787. Largest difference from the second code over the run:

| | 32 rows, 384 shells, step 1/64 | 64, 768, 1/128 | 128, 1536, 1/256 | the second code against itself refined |
|---|---|---|---|---|
| packets' radii | 4.5e-8 | 9.0e-9 | 4.1e-10 | 1.3e-10 |
| packets' momenta | 4.5e-7 | 3.5e-8 | 2.3e-9 | 7e-11 |
| own clocks | 1.9e-7 | 1.3e-8 | 7.5e-10 | |
| time of the meeting | 2.0e-8 | 1.3e-8 | 4.3e-10 | 1.0e-10 |
| mass at the wall (0.023) | 3.3e-7 | 3.0e-8 | 9.5e-9 | 2.8e-10 |
| lapse at the centre | 2.0e-7 | 2.0e-8 | 4.4e-9 | 2.9e-9 |
| S at the centre (up to 0.011) | 9.7e-7 | 2.0e-7 | 3.3e-8 | 4.0e-8 |
| largest H′ over the run, either reader | 4.0e-5 | 3.8e-6 | 7.5e-7 | |
| largest M′ over the run, either reader | 1.4e-5 | 2.4e-6 | 3.4e-7 | |

At 128 rows S at the centre is as good as the second code can tell. One thing refined at a time from 64 rows and 768 shells (`compare.txt`): halving the step changes nothing here. Doubling the shells takes S at the centre from 2.3e-7 to 3.3e-8 and leaves the rest. Doubling the rows after that takes the rest down, by 3 (mass at the wall) to 30 times (radii).

**The first slice**, the same start, no motion:

| | 32 rows | 64 | 128 |
|---|---|---|---|
| H′, engine's reader on clear rows / the rows, all | 1.3e-6 / 3.5e-6 | 2.5e-7 / 2.5e-7 | 1.8e-8 / 2.8e-8 |
| M′, same | 3.0e-6 / 7.7e-6 | 4.6e-7 / 5.8e-7 | 3.1e-8 / 4.0e-8 |
| H, same | 2.9e-10 / 1e-16 | 3.9e-10 / 5e-16 | 4.3e-11 / 3e-15 |
| M, same | 4.8e-8 / 3e-19 | 2.0e-7 / 6e-18 | 2.2e-8 / 1e-17 |
| M, engine's reader less its own difference error | 7.8e-12 | 1.9e-11 | 1.4e-12 |

**M by the engine's reader needs that last line.** It differences the whole of A. The step takes the packets' part, c p r_a X³/r³, out first and differentiates it exactly. So the reader shows its own difference error on that known function, up to 2e-7 here. Worked out with its own five points and taken off, 1.4e-12 is left at 128 rows. The 2e-12 cap can be asked of that number, not of the raw one.

Planted faults, all caught: the force taken from the outer side only, the kinks left on the rows, the packets never changing places, the packets changing places only at the end of the step.

## 5. Refused, with nothing changed

A slice, a set of jumps or a meeting that doesn't settle. A meeting off its law. More than one meeting at once. A packet within 4 rows of the centre or 6 of the wall. A step past the reach of the finest shell. A start without a slope receipt outside made-up scopes. Another roster, grid, code or frontier.

## 6. Not covered

* release, return, cooling, transitions, a moving medium, a scalar force, floors, live entry
* a packet through the centre or at the wall
* more than two packets at one point
* long runs: made-up runs went to 2 time units
* F16, F18, F21 and F22 for the packet arm. The tests here are the material for them. Closing them is Finch's ruling

## 7. Files

New: `engine/sd_p4_packet_step.py`, `tests/test_sd_p4_packet_step.py`, and this folder (`packet.py` and `second.py` are the second code, `compare.py` the comparison, `compare.txt` its output).
Changed: the three Ricci guard files, one exact blob each. `tests/test_sd_p4_constrained_step.py`, one line: its no-caller test now knows this file.
