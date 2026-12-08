# DESIGN r2 FINAL (FROZEN): ring test of the connection term at dr 0.1 and 0.05

Lumen (G lane), December 8, 2026 (UTC). Frozen before any code. It puts r2 (1pa-Ka6O-9dFW2dL4DUcZJ4rJkOpPqZH-), its Amendment 1 (1qY0lcO3wswJt6urCZXkT2CzLwuKcLskb) and Duet's four build items (Slack, December 7, 20:31 CST) in one place. No line has moved since Duet's paper pre-go. Section 5 lists details r2 left open.

**Question.** Does the term R → R + 2X²C/r remove the r^(−4/3) cusp at the centre, and does the ring then clear G3 at dr 0.05?

## 1. Arms

Ring, #620's rows + F, open edge, r_max 60, eight-node start, KO off, PIRK, to t 2.1.

| Arms | dr | dt | Steps | Term |
|---|---|---|---|---|
| K1, K2 | 0.05 | 1.5e-3, 7.5e-4 | 1400, 2800 | off |
| T1, T2 | 0.05 | 1.5e-3, 7.5e-4 | 1400, 2800 | on |
| K1x, K2x | 0.1 | 3e-3, 1.5e-3 | 700, 1400 | off |
| T1x, T2x | 0.1 | 3e-3, 1.5e-3 | 700, 1400 | on |

- **Term:** wrap vacuum_bssn.primary_l2_rhs and return Aa − α(2X²C/r)/3, with C = constraints()["connection"]. No engine/ or vendor/ edit. Recorded H unchanged. New _d call sites listed by name in the feeding watch.
- **Trees:** engine c7a6e2a8f0e54bbf2b2638a6be8e89eeee4596f3, vendor d6052d605673ce9d82cdc99b0df79855fa2ea215, harness on 87cca534.
- **Ring data:** dr 0.05 from native_static.npz (sha256 339652a2a7e1379b19812893e43bafcf9ab0211422f2b8685c951107b863a295). dr 0.1 from slice_dr01.npz (sha256 337e8286585de62aee3123eea9208d8ac2c778874468ebc16a43ea0383d135c6).
- **Edge tolerance:** dr 0.05 keeps 1.949e-7. dr 0.1 uses 1.943e-7, the tightest value in the code (it is the dr 0.025 one; Slack had the two labels swapped). Lumen²'s word on it is owed before the dry load.
- **Host:** AMD EPYC 9V74, four lanes. Projected job over 300 minutes: stop. Do not shorten the window.

## 2. Lines

E = (4 H_fine − H_coarse)/3 at common times, t 0.03 to 2.1. Ebar = shell-volume-weighted mean of E over r < 0.3 (cells 0–2 at dr 0.1, 0–5 at 0.05).

| Line | Toy | Rule |
|---|---|---|
| Control, K at 0.05, max abs E at cell 0 | 8.6–8.8e-8 | Within 5% of 8.784e-8, or void. My prediction of Dec 7 20:13Z, made before the term existed |
| G3, T at 0.05, max abs E at cell 0 | 0.8–1.5e-9 | Below 1.5e-8: hit. 1.5e-8 to 3.3e-8: passes G3, prediction miss, not adopted. Above 3.3e-8: killed |
| E1/E0, median over t 1.5–2.1, dr 0.05 | K 0.31, T 0.93–0.98 | T 0.6 to 1.5: cusp gone. At most 0.4: the term hides it. 0.4 to 0.6: undecided. Above 1.5: cell 0 suppressed, not adopted. K at most 0.4 only checks that the cusp is there |
| Factor of max abs Ebar, dr 0.1 → 0.05 | K 16.5, T 16.0 | K under 9: void. T at least 9. Not evidence for the term by itself |
| max abs C, cells 0–5, dr 0.05 | T 5 to 18 times below K | T must not exceed K at t 0.8235, 1.6455 or 2.1, coarse against coarse and fine against fine |
| Time share, abs(E3 − E)/abs(E) at the cell-0 peak, E3 = (8 H_fine − H_coarse)/7 | under 5% | Over 25%: that pair is undecided |

**Mechanism adopted (proposed)** only if every line is met. If one is missed, the mechanism isn't adopted on this run.

**Report-only:** the cell-0 factor (toy K 5.1–6.2, T 8.1–14); the factor of the volume-weighted rms of E; T above 3e-9 at dr 0.05 means the toy is missing something.

## 3. Holds before the arms (any miss stops the job)

1. **Host check.** Ten as-coded A1n steps (new rows, no F, no term) equal rows 1–10 of per_step in results/research/w1_ring_inputs/A1n-full.json, H and M at cells 0–5, bit for bit. That file has sha256 961a8d3f00ae633a00475b65e10ded8e69b4d2a9a78555b693c3c4580756828e. It comes from run 47697577145, attempt 1, AMD EPYC 9V74, CPU flags sha256 3ab29091….
2. **Feeding,** zero steps, both grids: F residual at most 1e-15 over cells 0..n−2; mf1 and mf2 above 3e-12; slice checksums match.
3. **The term is really on.** At t = 0, C is only rounding, so a missing wrap would not show. On a copy of the t = 0 state, add 1e-6 · r · exp(−r²) to Lambda. T's Aa_t must change by −α(2X²C/r)/3 against K's, to rounding.
4. **The term is really off.** Ten K1 steps with the wrap present but off equal ten without it, bit for bit.
5. **Ten steps of every arm** with the feeding log, zero holds.
6. **Scorer.** Given A1n and A2n as K, the control passes. Given them as T, G3 reads killed and E1/E0 reads "hides it". Given them as T divided by 100, G3 reads a hit, E1/E0 still reads "hides it", and the mechanism is not adopted.

**Report-only in the dry load:** the engine's own centre lapse on the dr 0.1 and 0.05 slices (Duet's item 3).

## 4. Order

Jeremiah's build go in Wright's channel. Build. Wright's H1 record, from his own container. Duet reads the diff. Dry load on the 9V74. Jeremiah's run go. This file can serve as the PRERUN, with the commit ids added.

## 5. Details r2 left open, set here

- The C line is read on the dr 0.05 arms only. At dt 3e-3, t 0.8235 and 1.6455 fall between steps.
- The host check stops the job before the arms, rather than voiding it afterwards.
- Holds 3, 4 and 6 are spelled out.
- The G4' arms are not part of this design. If Wright's existing lane gate can run them after the last ring arm without touching it, Duet can allow that in the build read.

Why: DERIVATION 1Av_SPktdYI_CIlm3EhrwzQO2VkBjxIkH and Amendment 2 (1Is6GeB26o9D6VsoRMJnyrqc218y3DTXk); Lumen²'s check 1vUvvIIDoblPcGdWgjgbOK3aQex9EB9a2.


---

## PRERUN commit ids (added by Wright, 2026-12-08; the design text above is the frozen file, unchanged)

Design file: Drive 1OiCh4pM3mT8Su9Gr327RgrehVZcxjm1l, sha256 b90a970defb22295a5594a963d265bd499b782aace07322d2d656ff14fd8aa1b. Everything above this line is that file byte for byte.

| Name | sha | What it holds |
|---|---|---|
| Engine | c7a6e2a8f0e54bbf2b2638a6be8e89eeee4596f3 | engine/ tree 598f6217, equal in H |
| Vendor | d6052d605673ce9d82cdc99b0df79855fa2ea215 | vendor/bb-palatini-unified-r0 gitlink in H |
| Base | 87cca53460c17cfc9d0e773d10d0c22a19841786 | research/w1_ring harness (DESIGN r1 + A1 + A2), unchanged |
| H (harness) | fd0b41e6dee5332e7f933ae5a70d9ba2e75a26dc | research/w1_ring2, the dr 0.1 slice, tests |
| W (workflow) | 80710e087b7c8d1faffb840aee34bd56e1306e2c | attempt workflow names H, the record below and this file; nothing else |
| R (check C record) | 4af8d698da32367fb01e7d675033a948385af439 | results/research/w1_ring2_h1_dryload_fd0b41e: H1 seven-arm dry load of H |
| P | the commit that adds this file | the dispatch ref |

Edge tolerances: dr 0.05 1.949e-7, dr 0.1 1.943e-7 (Lumen2 okayed 1.943e-7 for dr 0.1, relayed 2026-12-08 02:48 UTC).
G4prime arms: not run.
