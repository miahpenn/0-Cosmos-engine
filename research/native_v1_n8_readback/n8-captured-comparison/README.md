# Capture-backed N=8 Native–production momentum comparison

All 24 scalar momentum rows and all three domain means agree within their
combined bounds on the shared proper-time clock at `r = 1/16`. Each kernel
uses its own lapse-weighted reference for the spatial quantity it returns.
The closest row is `Π̇` at cell 6, at 99.66% of its combined bound.

| Rate | Previous production domain radius | Capture-backed production domain radius | Maximum fraction of combined row bound |
| --- | ---: | ---: | ---: |
| `PS` | 3.978e−17 | 1.989e−18 | 80.51% (cell 7) |
| `PD` | 3.168e−16 | 1.445e−17 | 93.32% (cell 7) |
| `Π̇` | 3.946e−14 | 3.264e−16 | 99.66% (cell 6) |

The production radii are rounded outward for display. The JSON preserves
the exact rational results. Native errors, production observed rates and
target-adjusted differences match the preceding comparison.

## Verified inputs

The production capture is the spent attempt
`n8-production-r3-2026-12-10-01`, based on the same frozen stage input
as the historical production receipt. The reader checks the terminal,
runtime, source, and R3 verdict joins. It verifies the weight match and
rounded dot result at each of the 26 outer sites before using the
13 captured derivative vectors as exact upstream operands. The independent
potential, coupling, and basic arithmetic enclosures are carried forward.
The observed signed assembly terms also fit their resulting enclosures.
All 16 elementary leaves meet those enclosures' assumptions. In particular
the four square-root bounds are each within one unit roundoff, and the
zero-coupling S exponential is exactly one.

Capture-backed status applies to the instrumented production call on this
frozen slice. The scalar and species return bytes match the original
production readback. The original call retains its separate evidence
record, with its internal operands unobserved. Scientific admission
remains false.

## Evidence and reviewed fixes

- [production-capture-evidence.zip](production-capture-evidence.zip) contains
  the exact saved capture, terminal and runtime records, loaded-source
  manifest, R3 verdict, launch selections, and preflight weights.
  The repository copy includes those original members byte for byte.
  The full private archive has SHA-256
  `ad8585b389c6d7fe792e4d6da1e3b96649f9e5f00724e3034afb73da7f896df3`.
- [reviewed-fixes](reviewed-fixes/) contains the exact R3 capture and
  verifier packet, and the selected launcher R2 materializer, launcher,
  and inert controls as research snapshots. R3 checks the dot conversion,
  rounded quotient and derivative slot byte for byte, including signed zero.
  Launcher R2 binds the one-use gate to its reviewed root and requires
  a terminal post-return runtime verdict. The launch selection in the
  evidence archive gives the exact hashes of these source files.
- [captured-momentum-comparison.json](captured-momentum-comparison.json)
  records all production bounds and combined comparisons. Its SHA-256 is
  `91fc4d87787921c1664620c43ef65d15c3f8ef52c5c0dceda8cd959c8e4b5d4d`.

[compare_captured_momenta.py](compare_captured_momenta.py) reads the tracked
capture ZIP plus the two original archives named in the
[parent README](../README.md#retained-evidence-and-readers). The
standard-library command takes the production archive, the instantaneous
ledger ZIP and a new output JSON path, in that order. The comparison
uses saved bytes and arithmetic. It involves no engine, solver or
time-step execution.
