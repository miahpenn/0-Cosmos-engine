# G-11: cell expansion per resolved host cycle

This offline reader uses [#621](https://github.com/miahpenn/0-Cosmos-engine/pull/621)'s
`ln_proper_volume` for the same cell at each sample. It consumes a host phase
already resolved on those slices. It does not set the phase, advance the
engine, change a production clock, or identify wall proper time with global
cosmology time.

For endpoints on successive crossings of the same host phase, define

```text
Delta N_V = (ln V_right - ln V_left)/3
d ln a_V / d phase (cycle mean) = Delta N_V / (2 pi)
omega_centre (cycle mean) = 2 pi / Delta tau_centre
H_V,wall (cycle mean) = Delta N_V / Delta tau_wall
```

The elapsed centre/wall ratio is reported separately. In particular,
`H_V,wall / (omega_centre * (Delta tau_centre/Delta tau_wall))` equals
`Delta N_V / (2 pi)` for the same interval. The ratio is an identity, not
an independent geometry test. A nonmonotone proper volume is allowed, and
contraction gives a negative result. No coordinate-time e-folds or local
`H_eff` is substituted for the cell volume.

## Input and reproduction

From the repository root:

```sh
python -B -m unittest research.g11_host_clock.test_readout -v
python -B -m research.g11_host_clock.readout synchronized-record.json
```

The input is one JSON object with:

- `schema: "g11-host-clock/1"`.
- `sources`: nonempty string identifiers for `volume`, `phase`,
  `centre_clock`, `wall_clock`. Record the receipt/commit, phase estimator
  and convention, and both worldlines/clock quadratures in those identifiers
  or in the referenced evidence.
- `samples`: synchronized accepted rows in order, each containing
  `ln_proper_volume`, unwrapped `phase` in radians, `phase_resolved: true`,
  and the cumulative proper times `tau_centre` and `tau_wall` in the same
  units. Phase is the **held S fundamental** (ω); a D harmonic at 2ω
  would halve the reading. Centre time is the centre worldline proper time
  (∫α(0) dt in the stationary-centre lattice chart); use accepted production
  `tau` when applicable. Supply wall proper time from the specified wall
  worldline. A verified wall-anchored chart may provide it, but coordinate
  time is not a fallback. Neither clock uses a volume-averaged lapse.

Supply a contiguous segment with independently checked phase coverage and no
cycle slips. The reader refuses unresolved rows, nonincreasing clocks, and
phase steps outside (0, pi); these are sanity checks, not proof of phase
qualification. It linearly interpolates each accepted channel in phase at
multiples of 2 pi, reports whole cycles only, and never extrapolates. A
record with no full cycle yields `no_complete_cycle`. Sample refinement or
an independent crossing bracket is needed to bound interpolation error in a
physical run. The reported phase step limit is not that error bound.

The unit tests use manufactured records, including a strictly monotonic
coordinate relabelling, contracting and zero-volume-change controls,
interpolation refinement, and refusal controls. No matched live record with
all four required streams has been established by this change. It does not
measure a physical hosting threshold or establish a local/global clock match.
