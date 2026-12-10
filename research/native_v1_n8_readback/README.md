# Frozen N=8 zero-step readback

This directory records the two collector corrections and the offline comparison
of the Native V1 and production V5.5 readbacks for the same homogeneous rest
slice. Both original readbacks use source commit
`86615700e88e63fa5d8e3857759b4b42d82b0a03` and vendor commit
`d6052d605673ce9d82cdc99b0df79855fa2ea215`. Both stop before time stepping.

## Collector corrections

The files in [historical](historical/) are the exact reviewed retry source as
text. The failed attempts, their sources, and the scope and runtime receipts
remain in the evidence archives.

| Collector | Correction in the authorized retry | Retry source SHA-256 |
| --- | --- | --- |
| [Native](historical/capture_native.py.txt) | Repeated CPython 3.13 line events from the inlined stiffness comprehension check against the first byte snapshot. The first attempt stopped before either selected scalar solve. The retry retained the 384-node source, each solve's normalized matrix and load, both results, and the joins to the guarded initial row. | `f68363c15cc2f8ceade30223868534473d2af18008903f694183fb2b31d8f2e6` |
| [Production](historical/production_zero_step.py.txt) | Persist scalar and matter rates before handling geometry. Serialize the three mapped geometry blocks and the two array-valued Lambda blocks according to their actual types. The first attempt failed during serialization after the evaluations. | `2557b2509f160366c2ce4bc24018bbc182fd20f15edbca3dcb377677bb550588` |

## Retained evidence and readers

| Archive | SHA-256 |
| --- | --- |
| `N8-Native-zero-step-evidence.zip` | `ff61382d94e75b53678b7a88db0366bd0d6746f15fc7d12e74c02de4f6dfc7cf` |
| `N8-production-stage0-evidence.zip` | `cff510377c44247eb6050d8c144fdba2abff892cf6ccffd305abb128f9d80177` |
| `N8-instantaneous-rate-ledger.zip` | `b04fdd1cd71b973ccbc25cd2b25a7c7e01bf9c9af646695b7e86e10ac708d969` |

The first two archives are the input to both readers. Place them beside this
README in a scratch copy of this directory. The standard-library readers
verify the archives and their manifests before writing JSON beside each script.

| Reader | Retained output SHA-256 |
| --- | --- |
| [compare_saved_rates.py](n8-clock-review/compare_saved_rates.py) writes `same-clock-comparison.json` | `3c727637ead2a8bfaf1514c32495e5391b63200f3c6ef2023f192620f69ef596` |
| [compare_instantaneous.py](n8-rate-ledger/compare_instantaneous.py) writes `instantaneous-rate-ledger.json` | `1a792884fd3a7cce8d076ee5131e46284009232e60c67e5d8890439fb0bcde48` |

The signed dark-matter energy gain and scalar energy loss agree within their
combined bounds at all eight radial rows and the domain aggregate on the
reference proper-time clock at \(r=1/16\). The comparison accounts for the
Native shell mean and production cell-centre sample separately.

The instantaneous ledger certifies the six Native scalar rates and reports
the production field-rate bounds. The [capture-backed momentum comparison](n8-captured-comparison/)
uses the verified production stencil operands from the one instrumented
frozen-input call. All 24 rows and three domain means fit the tightened
same-clock bounds. The [historical momentum comparison](n8-production-momenta/)
retains its original conditional result. The production centre's K-rate
discrepancy is concentrated in the L2 lapse Laplacian term at about
`+9.0002e-14`. The exact first-cell volume map needed for the Native centre
and domain Hamiltonian readouts is absent from the retained capture.

## Native centre trace readback

The [offline reader](n8-trace-readback/native_n8_trace_readback.py) checks the archive digest and the valid Native retry's guarded record. It uses the saved state, projected trace rate and solved Hermite lapse to reconstruct the signed local trace rate at the origin and the unnormalized CMC strong trace norm on the 576-node geometry quadrature. All rates use the stage's coordinate time.

| Diagnostic | SkylakeX reconstruction | Haswell reconstruction |
| --- | ---: | ---: |
| Local K̇ at r = 0 | +0.008000184008845421 | +0.008000184008845423 |
| Projected minus local K̇ at r = 0 | −2.42861286636753e−17 | −2.6020852139652106e−17 |
| Negative lapse Laplacian at r = 0 | +2.5279836048844598e−17 | +2.5279836048844598e−17 |
| Strong trace norm | 8.410755571134602e−18 | 3.7893391101163586e−18 |

Both columns are offline reconstructions. The historical record contains the projected rate and signed CMC integral. It lacks the strong-grid operand bytes and the strong trace norm. The norm is sensitive to floating-point reconstruction at this scale. Finch independently matched the archive, solved-lapse vector, signed origin terms, and SkylakeX reconstruction.

The [recorded JSON](n8-trace-readback/trace-reconstructions.json) includes both results, the source and archive identities, and the reconstruction environment. To reproduce on hardware supporting the selected OpenBLAS core, use NumPy 2.3.5 and SciPy 1.17.0 with one thread. Run once for each supported core and pass the path to the retained Native ZIP.

```sh
OPENBLAS_CORETYPE=SkylakeX OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python n8-trace-readback/native_n8_trace_readback.py N8-Native-zero-step-evidence.zip
```

For the Haswell reconstruction, set `OPENBLAS_CORETYPE=Haswell`. The reader uses saved data and standalone arithmetic.

### N=8 and N=16 comparison from saved records

The [updated reader](n8-n16-trace-readback/native_trace_readback.py) also accepts both retained N=16 I5 restart archives. It reads only the tick-zero `start` in each archive. The two N=16 records are byte-identical across strides 1 and 2. Their guarded bindings match the record digest, and the Native source pins and homogeneous reference agree with the N=8 record. The [I5 replay notes](../../docs/native-v1-I5-research-runner.md) list the N=16 archive digests.

| OpenBLAS core | Local K̇ at r = 0, both resolutions | Projected minus local K̇ at r = 0, both resolutions | N=8 strong trace norm | N=16 strong trace norm |
| --- | ---: | ---: | ---: | ---: |
| SkylakeX | +0.008000184008845421 | −2.42861286636753e−17 | 8.410755571134602e−18 | 4.557567349087621e−18 |
| Haswell | +0.008000184008845423 | −2.6020852139652106e−17 | 3.7893391101163586e−18 | 4.666526226261338e−18 |

Both profiles are offline reconstructions in coordinate time. The unnormalized strong trace norm uses 576 geometry nodes at N=8 and 1,152 at N=16. The signed centre rate and residual agree within each profile across resolutions. The norm drops on SkylakeX and rises on Haswell. These roundoff-scale reconstructions establish no profile-independent convergence trend.

The [comparison JSON](n8-n16-trace-readback/native_trace_N8_N16_reconstructions.json) records all six readbacks with their archive and stage-record digests, runtime settings, and the updated reader hash. To reproduce either profile on supported hardware, use the NumPy and SciPy versions above and select the core type explicitly.

```sh
OPENBLAS_CORETYPE=SkylakeX OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python n8-n16-trace-readback/native_trace_readback.py I5-N16-stride-1-restart-replay.zip
```

### High-precision reference for the saved N=8 and N=16 slices

The [reference reader](n8-n16-trace-readback/high_precision_trace_reference.py)
uses the saved raw moments, solved Hermite lapse and projected K̇ at tick zero.
It treats the stored binary64 inputs and the reader's binary64 source
constants as exact. The exact-integral reference computes the
\(r^2\,dr\)-weighted radial moments as rational polynomial integrals. It solves
the \(4\times4\) face systems at high precision and applies the same Hermite
interpolation and fourth-degree bubble correction to recover the shell
moments. The sensitivity control instead holds the reader's common binary64
moment matrices, normalized raw moments and shell means fixed, then performs
the remaining arithmetic at high precision.

Both references hold the same binary64 geometry nodes \(y\) and original
weights \(w_h\) as the two BLAS reconstructions. They form \(2w_h/y\) at high
precision and compute the unnormalized coordinate-time norm of
\(\tau=K̇_\mathrm{projected}-K̇_\mathrm{local}\). The local rate uses the saved
lapse and the reconstructed rest-frame sources. The reader checks that 65-
and 100-digit working precision yield the same 25-digit outputs. An independent
check used exact rational face elimination and checked that every corrected
polynomial reproduced its target moment.

| Offline reference | N=8 strong trace norm | N=16 strong trace norm | Change |
| --- | ---: | ---: | ---: |
| Exact radial integrals | 4.9097723270e−18 | 4.5877647710e−18 | −6.56% |
| Fixed binary64 moment inputs | 4.9532476078e−18 | 4.5875642620e−18 | −7.38% |

With exact radial integrals, projected minus local K̇ at the origin is
−2.4525123456e−17 at N=8 and −2.4523756088e−17 at N=16. The
[reference JSON](n8-n16-trace-readback/high-precision-trace-reference.json)
records both signed origin values, grid and archive digests, and precision
settings. The references characterize these archived inputs. The historical
stage did not retain a norm, and the two roundoff-scale slices establish no
convergence rate.

Run from this directory with the retained archives on the command line.
The reference uses mpmath 1.3.0 in addition to the NumPy and SciPy versions above.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python n8-n16-trace-readback/high_precision_trace_reference.py \
  N8-Native-zero-step-evidence.zip I5-N16-stride-1-restart-replay.zip
```

### Matched radial shells in the high-precision reference

The shell analysis partitions the exact-radial-integral reference's squared
strong trace norm by summing `(2*wh/y)*tau²` over the held geometry nodes in
each shell. Here `tau` is projected minus local K̇. The physical bands use
edges `r=i/8`, so each row pairs one N=8 shell with the two N=16 shells that
cover the same radii. Contributions add before taking the square root.
All entries below are in units of 10⁻³⁶ of squared norm.

| Radial band | N=8 | N=16 | N=16 minus N=8 |
| --- | ---: | ---: | ---: |
| 0–1/8 | 0.118375 | 0.020863 | -0.097512 |
| 1/8–1/4 | 0.048453 | 0.064762 | +0.016309 |
| 1/4–3/8 | 0.015766 | 0.110182 | +0.094416 |
| 3/8–1/2 | 0.510710 | 1.450547 | +0.939838 |
| 1/2–5/8 | 0.421542 | 2.215022 | +1.793480 |
| 5/8–3/4 | 0.253539 | 0.307001 | +0.053462 |
| 3/4–7/8 | 2.772296 | 10.531090 | +7.758794 |
| 7/8–1 | 19.965184 | 6.348119 | -13.617065 |
| Total | 24.105864 | 21.047586 | -3.058279 |

The outermost band loses 13.617065 in squared-norm units. The rest of the
domain gains 10.558787, led by the 7.758794 increase in the adjacent band.
The matched centre band accounts for 3.19% of the net squared decrease.
The signed origin residual stays nearly constant, from −2.45251235e−17 to
−2.45237561e−17. The global norm decreases by 6.56% on these archived slices.

The [shell contribution JSON](n8-n16-trace-readback/native_trace_shell_contributions.json)
includes each native shell, the matched bands, and both controls. Direct
integration of the squared cellwise residual polynomials against `r² dr`
preserves the signs of all eight band changes. Holding the binary64 moment
inputs fixed also preserves all eight signs. The shell evidence and both
controls were independently reproduced from saved records.

### Saved Hermite coefficient-swap ledger

The [coefficient-swap reader](n8-n16-trace-readback/hermite_coefficient_swaps.py)
isolates the squared lapse-curvature term \(\int (4y\alpha_{yy})^2\,r^2\,dr\)
in the two outer bands. It uses the pinned tick-zero archives, with \(y=r^2\),
and converts each saved binary64 Hermite coefficient to an exact rational.
A stored slope is divided by its face scale to recover \(\alpha_y\).

First restrict each saved N=8 cubic to the N=16 faces by evaluating its value
and derivative at \(y=(i/16)^2\). This preserves every coarse cubic exactly.
Starting from that restriction, substitute three groups of saved N=16
coefficients. V sets inserted-face values to their saved value of one, E
replaces slopes on shared faces, and O replaces slopes on inserted faces.
Integrate the squared curvature polynomial against \(r^2\,dr\) in each
matched band for all eight subsets. The simultaneous swaps recover the saved
N=16 coefficients and band integrals exactly.

| Swap group | Adjacent 3/4–7/8 | Outermost 7/8–1 |
| --- | ---: | ---: |
| V, inserted-face values | −0.293422 | +2.324101 |
| E, shared-face slopes | +4.798100 | −13.282744 |
| O, inserted-face slopes | +3.549498 | −1.810771 |
| Total change | +8.054176 | −12.769414 |

The table averages marginal changes over all six swap orders, in units of
10⁻³⁶ of squared curvature norm. E raises the adjacent-band integral and
lowers the outermost one in every order. The signs of V in the adjacent band
and O in the outermost band can change with the swap order. These allocations
describe the saved Hermite profiles. The archived records lack the assembled
CMC operands needed to attribute the slope changes to an upstream operation.

The [verified ledger](n8-n16-trace-readback/hermite-coefficient-swap-ledger.json)
records the eight cases, the six orders, their exact averages and ranges, and
the source bindings. Both N=16 stride archives reproduce the same band ledger.
The independent check reproduced the exact restriction, all eight cases, and
the six-order averages.

Run from this directory with the retained archive paths.

```sh
python n8-n16-trace-readback/hermite_coefficient_swaps.py \
  N8-Native-zero-step-evidence.zip I5-N16-stride-1-restart-replay.zip
```

### Saved CMC readback and shared-face slopes

Both records have an incoming unit lapse, zero incoming slopes and zero
incoming numerical flux. The projected K̇ is the same binary64 value,
0.008000184008845397. The guard's first refresh and the guarded rate return
byte-identical gauges for each resolution. The rate call uses the original
incoming gauge. The separately recorded second refresh uses the first
refresh's outgoing gauge and holds the physical state fixed.

At the shared face \(r=7/8\), the archived N=8 first-to-second refresh moves
\(\alpha_y\) from \(+1.56753535\times10^{-19}\) to
\(+4.17307336\times10^{-19}\). Both N=16 stride archives give the same
first-refresh value \(-1.34316255\times10^{-19}\), and their second refresh
returns the same packed gauge byte for byte. This establishes sensitivity
to the changed incoming gauge on the recorded N=8 fixed-state check.
[Guarded call sequence](../../engine/native_v1/guards.py#L89-L101)

With a unit incoming lapse and zero incoming flux, the pinned CMC assembly
uses \(\dot K m-\mathrm{pot}\) as its bulk load. The constant weak test of
the outgoing lapse eliminates the gradient term. On this flat slice, its
offline form implies the numerical flux
\(\int_0^1 (Q\alpha-\dot K)\,r^2\,dr\). The readback holds the saved
outgoing Hermite lapse and projected K̇ fixed and evaluates this integral
at high precision. It uses the same two source references above, one from
exact radial moment integrals and one holding the binary64 moment inputs
fixed. Values below are in units of \(10^{-19}\).

| Outer flux | N=8 | N=16 |
| --- | ---: | ---: |
| Archived numerical multiplier | +3.755918 | −1.223885 |
| Archived physical derivative flux | +6.345938 | +0.470345 |
| Constant-test numerical flux, exact radial moments | −1.272034 | −1.062415 |
| Constant-test numerical flux, fixed binary64 moments | −0.786562 | −0.412892 |

The constant test is dominated by the difference between the reconstructed
mean \(Q\) and the saved projected rate. The saved lapse correction to the
source integral is only \(-4.7263\times10^{-24}\) at N=8 and
\(-2.5205\times10^{-25}\) at N=16 in the exact-moment reference. The
difference between each implied flux and its archived multiplier is a
defect of that reconstruction. The archived weak-constant scalar is a
separate diagnostic from the historical composed return.
[Historical weak test](../../engine/native_v1/composed.py#L95-L104)

The [verified JSON](n8-n16-trace-readback/native_trace_saved_cmc_weak_readback.json)
records both N=16 stride cases, the shared-face slopes, and the held-input
constant and slope-row readbacks. The slope tests use the scaled Hermite
derivative basis at each shared face. The archives retain the packed
lapse, rate, fluxes and scalar diagnostics. They lack the historical
same-call CMC source samples, assembled matrix and RHS, scaled solve inputs,
and unshifted solution vector. The constant row contains no gradient
information, so the records leave source arithmetic, assembly and the
solve unresolved as upstream causes of the shared-face slopes.

## Centered Native CMC load

The [centered RHS review](n8-centered-cmc/README.md) records the exact
candidate source identity, independently verified manufactured N=8
zero-step result, and offline comparison with the historical load.
The [manufactured N=16 result and paired load comparison](n16-centered-cmc/README.md)
extend the independently verified zero-step readback to N=16 and compare
the centered and historical load formulas on both saved systems.
The archived diagnostics above use the historical CMC pin.

The [saved-state N=8/N=16 zero-step replay](n8-n16-cmc-slope-replay/README.md)
reproduces the archived legacy outputs and compares the signed shared-face
slope changes from the centered RHS on both held gauges.

## G-2 manufactured wall clock

The [verified N=8/N=16 wall-clock comparison](g2-wall-clock/README.md)
records the common manufactured cubic, signed wall fluxes and bounds,
shared-face comparison, and exact evidence archives.

## Repository integration

These snapshots preserve the collector fixes on the historical source. The
readers operate on saved bytes with no engine entry point. Adoption of a live
capture route requires its own source identity and review. The production W1
lapse-operator change is tracked in [draft PR #620](https://github.com/miahpenn/0-Cosmos-engine/pull/620).
The frozen N=8 result provides a separate centre L2 diagnostic on the
historical source. Scientific admission remains false.
