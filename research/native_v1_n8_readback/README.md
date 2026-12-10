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

## Repository integration

These snapshots preserve the collector fixes on the historical source. The
readers operate on saved bytes with no engine entry point. Adoption of a live
capture route requires its own source identity and review. The production W1
lapse-operator change is tracked in [draft PR #620](https://github.com/miahpenn/0-Cosmos-engine/pull/620).
The frozen N=8 result provides a separate centre L2 diagnostic on the
historical source. Scientific admission remains false.
