# N=16 gauge-dependent slope sign at \(r=3/4\)

All four captured N=16 bordered matrices are byte-identical across the legacy
and centered arms and across both archived gauges. The legacy RHS is also
byte-identical across gauges. The shift from the original gauge to the
archived first-refresh gauge therefore comes entirely from the centered RHS.

## Exact projection of the saved loads

Let \(L\) be the saved matrix and write
\(\Delta b_g=b_{\mathrm{centered},g}-b_{\mathrm{legacy},g}\) for the paired
RHS difference for gauge \(g\). The
physical slope at \(r=3/4\) occupies zero-based coefficient slot 25. Its
Hermite scale in \(y=r^2\) is \(s=23/256\). Solving
\(L^\mathsf{T}w=e_{25}/s\) in exact rational arithmetic on the saved binary64
entries gives the slope change \(w^\mathsf{T}\Delta b_g\). Each row contributes
\(w_j(\Delta b_g)_j\). A direct exact solve of \(L\Delta x_g=\Delta b_g\)
reproduces the projection.

| Load rows | Original gauge | First-refresh gauge | Shift, first refresh minus original |
| --- | ---: | ---: | ---: |
| Value tests | +3.24994 | −3.04134 | −6.29129 |
| Slope tests | +1.97297 | +2.14974 | +0.17677 |
| Normalization row | 0 | 0 | 0 |
| **Total** | **+5.22291** | **−0.89160** | **−6.11451** |

The table reports contributions to centered-minus-legacy \(\alpha_y\) in
units of \(10^{-20}\). The centered value-test load entries all increase
with the first-refresh gauge. Their adjoint weights are negative at the
interior and zero at the wall. The resulting negative shift of the
value-test contribution outweighs the positive slope-test contribution.

## Rows that control the crossing

| Largest negative shifts | Zero-based row | Shift in \(\alpha_y\), \(10^{-20}\) |
| --- | ---: | ---: |
| Value test at \(r=11/16\) | 22 | −1.17829 |
| Value test at \(r=5/8\) | 20 | −1.04748 |
| Value test at \(r=9/16\) | 18 | −0.85995 |
| Value test at \(r=3/4\) | 24 | −0.83275 |

Applying any single row shift to the original result leaves it positive.
Omitting just row 22 from the complete shift gives
\(+2.86687\times10^{-21}\). Omitting just row 20 gives
\(+1.55876\times10^{-21}\). The local slope-test row at \(r=3/4\) contributes
\(+1.25911\times10^{-21}\) to the shift and partially offsets the value-test
changes.

The [signed row ledger](n16-r3-4-row-contributions.json) records all 35
contributions for both archived gauges and their difference. Its values are
rounded for serialization after the exact arithmetic. The entries are
derived contributions. The [replay provenance](provenance.json) identifies
the private saved matrix and RHS payloads by SHA-256.

Finch independently reproduced the matrix and RHS equality checks, the exact
adjoint projection, the grouped totals, and the largest row contributions.
The analysis attributes the crossing to the assembled RHS in the saved row
basis. The [RHS operation trace](n16-rhs-operation-trace.md) uses the
captured assembly operands to identify the operations behind the two
largest row shifts. Both analyses used saved evidence only.
