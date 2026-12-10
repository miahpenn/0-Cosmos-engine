# N=16 RHS operation trace for value-test rows 20 and 22

On the two saved N=16 gauges, the change in the incoming numerical flux
dominates the centered RHS shifts at \(r=5/8\) and \(r=11/16\). Finch and
Aster independently reproduced all four saved RHS vectors and reported
rates byte for byte using the captured operands on the pinned CPython 3.13.5
and single-thread SkylakeX OpenBLAS runtime.

## Centered assembly

The saved basis \(V\), weights \(\mu\), source \(Q\), and bordered matrix
match byte for byte across both gauges and both arms. Write \(Q_0=Q[0]\),
\(q=Q-Q_0\), \(d=V(i_c-\mathbf 1)\), \(v=\sum\mu\), and \(F_i\) for the
incoming numerical flux slot. The centered formulas evaluated from these
operands are

\[
k_{\mathrm{off}}=\frac{\mu^\mathsf{T}(q+Qd)-F_i}{v},
\qquad
b=V^\mathsf{T}\{\mu(k_{\mathrm{off}}-q)\}.
\]

The anchor subtraction \(Q-Q_0\) is exact on the 1,152 saved nodes.
The first-refresh gauge changes the 17 incoming slope coefficients, with
nodal lapse corrections no larger than \(2.4591\times10^{-21}\). The weighted
bulk reduction shifts by \(-2.52049\times10^{-25}\). After dividing by
volume, this contributes approximately \(-7.56148\times10^{-25}\)
to the rate offset.

The saved numerical flux slot changes from zero to
\(-1.2238853809\times10^{-19}\). The subtraction of that slot contributes
approximately \(+3.67165614\times10^{-19}\) to the rate offset after volume
division. The net offset change is \(+3.671648581259847\times10^{-19}\).

| Zero-based value-test row | Flux-only RHS shift | Lapse-coefficient-only shift | Full RHS shift |
| --- | ---: | ---: | ---: |
| 20, \(r=5/8\) | +8.9849154518e−21 | −1.8503697486e−26 | +8.9848969481e−21 |
| 22, \(r=11/16\) | +1.0867357182e−20 | −2.2380432057e−26 | +1.0867334802e−20 |

The single-input controls substitute one saved gauge component into the
original gauge. The two effects sum to the full shift to within
\(10^{-35}\) per row. Multiplying the exact weighted basis integral by the
reconstructed offset increase predicts each full RHS shift to within
\(8\times10^{-36}\). The negative adjoint weights give corresponding
\(r=3/4\) slope shifts of \(-1.04748\times10^{-20}\) for row 20 and
\(-1.17829\times10^{-20}\) for row 22. The
[signed row ledger](n16-r3-4-row-contributions.json) records those
contributions.

## Legacy assembly and rounding

The legacy nodal evaluation \(V i_c\) has identical bytes across the
two gauges. Its uncentered weighted reduction is about \(2.66673\times10^{-3}\),
so subtracting the incoming flux rounds to the same numerator. The resulting
legacy projected rate and two-projection load are byte-identical across
gauges.

The centered reported rate also rounds to the same binary64 value
\(0.008000184008845397\) across gauges. Its load uses the retained offset
before that rounding. In the saved-operand control that uses the rounded
rate in the pointwise subtraction, the load is byte-identical across
gauges.

The nodal products, reductions, and rate offsets are reconstructions from
the captured operands and pinned formulas. The comparison resolves the
effect at the assembly-formula level. The individual BLAS accumulation
steps remain unresolved. The [first-refresh flux trace](n16-first-refresh-flux.md)
joins the incoming multiplier to the historical gauge and accounts for
the multiplier in the saved first-refresh load balance.

## Evidence

The [operation trace](n16-rhs-operation-trace.json) preserves the verified
binary64 encodings, signed controls, final projection checks, and the
four saved payload hashes. It is byte-identical to `operation-trace.json`
in the private Drive archive. Full offline reproduction uses that archive,
which includes the four original capture arrays and Finch's independent
readback. The comparison used saved evidence with zero Native calls.

| Item | Identity |
| --- | --- |
| Private Drive archive SHA-256 | `027096a7c4e1cfddf12da3343dc6bdf5e29771f49a3db16bd41a114018379535` |
| Operation trace SHA-256 | `708ae2073888678b20056911d1fb094e5957e1f2a49679e1a98c0ca91f1e11a3` |
| Offline reader SHA-256 | `935e43278a74a84599cdd0c6334fd42c3626e449ed6b69be0aca66b24c57868e` |
| Legacy CMC Git blob | `51ec81c179d100d2accc0d5fae455816285ba410` |
| Centered CMC Git blob | `fddff4445a5d6d590f44ea343f179b82228a221d` |
