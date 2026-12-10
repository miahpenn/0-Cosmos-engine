# N=16 first-refresh numerical flux provenance

The incoming numerical flux used in the held first-refresh gauge is the
numerical multiplier solved by the archived tick-zero legacy CMC refresh.
The initial incoming gauge has zero flux. Both archived N=16 stride records
contain byte-identical tick-zero stage JSON.

| Quantity | Binary64 value |
| --- | ---: |
| Original incoming numerical flux | 0 |
| First-refresh outgoing numerical multiplier | −1.2238853809116539e−19 |
| Packed gauge slot `pre_solved_z[-2]` | −6.119426904558269e−20 |
| Held input after multiplying the packed slot by \(b_R=2\) | −1.2238853809116539e−19 |
| Separately recorded physical derivative flux | +4.703454659692283e−20 |

Packing divides the multiplier by \(b_R\). The held input conversion
multiplies it back by \(b_R\), recovering the exact binary64 encoding
`-0x1.20fb54f4e2921p-63`. The archived first-refresh packed gauge matches
the guarded rate's output and both held-input replay receipts byte for
byte. The archived second refresh also returns the same packed gauge.
The saved legacy replay solution slot, returned rate, physical derivative
flux, and packed gauge match their historical comparators.

## Constant-test balance on the saved first-refresh replay

Write the field block of the saved bordered system as
\(Ax-eF=b\), where \(x\) is the unshifted lapse correction and \(F\) is
the numerical flux multiplier. For the coefficient vector \(u\) of the
constant test, \(u^\mathsf{T}e=1\). Its exact dyadic balance on the saved
binary64 inputs is

\[
F=u^\mathsf{T}Ax-u^\mathsf{T}b-u^\mathsf{T}(Ax-eF-b).
\]

| Term | Signed value |
| --- | ---: |
| Constant-test RHS \(u^\mathsf{T}b\) | +1.224492004374498e−19 |
| Field correction \(u^\mathsf{T}Ax\) | +6.066234628454978e−23 |
| Pre-pack residual \(u^\mathsf{T}(Ax-eF-b)\) | +1.434235096471767e−34 |

The multiplier column enters at wall value-test row 32. An exact adjoint
calculation on the full saved matrix gives a combined
\(-1.2239009782200966\times10^{-19}\) from the value-test loads and
\(+1.5597308444069351\times10^{-24}\) from the slope-test loads. The
normalization RHS is zero. The exact multiplier differs from the stored
solution by \(1.44\times10^{-34}\) or less. The historical packed
constant-test diagnostic also matches byte for byte after adding and then
subtracting the unit lapse in the recorded order. Packing drops all 17
value-slot corrections here, so that diagnostic is a separate residual.

## Potential-projection rounding

The legacy two-projection expression
\(b=\dot K(V^\mathsf{T}\mu)-V^\mathsf{T}(\mu Q)\) reproduces the saved RHS
and returned rate byte for byte. Holding the saved rate and operands fixed,
an exact pointwise projection gives the starting constant-test load below.
Each subsequent row is a signed correction from the reconstructed binary64
operation.

| Operation | Constant-test contribution |
| --- | ---: |
| Exact pointwise projection at the saved rate | −8.654646437807056e−20 |
| Round the nodal product \(\mu Q\) | +7.956669995893446e−21 |
| Round the mass projection \(V^\mathsf{T}\mu\) | −1.0637023104463359e−20 |
| Round the potential projection \(V^\mathsf{T}(\mu Q)\) | +1.937817060070391e−19 |
| Round the product of rate and projected mass | +1.789431191705116e−20 |
| Subtract the two stored projections | 0 |
| **Saved constant-test RHS** | **+1.224492004374498e−19** |

The rounded potential projection is low relative to the exact contraction
of the already-rounded \(\mu Q\). Subtracting that lower projection raises
the RHS. Its contribution dominates the sign change. The final subtraction
is exact in each of the 17 value-test rows. Holding the saved matrix and
every other load operation fixed, substituting the exact potential
projection changes the exact multiplier from
\(-1.22388538\times10^{-19}\) to \(+7.12201917\times10^{-20}\).

Finch independently checked the archive joins, exact constant-test balance,
adjoint result, and rounding counterfactual. The historical receipts
verify the multiplier and gauge packing. The operation-level attribution
uses the matching saved replay, since the historical archive lacks its
assembled matrix, RHS, and unshifted solution. No new Native calls were
used.

The [flux trace](n16-first-refresh-flux-trace.json) records the signed
decomposition, binary64 encodings, and provenance hashes. Full offline
reproduction uses the original tick-zero stage receipts and the raw arrays
in the private Drive archive identified by its SHA-256 in the trace.
