# Saved-state N=8/N=16 CMC slope replay

The two zero-step arms evaluated legacy and centered CMC on the archived
tick-zero state at each resolution. At each size both arms received the same
two gauge vectors, first the archived incoming gauge and then the archived
first-refresh output. The second comparison uses that fixed archived vector
in both arms. The N=16 stride-2 record matched the stride-1 record byte for
byte and served as an offline duplicate check.

The replay used four cases per arm, with one elliptic assembly and one
bordered solve per case. The runtime matched the historical CPython 3.13.5
and single-thread SkylakeX OpenBLAS profile. The full replay used zero time
steps.

## Legacy baseline

All 10 available historical comparators matched binary64 bytes. For the
original gauge at each resolution, the packed output, projected rate,
numerical flux, and physical derivative flux matched. For the archived
first-refresh gauge at each resolution, the second-refresh packed output
matched. The historical archive contains no second-refresh rate comparator,
assembled matrix or RHS, or unshifted solution.

## Signed slope comparison

The table shows centered minus legacy for the lapse slope
\(\alpha_y=\partial\alpha/\partial y\), where \(y=r^2\). The rightmost column
is the wall slope.

| Resolution | Archived input gauge | \(r=3/4\) | \(r=7/8\) | \(r=1\) |
| --- | --- | ---: | ---: | ---: |
| N=8 | Original incoming | −1.18070e−19 | −2.30722e−19 | −2.20436e−19 |
| N=8 | First-refresh output | −2.10441e−19 | −3.03582e−19 | −2.86539e−19 |
| N=16 | Original incoming | +5.22291e−20 | +9.55189e−20 | −2.81590e−20 |
| N=16 | First-refresh output | −8.91602e−21 | +3.43638e−20 | −8.93255e−20 |

The two arms used byte-identical nodes, source operands, basis arrays, gauges,
and unscaled bordered matrices within each pair. The projected rate matched
within each pair. The residual-based bounds resolve all 12 slope signs,
with maximum interval half-width \(1.505\times10^{-34}\). At \(r=7/8\), the
centered RHS lowers the N=8 slope and raises the N=16 slope for both
gauges. At \(r=3/4\), the N=16 change switches sign between the original and
first-refresh gauges.
The [N=16 sign-flip analysis](n16-r3-4-sign-flip.md) traces this
crossing to the signed contributions of the saved RHS rows.

The physical wall derivative flux decreases in all four cases. The
numerical multiplier decreases at N=8 and increases at N=16. These are results
on four fixed inputs. Convergence and reflecting-wall closure remain untested
by this comparison.

## Verification and evidence

Finch independently matched the historical comparators, reproduced the
frozen score byte for byte, and solved \(L\Delta x=\Delta b\) in exact
rational arithmetic from the captured matrix and RHS vectors. The readback
used the saved evidence alone.

- [Replay score](score.json) contains all slope values, exact signed interval
  endpoints, wall flux changes, residuals, and the contrasts between inputs.
- [Exact readback](exact-readback.json) contains the verified baseline flags
  and the exact-system changes rounded for serialization.
- [Provenance](provenance.json) binds the inputs, source selections, pinned
  runtime, and all eight captured case payloads by SHA-256.

Full offline reproduction requires the retained private source-state archives
and result bundle.
