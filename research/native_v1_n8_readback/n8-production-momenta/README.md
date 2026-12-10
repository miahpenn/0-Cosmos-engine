# Production scalar momentum rates at frozen N=8

All 24 saved production `PS`, `PD`, and `Π̇` rates are enclosed by the
operation bounds below. All eight target-adjusted Native/production rows per
channel and all three domain comparisons fit the sum of their respective
error bounds. Both use the proper-time clock at the first production cell,
`r = 1/16`, with each kernel retaining its own lapse-weighted reference.

| Rate | Largest radius, cells 0–5 | Radius, cell 6 | Radius, cell 7 | Domain radius |
| --- | ---: | ---: | ---: | ---: |
| `PS` | 1.419e−18 | 1.647e−17 | 1.073e−16 | 3.978e−17 |
| `PD` | 9.969e−18 | 1.304e−16 | 8.568e−16 | 3.168e−16 |
| `Π̇` | 3.907e−16 | 1.614e−14 | 1.070e−13 | 3.946e−14 |

These are outward rounded production radii around the independent
homogeneous reference. The closest cross-kernel row is `Π̇` at cell 5.
Its adjusted gap is 99.58% of the combined bound. The full production
spatial term there is dominated by finite-arithmetic cancellation in the
nominally constant scalar stencil.

## Arithmetic and evidence

The reader forms its enclosures from the saved fields, geometry, and dust
rest current before checking the saved output. The inner six cells use the
written binary64 stencil arithmetic. The outer two use the archived
binary64 weight images and a five-term dot-product bound that retains the
nonzero sum of the rounded weights. The scalar Laplacian bracket is
`0.5 D1(a)/a − D1(b)/b + D1(X)/X − 2/r`. At flat geometry the contribution
of the constant metric stencil to the Laplacian multiplier is `−0.5 D1(1)`.
The lapse gradient enters separately. Only the `Π̇` rate receives the
`α β_eff ρ_dm` term, using rest-current recovery `rest/r²` for each cell.

The result is conditional on the outer weight images applying to the saved
attempt and on the selected exponential and array-power implementations being
within four binary64 unit roundoffs relative to their exact leaf values.
Square root and the basic arithmetic use binary64 round-to-nearest. The
archived preflight checked the exponential and square images but did not
retain the two executed cubes or the outer dot products. The operation
bounds and the earlier signed exchange result have separate scopes. This
check used saved inputs and outputs with no engine evaluation or time step.

[bound_production_momenta.py](bound_production_momenta.py) verifies the
production stage-0 archive. With the optional `--ledger` argument it also
verifies the frozen instantaneous-rate ledger archive and uses its Native
bounds. The [parent README](../README.md) lists the exact archive hashes.
The retained JSON for the comparison has SHA-256
`e31f354ffed18eba3832fdb23e67f3a13edf531e9b423fea33f4f1df86816f0f`.
