# Native radial vacuum diagnostics

Research only. No production selection, time steps, fixture access or admission changes.
Tested against engine c3aa9ab46da9d6d3475e9d3f5476fa3fca8b422b
and vendor d6052d605673ce9d82cdc99b0df79855fa2ea215.

From the checkout root with the pinned submodule present, use Python 3.12, NumPy, SciPy and pytest.

```sh
python -B -m pytest -q research/native_radial_vacuum tests/test_native_bssn_geometry.py tests/test_native_constraints.py tests/test_native_primary_l2.py tests/test_native_spherical_operators.py
python -B -m research.native_radial_vacuum.audit > vacuum.json
```

The audit retains signed cell arrays on 24, 48, 96 and 192 cells. Original native and adapter rows stay separate from both candidate evaluations. Candidate H and L2 share the same Ricci calculation. The analytic profiles provide independent checks. Lambda is set to the metric connection for each manufactured start. This does not test off-constraint Lambda propagation or a time integrator.

## Two isolated changes

1. The r3 wall helper continues a and b with the W1b shell rule and X with W1 before constructing the physical metric at positive exterior radii. The odd centre continuation of areal radius cannot be used to impose a zero value at the wall. The open grid retains the original r3 derivatives. Live bindings are required for the wall grid.
2. On rows with centred stencils (including mirrored origin rows), r4 differentiates the even S=sqrt(b)/X. Write R=rS and A=a/X². Then R'=S+rS', R''=2S'+rS'' and the angular sectional curvature is [(a−b)/(X²r²)−2S S'/r−S'²]/(A S²). For smooth even fields the leading error in S' is odd. This removes the direct odd-radius derivative error amplified by 1/R². Both grids retain the two r3 outer rows byte for byte. The r4 experiment intentionally changes centred rows on both grids.

Analytic origin data are mandatory. A sampled half cell cannot establish that a(0)=b(0). The origin check trusts the manufacturer and cannot certify arbitrary sampled fields. The scalar_ab_allowance array measures the direct contribution of half a spacing in each input a,b to the scalar numerator subtraction alone with the denominator fixed. It is not a total error bound.

## Scope of the controls

The transformed-flat profile has R=r[1+0.01(1−(r/12)²)^6]. Its continuum scalar and vacuum constraints vanish. For both constant curvature signs and both radial charts, A=R'²/(1−kR²) gives scalar 6k and each mixed component 2k. Only negative k uses K²=−9k to cancel H. The positive slice deliberately has nonzero H. These profiles violate the lattice outer conditions. The last two errors are published as boundary mismatch controls and excluded from the centred convergence test. The separate tensor case satisfies the W1 and W1b conditions and is scored through the wall against analytic log derivatives. The lapse case probes L2 on a flat slice. The shear case tests the diagnostic stencil, without claiming a vacuum solution.

The convergence assertions are local regression checks. General vacuum qualification, full H/M propagation, the original 24-cell packet replay and any production decision remain separate.

## Scalar dispatch and numerical limits

Only the manufactured inputs above are in scope. The native geometry helper still evaluates and validates its original geometry and lapse rows before supplying the radius and connection terms. It can refuse other data even on a row superseded in the experiment. No off-constraint wall claim is made. The candidate explicitly selects scalar W1 for lapse and trace derivatives even when a copy compares equal to a tensor. This can change the last two L2 rows relative to the earlier wall experiment, including roundoff on constant inputs. The original native and adapter rows remain independent baselines.

For the first two cells, centre_decimal lifts each rounded input exactly and recomputes the discrete scalar with 80 decimal digits. It reports signed angular, radial and connection pieces, binary64 minus reference differences for each piece, and the difference of the assembled scalar. The high-precision calculation uses the equivalent unfactored angular identity after differentiating S. Its connection calculation recomputes the metric connection while retaining the same supplied Lambda. This comparison isolates arithmetic on the given inputs. It cannot bound prior input rounding or continuum truncation.

## P4 spatial harness

Run the retained-increment readout for the closed R13 manufactured vacuum slice.

```sh
python -B -m research.native_radial_vacuum.p4_spatial --cells 1080 --shear positive --radial-derivative uniform > p4-spatial.json
```

Choose 216, 648 or 1080 cells and either shear sign. Specify `baseline` for the
original A′ stencil or `uniform` for the R23 stencil in the centred rate rows.
Both options use the same retained state, one initial discrete connection and
two frozen constraint readers. The outer two rate rows use the original wall
closure in both options. Wall momentum observations and the independent wall
slope still read through the neighbouring centred rows.

The receipt contains the signed base readings, retained inputs and their
digest, assembled rates, signed constraint directions from both real probes
and the complex probe, plus the wall slope. All cell arrays run centre first.
The digest binds the little-endian float64 input matrix in field-major,
wall-first evaluation order. A successfully written receipt uses exit code
zero. Read `retained_total_status` for the observed total-ceiling PASS or HOLD.
Invalid inputs and nonfinite readouts raise an error and emit no receipt.
The signed connection-constraint rate is retained and checked for finiteness.
The total-ceiling decision scores only the two Hamiltonian and momentum readers
and the wall slope. The ideal spatial, input and execution allocations require the separate
interval references. The receipt leaves qualification unscored and scientific
admission false. The entry point samples analytic data, takes zero physical
steps and has no access to installed fixtures.
