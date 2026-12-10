# What the N=8 archive establishes about stencils and rounding

The saved production stage-0 inputs and outputs identify several combined
terms. The forward momentum enclosure retains its conditions on the outer
weight images and elementary operations.

| Question | Result from the retained evidence |
| --- | --- |
| Scalar exchange from the dust-energy row | On this flat rest slice, the saved dust energy and field rates constrain each cell's effective coupling and the scalar exchange using basic binary64 arithmetic. The largest full width of the scalar exchange enclosure on the shared clock is below `2.711e−20`. The one common effective coupling compatible with all eight cells is `-0x1.f7e4945c4f8d3p-6`. |
| Assembled potential gradient | The six interior scalar rows admit a single shared binary64 gradient for each channel, assuming repeatability at equal inputs. The three values are shown below. |
| Combined outer spatial and assembly term | The saved rows and inferred gradients enclose this combined term in cells 6 and 7. These are retrospective intervals derived from the same scalar observations. |
| Executed weights and elementary rounding | The four archived weight images come from the selected-profile preflight. The actual stage calls lack weight and dot-product records. The retry runtime records bind OpenBLAS hashes, CPU profile and package versions. The saved runtime has no NumPy ufunc or libm image or call identity. The elementary preflight exercises exponentials and powers 2 and 4, with no record of the two cubes. |

| Channel | Assembled gradient compatible with all six inner rows | Cell 6 combined term | Cell 7 combined term |
| --- | --- | --- | --- |
| `PS` | `0x1.079c09188d612p-12` | `[+8.343e−19, +8.886e−19]` | `[−3.943e−18, −3.888e−18]` |
| `PD` | `-0x1.94b663a02e5f2p-12` | `[+6.921e−18, +6.976e−18]` | `[−3.135e−17, −3.128e−17]` |
| `Π̇` | `-0x1.3b8997049cdb3p-14` | `[+3.66626e−16, +3.66661e−16]` | `[+2.38819e−16, +2.38827e−16]` |

The table shows outward display bounds on the `r = 1/16` clock. The combined
outer term is the recovered sum of the spatial and trace terms, less the
separately rounded trace term. It therefore includes the rounding of that
assembly. The gradient transfer to the outer cells assumes that the equal
field operands produce the same assembled gradient across cells.

## Evidence and method

The saved dark-matter energy return at rest has zero flux and geometric
energy terms. Reverse its three rounded multiplications with exact rational
rounding cells, then form the scalar source with the scalar's own association
of `α`, `β_eff`, and the per-cell recovered density. This paired check needs
no accuracy allowance for the coupling's exponentials or square roots.
The scalar potential gradients come from reversing the retained inner rates
after accounting for the written inner stencil and the paired exchange.
Those gradients constrain the assembled source. The separate exponential,
power, and other constituent values can still trade off within that source.

For the outer stencil, the exact vector `(9, −16, 7, 0, 0) × 2⁻⁴⁹` is
orthogonal to both the constant vector and the saved five-point lapse
segment. Adding it, or its negative where needed, gives distinct representable
coefficient vectors with the same two exact products and different
polynomial moments. This control concerns exact products. It supplies no
claim about rounded dot equality or the output of the actual linear solve.
The saved K L2 lapse result is also a combined projection.

The [audit reader](inspect_retained_conditions.py) uses only the original
[production evidence ZIP](../README.md#retained-evidence-and-readers). The
saved audit JSON hashes to
`bea47a8ebc815e040a11b67a1f835667ad70caf8c19a7fbd5df5e34834f9437c`.
Its source anchors are `engine/scalar_system.py` for scalar assembly,
`engine/valencia.py`, `engine/matter_system.py`, and `engine/matter_rhs.py`
for the dust path, and vendor `r0_operators.py` for the parity and outer
stencils at the commits in the parent README. The audit ran no engine,
numerical-library routines, or time steps.
