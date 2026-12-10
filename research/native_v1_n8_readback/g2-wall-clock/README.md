# G-2 wall-clock comparison at N=8 and N=16

Both saved zero-step evaluations satisfy clock i for the flat manufactured cubic. They use the same source formula, unit wall, wall overlay and pinned CPython 3.12.16/SkylakeX runtime. Each receipt records one source evaluation, one wall solve, one scaled solve and zero time steps. Finch independently verified both saved packets and reproduced the comparison from their retained operands.

| Readout | N=8 | N=16 |
| --- | ---: | ---: |
| Quadrature nodes | 576 | 1,152 |
| Wall lapse at \(r=1\) | 1 exactly | 1 exactly |
| Last-centre radius | 15/16 | 31/32 |
| Last-centre lapse | 1.0003795708639358 | 1.0001079902583747 |
| Projected trace rate | 1.0003795708639356 | 1.0003795708639358 |
| Signed rate error from the exact target, in binary64 ULPs | −0.858328 | +0.141672 |
| Prescribed wall flux | 0 exactly | 0 exactly |
| Reconstructed derivative flux | +3.896405635095738e−17 | −7.826350385674828e−18 |
| Bound on reconstructed derivative flux | 4.955318130950012e−17 | 1.081416806656853e−17 |
| Unscaled solve residual, infinity norm | 1.247788265611215e−17 | 1.110936973409176e−17 |

The last-centre values sample different radii on the same wall-normalized cubic. The projected rates are adjacent binary64 values about the common exact target \(1061229604/1060826945\). N=16 gives the correctly rounded target.

The analytic derivative flux is zero. The N=8 captured wall row contributes −5.294562479271289e−18 from slot 15 and +4.425861883022867e−17 from slot 17, including the wall factor of 2. The N=16 row has one nonzero term, at slot 33. The change of sign occurs within the two numerical bounds about zero.

At the nine common faces \(r=i/8\), the maximum absolute difference in lapse is 2.94903e−17 and the maximum absolute difference in \(\partial\alpha/\partial y\), with \(y=r^2\), is 3.85803e−15. Both maxima occur at the origin. The comparisons use unshifted lapse increments, and divide the slope slots by their own mesh's Hermite scale before differencing. The wall lapse difference is exactly zero. The signed N=16 minus N=8 derivative in \(y\) at the wall is −2.60425e−17.

These comparisons establish wall-clock normalization and bounded reconstructed flux for the flat manufactured case at both resolutions. Convergence order and curved or coupled wall evolution remain untested. Scientific admission remains false.

## Saved evidence

| Archive | SHA-256 |
| --- | --- |
| [N=8 launcher](G2-N8-held-launcher-offline-review.zip) | `364f7341faabfd32582171a374a997a36409fb14e501af756d0c9f103faa0867` |
| [N=8 evaluation](G2-N8-zero-step-wall-clock-evaluation.zip) | `da27ddb6240831fc3139d8fbf354c9efcaf2f8c697cac4ea1a08c4262242dcaf` |
| [N=16 evaluation](G2-N16-zero-step-wall-clock-evaluation.zip) | `f656017e851a2367eebe7a7746163901516a896e36ffe70a3d31ad26a393d69e` |

The N=16 evaluation contains its exact launcher ZIP at SHA-256 `540dfdd28b4f6b36839421968b050b37ecd93ec7d1239ca021944ed3748eedcb`. The packets retain the preflight, attempt, completion and score receipts and the original NPZ files. The native source base is `c6bf41af96522c645b8fc9fc6c8a0427fa69c3fe`, with wall overlay blob `98e92b5b44a8503713f8bc869f5c9af1fbf094eb`.

The [comparison JSON](comparison.json) includes the receipt hashes, signed rate and flux readbacks, and all nine paired face differences. The [offline reader](compare_saved_wall.py) checks the manifests, source and receipt hashes, rederives the source at the saved nodes, and reconstructs the scalar and face comparisons from the archived arrays using rational arithmetic. It requires NumPy to read the NPZ files.

```sh
python -I -B compare_saved_wall.py
```
