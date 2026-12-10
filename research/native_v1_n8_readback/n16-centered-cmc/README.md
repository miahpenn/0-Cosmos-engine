# Centered Native CMC at N=16

The centered RHS passed one manufactured Native elliptic assembly and one
bordered solve at $N=16$, with zero time steps. The candidate and pinned
Python, NumPy, SciPy and single-thread SkylakeX runtime match the
[N=8 gate](../n8-centered-cmc/README.md). The
[provenance](zero-step-provenance.json) records the source selection, exact
fixture, scorer, audited launch, runtime and saved-operand fingerprints.

The case uses $R=1$, $\epsilon=1/32$, and 36 quadrature nodes per half-cell.
Its separately last-centre-normalized cubic sets the analytic projected
rate and last-centre lapse to 1 and both outgoing fluxes to zero. The
unit incoming Hermite lapse carries the prescribed numerical flux
`0x1.8d5e15f4ef6bfp-14`.

| Diagnostic | Saved N=16 result |
| --- | ---: |
| Projected trace rate | 1 exactly |
| Last-centre lapse defect | $-2.39543\times10^{-21}$ |
| Numerical outgoing flux | $+1.80475\times10^{-19}$ |
| Physical outgoing flux | $-2.08525\times10^{-18}$ |
| Analytic target defect, infinity norm | $3.38696\times10^{-17}$ |
| Solve residual, infinity norm | $1.09640\times10^{-17}$ |
| Maximum rowwise backward error | $1.88985\times10^{-16}$ |

An independent offline readback reproduced all 1,152 encoded source
samples and all 13 [score fields](zero-step-result.json). The
[scorer](score.py) certifies the coefficient and multiplier error using
the signed difference $d=(Lx-b)-(Lx_*-b)$ and the bound
$\lVert Cd\rVert_\infty/(1-\lVert I-CL\rVert_\infty)$ for the stored
approximate inverse $C$. A separate row bound certifies the physical
wall flux. Both certificates meet the N=8 acceptance ceilings.

## Offline comparison at N=8 and N=16

The [paired readback](offline-load-comparison.json) reconstructs the
quadrature weights and Hermite values on the two saved systems. The
nodes, centered rate and centered RHS match the saved Native bytes at
both sizes. All load errors below are relative to the exact dyadic
reference on the reconstructed inputs.

| Maximum RHS error | N=8 | N=16 |
| --- | ---: | ---: |
| Legacy two projected loads | $2.50924\times10^{-17}$ | $1.93268\times10^{-17}$ |
| Two projected loads using the centered reported rate | $2.50924\times10^{-17}$ | $1.23879\times10^{-17}$ |
| Pointwise difference using the centered reported rate | $2.53390\times10^{-18}$ | $1.24653\times10^{-18}$ |
| Centered RHS using the retained offset | $6.99994\times10^{-18}$ | $1.24653\times10^{-18}$ |

The N=16 legacy rate lands one binary64 value below 1, even with the
analytic unit lapse in the rate reduction. The weighted dot product
and volume reduction give the largest downward contributions in the
signed rate ledger. The centered RHS reduces maximum error by factors
of about 3.6 at N=8 and 15.5 at N=16 relative to the reconstructed legacy
RHS. Forming the difference before projection accounts for the larger
N=16 improvement. Both N=16 pointwise variants produce identical
bytes. At N=8 the pointwise variant using the rounded rate has the
smaller reference error. Both reconstructed legacy RHS vectors meet
the residual ceiling at their saved solutions.

In a separate arithmetic control with $Q=1$ and numerical incoming
flux $\pm2^{-65}$, neither flux sign changes the legacy RHS relative
to its zero-flux background. The retained offset produces the correctly
opposite-signed constant-test load of magnitude $2.71051\times10^{-20}$
on both grids. The paired comparison uses two independently normalized
manufactured profiles and evaluates load arithmetic with the saved
matrices and solutions held fixed.

## Offline reproduction

The original operand archives are retained privately. Their digests
are recorded in the public provenance and paired comparison. With
access to them, extract the N=16 NPZ next to the supplied fixture and
score it offline. The [paired reader](compare_saved_loads.py) consumes
both original archives and checks the runtime fingerprints.

```sh
python score.py evidence.npz
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=SkylakeX \
  python -I -B compare_saved_loads.py \
  /path/to/native-cmc-n8-zero-step-result.zip \
  /path/to/native-cmc-n16-zero-step-result.zip
```
