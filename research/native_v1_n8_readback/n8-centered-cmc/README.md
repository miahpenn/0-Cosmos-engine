# Centered Native CMC load and manufactured N=8 readback

The [centered RHS](../../../engine/native_v1/native_cmc.py) groups the
load difference before projection. For the represented incoming lapse
$1+\delta$, define $q_a=Q_0$ and the projected rate offset

$$
\eta=\frac{\sum_i\mu_i[(Q_i-q_a)+Q_i\delta_i]-F_{\rm in}}{\sum_i\mu_i}.
$$

The returned rate is $q_a+\eta$. The bulk RHS projects
$\mu_i[\eta-(Q_i-q_a)]$. In exact arithmetic this equals the legacy
difference between the two projected loads. Keeping $\eta$ for the load
preserves terms that can disappear when the full rate is rounded.
The weak operator, flux sign and column, last-centre normalization,
scaling, solve, and packing retain their reviewed formulas.

The candidate CMC blob is `fddff4445a5d6d590f44ea343f179b82228a221d`.
The historical CMC source remains pinned to
`51ec81c179d100d2accc0d5fae455816285ba410` in the frozen verifier.
The verifier rejects the candidate bytes by design. The
[provenance](zero-step-provenance.json) records the separate candidate
selection, frozen source and fixture identities, and recorded runtime.

## Verified manufactured weak system

One Native elliptic assembly and one bordered solve used $N=8$, $R=1$,
$\epsilon=1/32$, and 36 quadrature nodes per half-cell. The prescribed
unit incoming lapse carried numerical flux `0x1.55e3f369c35dbp-14`.
The analytic projected rate and last-centre lapse are both 1. Both
outgoing flux targets are zero.

| Diagnostic | Saved Native result |
| --- | ---: |
| Projected trace rate | 1 exactly |
| Last-centre lapse defect | $-1.2931\times10^{-19}$ |
| Numerical outgoing flux | $-2.8014\times10^{-17}$ |
| Physical outgoing flux | $+1.5735\times10^{-17}$ |
| Analytic target residual, infinity norm | $2.0624\times10^{-17}$ |
| Saved solution residual, infinity norm | $4.4524\times10^{-18}$ |
| Maximum rowwise backward error | $1.5449\times10^{-16}$ |
| Coefficient and multiplier error | $3.4786\times10^{-17}$ |
| Certified forward-error bound | $1.5875\times10^{-14}$ |

An independent offline check reproduced all 576 source samples bit for
bit and all 13 fields in the [recorded score](zero-step-result.json).
It checked the flux column, normalization row, backward error and
inverse certificate from the actual saved operands. This pass covers
the manufactured weak system. The archived N=8/N=16 strong trace and
shared-face readbacks retain their earlier scope. This case leaves the
upstream cause of those slopes and the G-2 wall closure unresolved.

## Offline load comparison

The [comparison](offline-load-comparison.json) reconstructs the weights
and Hermite values for the same case. The nodes, centered rate, and
centered RHS match the saved Native bytes. Both rate formulas report
exactly 1. The maximum RHS error against the exact dyadic reference is
$2.5092\times10^{-17}$ for the legacy formula and
$6.9999\times10^{-18}$ for the centered formula, a factor of about 3.6.
The legacy RHS also meets the residual ceiling at the saved solution.
This comparison evaluates load arithmetic with the saved matrix and
solution held fixed.

In a separate arithmetic control with $Q=1$ and incoming numerical flux
$2^{-65}$, both reported rates round to 1. The legacy projected-load
difference and the pointwise difference with the rounded rate give
zero. The centered offset retains the flux contribution and gives an RHS
with infinity norm $7.8192\times10^{-21}$, within
$2.3588\times10^{-36}$ of the exact dyadic reference.

## Offline reproduction with the retained evidence

The original operand archive is retained privately. Its SHA-256 and
the inner `evidence.npz` SHA-256 are in the public provenance. With
access to the retained archive, extract the NPZ and run the frozen
[scorer](score.py) beside [fixture.json](fixture.json). The
[load comparison reader](compare_saved_load.py) consumes the
original archive directly and checks the recorded runtime.

```sh
python score.py /path/to/evidence.npz
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=SkylakeX \
  python -I -B compare_saved_load.py /path/to/native-cmc-n8-zero-step-result.zip
```
