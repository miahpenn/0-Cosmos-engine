# G-10 manufactured wall-rate checks

These isolated controls ask whether a positive wall-normalized lapse can persist through a zero of the constant rate. They import no engine modules. The parameter s selects a different operator for each sample. It is not a time coordinate.

## Two different borders

In the zero-flux formulation M a - m k = 0 and e^T a = 1. The unknown k is the constant rate, m is the constant-source load and e evaluates the outer wall. The Native reference at Git blob 51ec81c179d100d2accc0d5fae455816285ba410 determines a numerical flux with an incoming rate and last-centre normalization. The exact example in check_border.py distinguishes these choices and tests the two required null-vector pairings.

## Reference family

For y = r^2, set phi = 1 + (1-y)^2/8 and Q_s = ((5y-3)/2 + s)/phi. Then the radial Laplacian of phi is (5y-3)/2, phi(1) = 1 and both endpoint derivatives vanish. The manufactured solution is a = phi and k = s.

The N=8 and N=16 Hermite fixtures use exact rational quadrature moments through degree ten. The inverse bound spans |s| <= 1/16. The sampled certificates check the full residual after binary64 reconstruction, including normalization, and a Bernstein lower bound throughout each cubic. The mathematical zero follows from the exact identity. The computed near-zero sign is not evidence of a crossing in a physical state.

## Reproduction

Use standard-library Python with assertions enabled. From this directory verify the sources with `sha256sum -c SHA256SUMS`. The sweep writes receipts.json in the working directory, so run in an empty scratch directory. For example, from this directory in a POSIX shell:

```sh
src="$PWD"
tmp=$(mktemp -d) || exit 1
(
  cd "$tmp" &&
  PYTHONPATH="$src" python3 -B -m unittest -v check_border check &&
  python3 -c 'import pathlib,sys; sys.stdout.buffer.write(pathlib.Path("receipts.json").read_text().replace("\n","\r\n").encode())' | sha256sum -c "$src/reference.sha256"
)
```

The reference digest covers the ten synthetic samples from CPython 3.12.13 on Windows. The command normalizes line endings to CRLF on stdout before hashing, preserving the original file. The Python sources retain the exact reviewed bytes. Verify the source manifest on an unmodified checkout.

Source archives, SHA-256:

- G10-r2-border-audit.zip â€” 478ae708d18bebf717a2632617713b58a3eb7ebb891ba68c3b56628115272371
- G10-wall-rate-candidate-r1.zip â€” 9c3a7f5afba8511309f148c637b44549a3f321d27ce75e373022c319855196f8

No observer, production solver change, physical branch claim or admission is implied.
