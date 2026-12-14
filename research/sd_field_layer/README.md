# Held field layer and T-B return controls

[Build design, Amendments 1–5](https://docs.google.com/document/d/1YkqnSFX5LU9Aga2h7t8AcxU-vHxd-82e7JefrQSrGNo/edit)

Pinned engine 6ea3ea990c851671cadc4fbd48717ca05d394af7. Research only. No default integration or scientific admission. For packaging checks require exact source digests, valid Python syntax, a complete local manifest and a research-only Git diff. No new numerical runs. Future runs require predeclared inputs and bands.

Lumen • 13 December 2026. Proposed, solo, reread pending. Recorded scores, no new evolution. INPUTS.sha256 lists five original packages. Additional family inputs from sd_x2_held/archive. The field and family scripts resolve the dressed seed beside the script. The historical N=E25/w response in family_scan.py is withdrawn, including N=95. Use the stable full-action calculation and the A5 labels. family.npy is a pinned legacy object array. Verify its hash before loading.

## Inputs and reproduction

Dressed start SHA256 f3675f7111507a530b78694979d5c37f6ef57cfb7dfaec46270cab6d9a43cf95, member ringkit_v7/dressedstart_w18995_dr005.npz from ringkit_v7.tgz SHA256 b4e5bc0736f6f4c4e9a418530b25fe809a0c6b88bbe3dfb23e1c5c724807840a. No package installation or import starts a production run. Work in a fresh disposable copy of this directory. Historical scripts execute upon import. Use NumPy and SciPy with single-thread BLAS. Preserve the archived family.npy because family_scan.py writes that name.

The v1–v3 scripts solve HB from the shipped seed for each box. T-B loads hb200.npz. Run python setup_hb.py in that copy before T-B. The setup uses the v3 R=200 initialization. Its prospective checks are seed SHA, fixed w=1.8995, u=1, dr=.05, S1/3 D0/2/4, at most 50 iterations, infinity residual <1e-10 and positive centre fundamental above .5. Fail on an existing target. This regeneration path has been syntax checked only. No original HB binary equivalence is claimed.

| Script | Positional arguments | Original bands |
|---|---|---|
| field_layer_v1.py | g output.npz | PREDECLARATION_field_layer_v1.md |
| field_layer_v1_R.py and field_layer_v1_src.py | g output.npz R | v1 diagnostics |
| field_layer_v2.py | g output.npz R T chi_sponge | PREDECLARATION_field_layer_v2.md |
| field_layer_v3.py | g output.npz R T 0 | PREDECLARATION_field_layer_v3.md |
| tb_simple.py | mode output.npz | PREDECLARATION_TB_simple.md |
| tb_simple_eps.py | mode output.npz 1.0 | PREDECLARATION_TB_eps1.md |

## Recorded results

The v1/v2 T1 failures were attributed to the pinned D edge. v3 fed sqrt(2u_edge) in toy units, sqrt(2u_edge/lambda) in machine fields. v3_score.txt gives 0.9892 and 0.9867 of the static charge for R=120 and 200, approximately 0.988. Both meet T1 and agree within T1b. This does not prescribe a boundary condition for a reflecting lattice.

T-B free return was nearly transparent in this setup. At unit amplitude, drain changed by −4.3% and −4.7%, a 0.4 percentage-point separation. Uptake was 4.8% and 4.6% of injected power. The contrast with the lower amplitude is consistent with power scaling. Both phase arms scored NO RESOLVED EFFECT. No universal capture coefficient, quadrature exclusion or X6 law follows. g=1e-3 is a ruler-dependent mechanics point. No curved or physical clock claim.
