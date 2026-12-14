# Track A ON1 / JOIN1: bounded research regression

This is an offline reader and the single qualified adjacent held-family
cell. It is not imported by production. It does not change the Track A
default path or run an integrator.

## Family lookup

`table.family(J, u)` returns `(E, E_J, E_u at fixed J, P)`. It delegates
exactly to the original law through u=1.02, including its original bounds.
Above the seam it serves only the pinned inward-branch cell
**90.38 ≤ J60 ≤ 90.43, 1.02 < u ≤ 1.03**. Unsupported inputs raise
`ValueError`. The SHA-256 of the two right-edge rows and the old law/knots
are checked at first use. The scalar source uses the derivative of the same
interpolated energy. E, its first derivatives, and P join continuously on
the cell, but no continuity of P's slope is claimed. There is no branch
recognition from P or a table exit and no inference of physical stability.

The seam preserves first derivatives of E but changes its curvature, so the measured growth in sublinearity beyond the join may depend on the interpolation.

## Repeat without evolution

Download the three original ZIPs (leave the bulk histories in Drive):

1. [ON1 receipt](https://drive.google.com/file/d/15qBzg_etf0iXV9IJOQxmOU7tAZWKkrJl/view)
2. [JOIN1 static qualification](https://drive.google.com/file/d/10vFXHjaXFY6bc7dJri-o_whn4l4PDXNI/view)
3. [JOIN1 continuation receipt](https://drive.google.com/file/d/1HOmP6X7q743IzepS-6eGR9YOsxS2HZFp/view)

From the repository root (Python 3.12.16 / NumPy 2.3.5 verified):

```sh
python -B -m unittest research.sd_track_a_join1.test_regression -v
python -B -m research.sd_track_a_join1.audit ON1.zip QUALIFICATION.zip CONTINUATION.zip
```

The audit verifies the SHA-256s in `audit.ARCHIVES`, never executes archive
code, checks the static independent HB reference rows against the callable,
and checks exact ON1 prefixes, OFF parity, the action/energy ledger from
saved births, horizon stops, and clock-ratio intervals. Five focused tests
run without Drive access. The compact `reference.json` is the saved-data
target, not an adjustable tolerance.

ON1's 24 histories stop at u=1.02. The continuation's 32 histories reach
the declared A=1.20 horizon, with 18 jointly post-join stations and all 216
ratio intervals positive and below proportional response. The
[continuation verdict](https://drive.google.com/file/d/1Y1u6GFF3kUDt-Ar_lwFyTV1EWIw3egbA/view)
describes the tested chart. Clock 1 is the reconstructed chart convention,
not a physical clock selection. No full-cycle coverage, physical rate,
automatic release, return, cooling, or production opt-in follows.
