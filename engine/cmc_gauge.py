"""Stage-aware constant-mean-curvature lapse for the production BSSN branch.

The CMC target is obtained by a geometric projection of the actual K RHS over
the whole proper spatial slice. This removes the previous outer-region
selection from the gauge itself: no weak-field assumption is used to choose
the CMC time rate, and no fitted gauge coefficient, lapse floor, or physical
source is introduced.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.linalg import solve_banded

from .v55_matter import metric_slice_from_q, total_matter_projection
from . import v55_pirk_adapter as adapter


def _d1(grid, values, parity):
    return grid.cell_derivative_fourth(values, parity=parity)


# Fourth-order lapse rows (DERIVATION-W1-lapse-operator-fourth-order-2026-12-05,
# Drive 1wnPwuaA3foSkUDA0jrYYb_0d2XfR1HXuW65QLEqxv4g, section 2). Integer
# numerators over 12 h (first derivative) and 12 h**2 (second derivative).
# The second derivative is a dedicated five-point stencil, not D1 twice: D1
# annihilates the alternating grid mode (-1)**i and would leave it free.
#
# Interior rows 2 <= i <= n-3, cells i-2..i+2.
_INTERIOR_D1 = (1.0, -8.0, 0.0, 8.0, -1.0)
_INTERIOR_D2 = (-1.0, 16.0, -30.0, 16.0, -1.0)
# Centre rows: alpha is even, so the mirror-cell ghosts alpha[-1] = alpha[0]
# and alpha[-2] = alpha[1] are folded into the interior stencils.
# Row 0, cells 0..2.
_CENTRE0_D1 = (-8.0, 9.0, -1.0)
_CENTRE0_D2 = (-14.0, 15.0, -1.0)
# Row 1, cells 0..3.
_CENTRE1_D1 = (-7.0, 0.0, 8.0, -1.0)
_CENTRE1_D2 = (15.0, -30.0, 16.0, -1.0)
# Row n-2, cells n-5..n-1 (offsets -3..+1): the exact solution of the
# five-point Taylor system, the same fit the K right side uses at that cell.
_EDGE_D1 = (-1.0, 6.0, -18.0, 10.0, 3.0)
_EDGE_D2 = (-1.0, 4.0, 6.0, -20.0, 11.0)


def _lapse_operator_rows(n):
    """Return (first_cell, d1_numerators, d2_numerators) for rows 0..n-2.

    Row n-1 is not returned: it carries the outer normalization alpha = 1.
    """
    if n < 5:
        raise ValueError("fourth-order CMC lapse rows require at least five cells")
    rows = [(0, _CENTRE0_D1, _CENTRE0_D2), (0, _CENTRE1_D1, _CENTRE1_D2)]
    rows.extend((i - 2, _INTERIOR_D1, _INTERIOR_D2) for i in range(2, n - 2))
    rows.append((n - 5, _EDGE_D1, _EDGE_D2))
    return rows


def _proper_volume_weights(grid, geometry) -> tuple[np.ndarray, float]:
    """Return validated spherical proper-volume weights and their finite sum.

    The production convention is sqrt(gamma) = r**2*sqrt(a)*b/X**3.
    Invalid metric coefficients are rejected; they are never projected through
    a floor because that would silently change the spatial measure.
    """
    r = np.asarray(grid.centers, dtype=float)
    a = np.asarray(geometry.a, dtype=float)
    b = np.asarray(geometry.b, dtype=float)
    X = np.asarray(geometry.X, dtype=float)
    dr = float(grid.dr)

    if r.ndim != 1 or r.size == 0:
        raise ValueError("CMC radial centres must be a non-empty one-dimensional array")
    if a.shape != r.shape or b.shape != r.shape or X.shape != r.shape:
        raise ValueError("CMC metric arrays must match the radial-centre shape")
    if not math.isfinite(dr) or dr <= 0.0:
        raise FloatingPointError("CMC radial spacing must be finite and positive")
    if not np.all(np.isfinite(r)) or np.any(r <= 0.0):
        raise FloatingPointError("CMC radial centres must be finite and positive")
    # These weights assume uniform cell-centred spacing from the origin. Check
    # that invariant at the coordinate's own floating-point scale rather than
    # accepting within-cell offsets under a unit-sized absolute tolerance.
    with np.errstate(over="ignore", invalid="ignore"):
        expected_centers = (np.arange(r.size, dtype=float) + 0.5) * dr
    if not np.all(np.isfinite(expected_centers)):
        raise FloatingPointError("CMC expected radial centres must remain finite")
    center_scale = max(
        float(np.max(np.abs(r))),
        float(expected_centers[-1]),
        dr,
    )
    center_tolerance = 64.0 * math.ulp(center_scale)
    if (
        np.any(np.diff(r) <= 0.0)
        or float(np.max(np.abs(r - expected_centers))) > center_tolerance
    ):
        raise FloatingPointError(
            "CMC radial centres must be uniform and cell-centred"
        )
    for name, values in (("a", a), ("b", b), ("X", X)):
        if not np.all(np.isfinite(values)) or np.any(values <= 0.0):
            raise FloatingPointError(
                f"CMC proper-volume metric component {name} must be finite and positive"
            )

    # Derived values can overflow even when all inputs are individually finite.
    # Suppress only NumPy warnings here; the following contract rejects bad
    # results explicitly instead of replacing them with a floor or clamp.
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        weights = r**2 * np.sqrt(a) * b / X**3
        weights = weights * dr
        total_weight = float(np.sum(weights))
    if not np.all(np.isfinite(weights)) or np.any(weights <= 0.0):
        raise FloatingPointError(
            "CMC proper-volume projection has non-finite or nonpositive cell weight"
        )
    if not math.isfinite(total_weight) or total_weight <= 0.0:
        raise FloatingPointError("CMC proper-volume projection has invalid total weight")
    return weights, total_weight


def _project_kdot_from_weights(
    grid, geometry, scalars, matter, weights: np.ndarray, total_weight: float,
    *, electromagnetic_projection=None,
) -> float:
    """Project the actual K RHS using an already-validated proper measure."""
    _, vacuum, _ = adapter.vendor_modules()
    l2 = vacuum.primary_l2_rhs(grid, geometry)
    if electromagnetic_projection is None:
        l3 = adapter.primary_l3_with_matter(
            grid, geometry, scalars, matter
        )
    else:
        l3 = adapter.primary_l3_with_matter(
            grid, geometry, scalars, matter,
            electromagnetic_projection=electromagnetic_projection,
        )
    # Validate each source contribution before combining them. Checking only
    # the sum is insufficient: NumPy can broadcast a malformed singleton
    # array against the grid-shaped contribution and hide the shape defect.
    components = []
    for label, result in (("L2", l2), ("L3", l3)):
        component = np.asarray(result["K"], dtype=float)
        if component.shape != weights.shape:
            raise FloatingPointError(
                f"CMC proper-volume projection has a mismatched {label} K RHS shape"
            )
        if not np.all(np.isfinite(component)):
            raise FloatingPointError(
                "CMC proper-volume projection has a non-finite or mismatched K RHS"
            )
        components.append(component)

    with np.errstate(over="ignore", invalid="ignore"):
        raw = components[0] + components[1]
    if not np.all(np.isfinite(raw)):
        raise FloatingPointError(
            "CMC proper-volume projection has a non-finite or mismatched K RHS"
        )

    with np.errstate(over="ignore", invalid="ignore"):
        weighted_rhs = weights * raw
        numerator = float(np.sum(weighted_rhs))
        projected_kdot = numerator / total_weight
    if not np.all(np.isfinite(weighted_rhs)) or not math.isfinite(projected_kdot):
        raise FloatingPointError("CMC proper-volume projection produced a non-finite result")
    return float(projected_kdot)


def target_kdot(
    grid, geometry, scalars, matter, outer_frac: float = 0.20, *,
    electromagnetic_projection=None,
) -> float:
    """Project the actual K RHS onto the CMC mode using proper 3-volume.

    outer_frac remains accepted for API compatibility, but is deliberately
    unused: selecting a fixed outer fraction makes the gauge response depend
    on a coordinate-region choice. The proper-volume projection is intrinsic
    to the current spatial slice.
    """
    del outer_frac
    weights, total_weight = _proper_volume_weights(grid, geometry)
    if electromagnetic_projection is None:
        return _project_kdot_from_weights(
            grid, geometry, scalars, matter, weights, total_weight
        )
    return _project_kdot_from_weights(
        grid, geometry, scalars, matter, weights, total_weight,
        electromagnetic_projection=electromagnetic_projection,
    )

def solve_cmc_lapse(
    grid,
    geometry,
    scalars,
    matter,
    outer_frac: float = 0.20,
    *,
    electromagnetic_projection=None,
) -> tuple[np.ndarray, float]:
    """Solve the positive CMC lapse equation on the supplied stage."""
    # Validate the full proper-volume/grid contract before the geometry or
    # matter projections below can consume an invalid metric. Reuse this
    # measure for the K-RHS projection so it is formed only once per solve.
    del outer_frac
    weights, total_weight = _proper_volume_weights(grid, geometry)
    metric = metric_slice_from_q(grid, geometry)
    if electromagnetic_projection is None:
        total = total_matter_projection(grid, geometry, scalars, matter)
    else:
        total = total_matter_projection(
            grid, geometry, scalars, matter,
            electromagnetic_projection=electromagnetic_projection,
        )

    a = np.asarray(geometry.a)
    b = np.asarray(geometry.b)
    X = np.asarray(geometry.X)
    r = np.asarray(grid.centers)
    inv = X * X / a

    ap = _d1(grid, a, 1)
    bp = _d1(grid, b, 1)
    Xp = _d1(grid, X, 1)
    chip = -0.5 * Xp / X
    # First-derivative coefficient of the scalar Laplacian, in the same form
    # as the K right side's lap_alpha:
    #   D^2 alpha = inv * (alpha'' - c alpha').
    c = 0.5 * ap / a - bp / b - 2.0 * chip - 2.0 / r

    # K_ij K^ij = 3/2 Aa^2 + K^2/3 in spherical BSSN.
    Q = (
        1.5 * geometry.Aa * geometry.Aa
        + geometry.K * geometry.K / 3.0
        + 4.0 * math.pi * (total["rho"] + total["pr"] + 2.0 * total["pt"])
    )

    if electromagnetic_projection is None:
        kdot = _project_kdot_from_weights(
            grid, geometry, scalars, matter, weights, total_weight
        )
    else:
        kdot = _project_kdot_from_weights(
            grid, geometry, scalars, matter, weights, total_weight,
            electromagnetic_projection=electromagnetic_projection,
        )
    m = Q / inv
    rhs = -kdot / inv

    # The K right side is K_t = -D^2 alpha + Q alpha with the fourth-order
    # D^2. The CMC slice needs K_t = kdot at every cell, so each row applies
    # to alpha exactly the discrete operator the K right side applies:
    #   (D2 alpha)_i - c_i (D1 alpha)_i - m_i alpha_i = -kdot / inv_i
    # for i = 0..n-2 (rows divided by inv_i). Then K_t = kdot holds at those
    # cells to solve round-off, whatever the operator's truncation error.
    # The former three-point rows left (inv)(L2 - L4) alpha in K_t, a
    # dt-independent centre drift (AMENDMENT-1-FINDING-W1-run-STOP-cause,
    # Drive 1CfMqWQ_BbNVd0yRx79RnNfahziE2trhfzykDVfN8Zj4).
    #
    # Centre: mirror-cell even ghosts (exact for alpha = r^2, r^4); no
    # special row is needed for 2/r because D1 alpha is O(r_0) at cell 0.
    # Edge: the last cell keeps the Dirichlet normalization alpha = 1.
    # The rows are not an M-matrix, so positivity is not structural and the
    # guard below stays.
    n = grid.n
    h = grid.dr
    lower, upper = 3, 2
    band = np.zeros((lower + upper + 1, n), dtype=float)
    bvec = np.zeros(n, dtype=float)
    d1_scale = 12.0 * h
    d2_scale = 12.0 * h**2
    for i, (first, d1w, d2w) in enumerate(_lapse_operator_rows(n)):
        for k, (w1, w2) in enumerate(zip(d1w, d2w)):
            j = first + k
            band[upper + i - j, j] += w2 / d2_scale - c[i] * (w1 / d1_scale)
        band[upper, i] -= m[i]
        bvec[i] = rhs[i]

    # Outer normalization fixes the remaining CMC gauge scale.
    band[upper, n - 1] = 1.0
    bvec[n - 1] = 1.0

    alpha = solve_banded((lower, upper), band, bvec, check_finite=False)
    if not np.all(np.isfinite(alpha)):
        raise FloatingPointError("CMC lapse solve returned non-finite values")
    if float(np.min(alpha)) <= 0.0:
        raise ValueError(
            "CMC lapse solve has no positive solution on this stage: "
            f"min_alpha={float(np.min(alpha)):.17e}"
        )
    return alpha, kdot
