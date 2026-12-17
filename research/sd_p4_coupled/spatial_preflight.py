"""Run the paired synthetic spatial preflight for coupled P4 research."""

import argparse
import json

import numpy as np

from research.native_radial_vacuum.p4_spatial import (
    FIELDS,
    GRID_SIZES,
    SHEAR_SIGNS,
    TOTAL_LIMITS,
    WALL_SLOPE_LIMIT,
    evaluate,
)

REFERENCE_CELLS = 216
PROBES = ("fine", "wide", "complex")


def _read_case(cells, sign):
    case = evaluate(cells, sign, derivative="uniform")
    expected = {
        "schema_version": 1,
        "case": "closed_R13_vacuum",
        "cells": cells,
        "shear_sign": sign,
        "radial_derivative": "uniform",
        "row_order": "centre_first",
        "fields": FIELDS,
        "qualification": "unscored",
    }
    if not isinstance(case, dict) or any(case.get(key) != value for key, value in expected.items()):
        raise ValueError(f"spatial receipt identity mismatch for {sign}")
    if case.get("scientific_admission") is not False or case.get("physical_evolution") is not False:
        raise ValueError(f"spatial receipt authority mismatch for {sign}")
    probes = case.get("probes")
    if not isinstance(probes, dict) or set(probes) != set(PROBES):
        raise ValueError(f"incomplete spatial probes for {sign}")

    wall = case.get("wall_slope")
    if type(wall) not in (float, int) or not np.isfinite(wall):
        raise ValueError(f"invalid spatial wall slope for {sign}")
    within_limits = abs(wall) <= WALL_SLOPE_LIMIT
    for label in PROBES:
        rows = np.asarray(probes[label])
        if (rows.shape != (cells, len(FIELDS)) or rows.dtype.kind not in "fiu"
                or not np.isfinite(rows).all()):
            raise ValueError(f"incomplete or nonfinite {label} spatial probe for {sign}")
        within_limits = within_limits and bool(np.all(np.abs(rows[:, :4]) <= TOTAL_LIMITS))

    status = "PASS" if within_limits else "HOLD"
    if case.get("absolute_limits_met") is not within_limits or case.get("retained_total_status") != status:
        raise ValueError(f"spatial receipt verdict mismatch for {sign}")
    return case


def preflight(cells=REFERENCE_CELLS):
    """Return both signed zero-time receipts before any coupled wall work."""
    cases = {sign: _read_case(cells, sign) for sign in SHEAR_SIGNS}
    passed = all(case["absolute_limits_met"] for case in cases.values())
    return {
        "schema_version": 1,
        "case": "paired_closed_R13_vacuum",
        "cells": cells,
        "radial_derivative": "uniform",
        "retained_total_status": "PASS" if passed else "HOLD",
        "qualification": "unscored",
        "scientific_admission": False,
        "physical_evolution": False,
        "cases": cases,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, choices=GRID_SIZES, default=REFERENCE_CELLS)
    args = parser.parse_args(argv)
    print(json.dumps(preflight(args.cells), allow_nan=False))


if __name__ == "__main__":
    main()
