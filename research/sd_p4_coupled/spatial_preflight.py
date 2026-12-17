"""Run the paired synthetic spatial preflight for coupled P4 research."""

import argparse
import json

from research.native_radial_vacuum.p4_spatial import GRID_SIZES, SHEAR_SIGNS, evaluate

REFERENCE_CELLS = 216


def preflight(cells=REFERENCE_CELLS):
    """Return both signed zero-time receipts before any coupled wall work."""
    cases = {sign: evaluate(cells, sign, derivative="uniform") for sign in SHEAR_SIGNS}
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
