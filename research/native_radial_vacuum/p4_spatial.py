"""Zero-time P4 spatial harness for the closed, manufactured R13 vacuum slice."""

import argparse
import hashlib
import json
from fractions import Fraction
from math import comb

import numpy as np

from ._p4_retained import RetainedGrid, manufacture_offsets

GRID_SIZES = (216, 648, 1080)
SHEAR_SIGNS = ("positive", "negative")
DERIVATIVES = ("baseline", "uniform")
FIELDS = ("r4_H", "r4_M", "pinned_H", "pinned_M", "connection_constraint")
TOTAL_LIMITS = (1e-10, 1e-12, 1e-10, 1e-12)
WALL_SLOPE_LIMIT = 1e-8
_BUMP = tuple(Fraction(3, 100) * (-1)**j * comb(10, j) for j in range(11))
_INTEGRATED = tuple(512 * c / (2*j+3) for j, c in enumerate(_BUMP))
_TRACE_OFFSET = -3 * sum(_INTEGRATED) / 12**3


def _closed_r13(cells, sign):
    """Sample the finite trace polynomial and its exact closed-wall moment."""
    orientation = 1 if sign == "positive" else -1
    trace_offset = orientation * _TRACE_OFFSET
    trace = np.empty(cells)
    shear = np.empty(cells)
    for i in range(cells):
        r = Fraction(6 * (2*cells - 2*i - 1), cells)
        z = min(r / 8, Fraction(1))
        bump = sum(c * z**(2*j) for j, c in enumerate(_BUMP))
        moment = sum(c * z**(2*j+3) for j, c in enumerate(_INTEGRATED))
        trace[i] = float(orientation * bump + trace_offset)
        shear[i] = float(orientation * (2*bump/3 - 2*moment/r**3))
    return manufacture_offsets(cells, trace, shear, float(trace_offset))


def _probe_retained(state, *, derivative):
    """Internal replay entry for retained R18/R23 source bytes."""
    if derivative not in DERIVATIVES:
        raise ValueError("unknown radial derivative")
    if (state.dtype != np.float64 or state.ndim != 2 or state.shape[0] != 6
            or state.shape[1] not in GRID_SIZES or not np.isfinite(state).all()
            or np.any(state[[0, 1, 2, 5]] <= -1)):
        raise ValueError("invalid retained P4 state")
    grid = RetainedGrid(state.shape[1])
    connection, rates, wall_slope = grid.assemble(state, uniform=derivative == "uniform")

    def read(width):
        return grid.read(state + width * rates[:6], connection + width * rates[6])

    base = read(0.)
    if np.any(base[:, 4]):
        raise ArithmeticError("initial discrete connection constraint failed")
    probes = {"complex": read(1e-24j).imag / 1e-24}
    for label, width in (("fine", 1 / 64), ("wide", 1 / 32)):
        probes[label] = (8 * (read(width) - read(-width))
                         - (read(2 * width) - read(-2 * width))) / (12 * width)
    if (not np.isfinite(wall_slope) or not np.isfinite(base).all()
            or not np.isfinite(rates).all()
            or not all(np.isfinite(row).all() for row in probes.values())):
        raise ArithmeticError("nonfinite P4 readout")
    return base, connection, rates, float(wall_slope), probes


def evaluate(cells, shear_sign, *, derivative):
    """Evaluate the two frozen retained readers and return a JSON-ready receipt.

    The total ceilings apply to the observed probes of this manufactured case.
    Ideal spatial and execution allocations require their independent references.
    """
    if type(cells) is not int or cells not in GRID_SIZES:
        raise ValueError("unsupported P4 grid")
    if shear_sign not in SHEAR_SIGNS:
        raise ValueError("unknown shear sign")
    state = _closed_r13(cells, shear_sign)
    base, connection, rates, wall_slope, probes = _probe_retained(state, derivative=derivative)

    maxima = {label: np.max(np.abs(rows[:, :4]), axis=0).tolist()
              for label, rows in probes.items()}
    within_limits = abs(wall_slope) <= WALL_SLOPE_LIMIT and all(
        value <= limit for row in maxima.values() for value, limit in zip(row, TOTAL_LIMITS)
    )
    return {
        "schema_version": 1,
        "case": "closed_R13_vacuum",
        "cells": cells,
        "shear_sign": shear_sign,
        "radial_derivative": derivative,
        "row_order": "centre_first",
        "fields": FIELDS,
        "base": base.tolist(),
        "radii": (12 * (2*np.arange(cells) + 1) / (2*cells)).tolist(),
        "retained_state_fields": ("a_minus_1", "b_minus_1", "X_minus_1", "Aa", "K", "alpha_minus_1"),
        "rate_fields": ("a", "b", "X", "Aa", "K", "alpha", "Lambda"),
        "retained_state": state[:, ::-1].T.tolist(),
        "initialized_Lambda": connection[::-1].tolist(),
        "rates": rates[:, ::-1].T.tolist(),
        "input_sha256": hashlib.sha256(np.asarray(state, dtype="<f8").tobytes()).hexdigest(),
        "probes": {label: rows.tolist() for label, rows in probes.items()},
        "max_abs": maxima,
        "wall_slope": wall_slope,
        "absolute_limits": TOTAL_LIMITS,
        "wall_slope_limit": WALL_SLOPE_LIMIT,
        "absolute_limits_met": within_limits,
        "retained_total_status": "PASS" if within_limits else "HOLD",
        "qualification": "unscored",
        "scientific_admission": False,
        "physical_evolution": False,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", required=True, type=int, choices=GRID_SIZES)
    parser.add_argument("--shear", required=True, choices=SHEAR_SIGNS)
    parser.add_argument("--radial-derivative", required=True, choices=DERIVATIVES)
    args = parser.parse_args(argv)
    report = evaluate(args.cells, args.shear, derivative=args.radial_derivative)
    print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
