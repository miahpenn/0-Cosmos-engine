"""Score the returned unscaled CMC system without importing Native or solving it."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

N = 16
ORDER = 36
DIM = 2 * (N + 1) + 1
U = F(1, 2**53)
RESIDUAL_LIMIT = F("2e-14")
INVERSE_DEFECT_LIMIT = F(1, 8)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def evaluate(coefficients, y):
    value = 0
    for coefficient in reversed(coefficients):
        value = value*y + coefficient
    return value


def exact_source(fixture, y):
    epsilon = F(fixture["epsilon"])
    w = list(map(F, fixture["w"]))
    laplace = list(map(F, fixture["laplace_w"]))
    return [(1 + epsilon*evaluate(laplace, node)) / (1 + epsilon*evaluate(w, node))
            for node in y]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def dyadics(evidence, name, shape):
    array = np.asarray(evidence[name])
    require(array.dtype == np.float64 and array.shape == shape
            and np.isfinite(array).all(), f"invalid {name} binary64 array")
    if array.ndim == 2:
        return [[F(float(v)) for v in row] for row in array]
    return [F(float(v)) for v in array]


def score(evidence, fixture, nodes):
    matrix = dyadics(evidence, "matrix", (DIM, DIM))
    rhs = dyadics(evidence, "rhs", (DIM,))
    solution = dyadics(evidence, "solution", (DIM,))
    rate, flux_factor, incoming_flux = dyadics(evidence, "scalars", (3,))
    y = dyadics(evidence, "y", (nodes,))
    q = dyadics(evidence, "Q", (nodes,))
    incoming = dyadics(evidence, "incoming", (DIM,))
    expected_incoming = [F(i % 2 == 0) for i in range(DIM-1)]
    expected_incoming.append(F(float.fromhex(fixture["incoming_flux_hex"])))
    require(incoming == expected_incoming and incoming_flux == expected_incoming[-1],
            "incoming lapse or flux mismatch")
    require(flux_factor == 2 and rhs[-1] == 0, "flat face or normalization mismatch")
    t = F(61, 124)  # Last centre in the last cell, in the local y coordinate.
    normalizer = [F(0)]*(DIM-5) + [
        1-3*t**2+2*t**3, F(31,29)*t*(1-t)**2, 3*t**2-2*t**3, -t**2*(1-t),
    ]
    require(max(abs(a-b) for a,b in zip(matrix[-1][:-1], normalizer)) <= 16*U,
            "unexpected normalization row")
    require(matrix[-1][-1] == 0 and all(matrix[j][-1] == -(j == DIM-3)
                                      for j in range(DIM-1)), "flux column mismatch")
    require(all(0 < node < 1 for node in y) and all(a < b for a,b in zip(y,y[1:])),
            "invalid quadrature nodes")
    q_exact = exact_source(fixture, y)
    source_error = max(abs(actual - expected) for actual, expected in zip(q, q_exact))
    require(source_error <= 64*U*max(1, max(q_exact)), "manufactured source mismatch")
    require(abs(rate-1) <= 8*U, "projected rate mismatch")

    x_exact = list(map(F, fixture["target"]))
    require(x_exact[-2:] == [0, 0], "unexpected target outgoing flux")
    model_defects = [dot(row, x_exact)-b for row, b in zip(matrix, rhs)]
    model_defect = max(map(abs, model_defects))
    require(model_defect <= RESIDUAL_LIMIT, "analytic target disagrees with returned system")
    solve_defects = [dot(row, solution)-b for row, b in zip(matrix, rhs)]
    residuals = list(map(abs, solve_defects))
    residual = max(residuals)
    require(residual <= RESIDUAL_LIMIT, "unscaled solve residual too large")
    row_scales = [sum(abs(a*x) for a, x in zip(row, solution)) + abs(b)
                  for row, b in zip(matrix, rhs)]
    require(all(r <= 256*U*s for r,s in zip(residuals, row_scales)),
            "rowwise backward error too large")
    backward_error = max((r/s for r,s in zip(residuals, row_scales) if s), default=F(0))

    inverse = [[F(float.fromhex(v)) for v in row] for row in fixture["surrogate_inverse_hex"]]
    columns = list(zip(*matrix))
    defect_rows = [sum(abs(F(i == j)-dot(row, column)) for j, column in enumerate(columns))
                   for i, row in enumerate(inverse)]
    defect = max(defect_rows)
    require(defect <= INVERSE_DEFECT_LIMIT, "inverse certificate failed")
    difference = [r-s for r,s in zip(solve_defects, model_defects)]
    preconditioned = [dot(row, difference) for row in inverse]
    # For e = solution - target, e = C L e + (I - C L)e.
    forward_bound = max(map(abs, preconditioned))/(1-defect)
    fixed_ceiling = F("3e-11")
    coefficient_error = max(abs(a-b) for a,b in zip(solution, x_exact))
    require(coefficient_error <= forward_bound <= fixed_ceiling,
            "forward error bound failed")

    slope_to_flux = flux_factor/F(fixture["outer_slope_scale"])
    physical_flux = slope_to_flux*solution[-2]
    slope_bound = abs(preconditioned[-2]) + defect_rows[-2]*forward_bound
    physical_flux_bound = abs(slope_to_flux)*slope_bound
    require(abs(physical_flux) <= physical_flux_bound <= F("3e-10"),
            "physical flux bound failed")
    normalization_error = dot(normalizer, solution[:-1])
    require(abs(normalization_error) <= RESIDUAL_LIMIT, "last-centre lapse mismatch")
    return {
        "rate": float(rate),
        "source_error_inf": float(source_error),
        "model_defect_inf": float(model_defect),
        "solve_residual_inf": float(residual),
        "backward_error_max": float(backward_error),
        "inverse_defect_inf": float(defect),
        "forward_bound_inf": float(forward_bound),
        "predeclared_forward_ceiling_inf": float(fixed_ceiling),
        "coefficient_and_multiplier_error_inf": float(coefficient_error),
        "last_centre_lapse_error": float(normalization_error),
        "numerical_outgoing_flux": float(solution[-1]),
        "physical_outgoing_flux": float(physical_flux),
        "physical_flux_bound": float(physical_flux_bound),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    fixture = json.loads(Path(__file__).with_name("fixture.json").read_text())
    with np.load(args.evidence, allow_pickle=False) as evidence:
        result = score(evidence, fixture, 2*N*ORDER)
    print(json.dumps(result, indent=2, allow_nan=False))
