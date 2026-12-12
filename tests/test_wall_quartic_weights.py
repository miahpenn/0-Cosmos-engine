"""Independent exact interpolation checks for the two lattice wall closures."""
from fractions import Fraction

import numpy as np
import pytest

from engine.lattice_wall import _PW


@pytest.mark.parametrize("g", [1, 2])
@pytest.mark.parametrize("value", [False, True])
def test_quartic_weights(g, value):
    # Construct the five cardinal polynomials by rational elimination.
    nodes = [Fraction(-i, 2) for i in (1, 3, 5, 7)]
    constraint = 0 if value else 1
    matrix = [
        [x**k for x in nodes] + [Fraction(k == constraint)]
        + [Fraction(j, 2)**k for j in (1, 3)]
        for k in range(5)
    ]
    for i in range(5):
        pivot = next(j for j in range(i, 5) if matrix[j][i])
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        row = [v / matrix[i][i] for v in matrix[i]]
        matrix[i] = row
        for j in range(5):
            if i != j:
                matrix[j] = [a - matrix[j][i] * b for a, b in zip(matrix[j], row)]
    expected = np.array([row[5:] for row in matrix], dtype=float).T[:g]
    actual = _PW[g, value]
    assert actual.shape == (g, 5)
    assert actual.dtype == np.float64
    assert actual.tobytes() == expected.tobytes()

    from research.lattice_cell_v1 import _PW as reference

    assert reference[g, value].tobytes() == expected.tobytes()
