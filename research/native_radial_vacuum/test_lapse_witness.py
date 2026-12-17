"""Flat zero-time lapse controls. No replacement operator is registered."""
from dataclasses import replace
from fractions import Fraction as F
import unittest

import numpy as np

from engine import lattice_wall as wall
from .audit import manufacture
from .geometry import vacuum_rows


def centred(f, x, order):
    weights, scale = {
        4: ((1, -8, 0, 8, -1), 12),
        6: ((-1, 9, -45, 0, 45, -9, 1), 60),
    }[order]
    return sum(w*f(x+j-order//2) for j, w in enumerate(weights))/scale


def flat_rates(n, lapse):
    _, grid, q, origin, _ = manufacture(n, True, "flat")
    r = grid.centers
    q.alpha[:] = lapse(r)
    rates = vacuum_rows(grid, q, origin=origin, regular=True)
    shear, trace = rates["Aa_L2"], rates["K_L2"]
    # At zero shear the two rate fields enter M linearly. Bind Aa as
    # W1b while the trace always uses W1, even for equal-valued arrays.
    stage = replace(q, Aa=shear, K=trace)
    bound = wall.bind(grid, stage)
    momentum = vacuum_rows(bound, stage, origin=origin, regular=True)["M"]
    return grid, q, momentum


class FlatLapseWitness(unittest.TestCase):
    def test_centre_components(self):
        # Unit spacing. Odd derivatives divided by signed half-cell radii
        # produce the even extension of the angular Hessian.
        for x in (F(1, 2), F(3, 2), F(17, 2)):
            for p in (4, 6):
                for order in (4, 6):
                    def t(y):
                        return centred(lambda z: z**p, y, order)/y

                    angular = t(x)
                    radial = angular + x*centred(t, x, 4)
                    bias = -24 if p == 6 and order == 4 else 0
                    self.assertEqual(angular - p*x**(p-2), bias)
                    self.assertEqual(radial - p*(p-1)*x**(p-2), bias)
                    if order == 4 and p == 6:
                        direct = sum(w*(x+j-2)**p for j, w in
                                     enumerate((-1, 16, -30, 16, -1)))/12
                        self.assertEqual(radial - direct, -16)

    def test_alternating_mode(self):
        grid, q, actual = flat_rates(
            192, lambda r: 1 + .01*(-1.)**np.arange(len(r))*((r > 2) & (r < 10))
        )
        scalar = replace(grid, tensor_fields=None)
        r = grid.centers

        def d(y):
            return scalar.cell_derivative_fourth(y, parity=1)

        t = d(q.alpha)/r
        radial = scalar.cell_second_derivative_fourth(q.alpha, parity=1)
        # M' = 2 X² [D(t) - (radial-t)/r] on centred rows.
        expected = 2*q.X**2*(d(t) - (radial-t)/r)
        np.testing.assert_allclose(actual[:-2], expected[:-2], atol=3e-12, rtol=1e-12)
        j = 96
        self.assertAlmostEqual(radial[j]*grid.dr**2, -16*.01/3, places=13)
        self.assertGreater(abs(actual[j]), 1)
        # A tempting composition forces M' to vanish but loses the
        # entire radial response on the interior checkerboard.
        self.assertAlmostEqual(t[j] + r[j]*d(t)[j], 0., places=13)

    def test_wall_rate_compatibility(self):
        # W1 Kdot and W1b A_adot both require alpha''' + 2 alpha''/R = 0
        # at a flat wall with alpha'=0. z² + 5z³/6 satisfies this condition.
        def compatible(r):
            z = 1 - (r/12)**2
            return 1 + .01*(z**2 + 5*z**3/6)

        def cosine(r):
            return (1 + .01*np.cos(np.pi*r/12))/.99

        def outer(lapse, n):
            return max(abs(flat_rates(n, lapse)[2][-2:]))

        # Regression windows for the existing closure on these grids only.
        good = outer(compatible, 96)/outer(compatible, 192)
        bad = outer(cosine, 96)/outer(cosine, 192)
        self.assertTrue(5 < good < 10)
        self.assertTrue(1.8 < bad < 2.1)
