"""Synthetic zero-time regressions only."""

import numpy as np
import pytest

from .audit import manufacture, native
from .connection import _lambda_l2, wall_vacuum_rates


@pytest.mark.parametrize("case", ["flat", "shear", "tensor"])
def test_wall_source(case):
    _, grid, q, origin, _ = manufacture(48, True, case)
    if case == "tensor":
        q.Aa[:] = grid.centers**2 * 1e-6
    before = q.copy()
    rates = wall_vacuum_rates(grid, q, origin=origin)
    l3 = native.native_lambda_l3_rhs(grid, q)
    actual = native.native_lambda_l2_rhs(grid, q) + l3
    np.testing.assert_array_equal(actual[:-2], rates["Lambda"][:-2])
    np.testing.assert_allclose(actual[-2:], rates["Lambda"][-2:], rtol=0, atol=2e-16)

    # Freeze the former outer extension as a test-only negative control.
    # R is centre-odd, but incorrectly forcing it to zero at the wall
    # used to contaminate the radial derivative sent to the momentum term.
    radius = grid.centers * np.sqrt(q.b) / q.X
    u = np.r_[radius[-4:], grid._wall_ghosts(radius, 2, wall_value=0.)]
    dR_legacy = (u[:-4] - 8*u[1:-3] + 8*u[3:-1] - u[4:]) / (12*grid.dr)
    legacy = _lambda_l2(grid, q, dR_legacy) + l3
    for key in rates:
        np.testing.assert_array_equal(getattr(before, key), getattr(q, key))
    if case == "flat":
        np.testing.assert_array_equal(rates["Lambda"], 0)
    elif case == "shear":
        # R=r/X with constant X. The two dAa terms cancel exactly in
        # real arithmetic and 3 Aa R'/R cancels the algebraic term.
        assert abs(legacy[-1]) > 1e-3
        assert max(abs(rates["Lambda"])) < 1e-16
    else:
        assert abs(legacy[-1] - rates["Lambda"][-1]) > 1e-3


def test_scalar_roles():
    _, grid, q, origin, _ = manufacture(48, True, "tensor")
    q.alpha[:] = q.b
    q.K[:] = q.a
    q.Aa[:] = 1e-4
    # Perturb K alone to break the tensor alias while preserving D(K).
    rate = wall_vacuum_rates(grid, q, origin=origin)["Lambda"]
    q.K[:] += 1
    shifted = wall_vacuum_rates(grid, q, origin=origin)["Lambda"]
    np.testing.assert_allclose(rate, shifted, atol=2e-14, rtol=0)
    q.alpha[:] *= 2
    doubled = wall_vacuum_rates(grid, q, origin=origin)["Lambda"]
    np.testing.assert_allclose(2*shifted, doubled, atol=1e-17, rtol=0)


def test_scope():
    _, grid, q, origin, _ = manufacture(24, True, "flat")
    with pytest.raises(ValueError, match="binding"):
        wall_vacuum_rates(grid, q.copy(), origin=origin)
    q.beta[-1] = 1e-12
    with pytest.raises(ValueError, match="zero shift"):
        wall_vacuum_rates(grid, q, origin=origin)
    _, grid, q, origin, _ = manufacture(24, False, "flat")
    with pytest.raises(ValueError, match="native wall"):
        wall_vacuum_rates(grid, q, origin=origin)
