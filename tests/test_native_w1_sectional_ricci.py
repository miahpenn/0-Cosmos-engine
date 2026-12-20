"""Manufactured F23 coverage. Geometry only; no finite time steps."""
from unittest.mock import patch

import numpy as np

from engine import lattice_wall as wall
from engine.native_geometry import (
    NativeSphericalCellGrid, metric_connection_lambda, native_bssn_geometry_terms,
)
from engine.v55_pirk_adapter import vendor_modules


def flat_pullback(grid, amplitude):
    """Euclidean spatial metric in the regular chart ρ=r exp(H)."""
    _, vac, _ = vendor_modules()
    r = grid.centers
    x = r / 12.
    H = amplitude * (1. - x*x)**4
    m = 1. - 8. * amplitude * x*x * (1. - x*x)**3
    q = vac.flat_state(grid)
    q.a[:] = m**(4./3.)
    q.b[:] = m**(-2./3.)
    q.X[:] = np.exp(-H) * m**(-1./3.)
    g = wall.bind(grid, q) if wall.is_lattice_wall(grid) else grid
    q.Lambda[:] = metric_connection_lambda(g, q)
    return g, q


def test_w1_flat_pullback_intrinsic_value_and_rate():
    errors = []
    join_errors = []
    _, vac, _ = vendor_modules()
    for n in (24, 48, 96):
        grid = wall.LatticeNativeWallGrid(n, 12., clock=wall.W1_FACE_CLOCK)
        g, q = flat_pullback(grid, .012)

        def read(e):
            g, q = flat_pullback(grid, .012 + .004*e)
            w = native_bssn_geometry_terms(g, q)
            return np.array([w['R_metric'], w['Rr_r_metric']])

        terms = native_bssn_geometry_terms(g, q)
        np.testing.assert_array_equal(terms["delta_R_scalar_connection"], 0)
        np.testing.assert_array_equal(terms["delta_Rr_r_connection"], 0)
        def secant(h):
            return (read(h)-read(-h))/(2*h)
        rate = (4*secant(.0625)-secant(.125))/3
        value = read(0.)
        errors.append(np.maximum(abs(value[:, 0]), abs(rate[:, 0])))
        join_errors.append(np.max(abs(rate[:, -5:-2]), axis=1))
        flat = native_bssn_geometry_terms(grid, vac.flat_state(grid))
        assert np.max(abs(flat["R"])) < 5e-14
    errors = np.array(errors)
    assert np.all(errors[:-1] > 8*errors[1:])
    join_errors = np.array(join_errors)
    assert np.all(join_errors[:-1] > 8*join_errors[1:])


def test_scope_and_planted_connection_response():
    variants = [NativeSphericalCellGrid(96, 12.)]
    variants += [wall.LatticeNativeWallGrid(96, 12., clock=c)
                 for c in ('i', 'ii', wall.W1_FACE_CLOCK)]
    for grid in variants:
        g, q = flat_pullback(grid, .013)
        actual = native_bssn_geometry_terms(g, q)
        with patch("engine.native_geometry.geometry._w1_sectional_intrinsic_ricci",
                   return_value=None):
            prior = native_bssn_geometry_terms(g, q)
        on = getattr(grid, "clock", None) == wall.W1_FACE_CLOCK
        for key in prior:
            np.testing.assert_array_equal(actual[key][-2:], prior[key][-2:])
            if not on:
                np.testing.assert_array_equal(actual[key], prior[key])
        if not on:
            continue
        r = g.centers
        x = r/12.
        plant = 1e-4*r*(1.-x*x)**3
        derivative = 1e-4*(1.-x*x)**2*(1.-7.*x*x)
        da = g.cell_derivative_fourth(q.a, parity=1)
        signs = []
        for sign in (-1, 1):
            p = q.copy()
            p.Lambda[:] += sign*plant
            z = native_bssn_geometry_terms(wall.bind(g, p), p)
            for key in ("R_metric", "Rr_r_metric", "Rtheta_theta_metric"):
                np.testing.assert_array_equal(z[key], actual[key])
            signs.append(np.stack([z["R"]-actual["R"], z["Rr_r"]-actual["Rr_r"]]))
        np.testing.assert_allclose(signs[0], -signs[1], atol=1e-15, rtol=0)
        wanted = q.X**2 * np.stack([derivative, derivative+.5*da/q.a*plant])
        np.testing.assert_allclose(signs[1], wanted, atol=1e-10, rtol=0)
