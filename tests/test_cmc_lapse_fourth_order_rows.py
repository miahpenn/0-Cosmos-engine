"""W1 CMC lapse rows apply the K right side's own fourth-order operator.

DERIVATION-W1-lapse-operator-fourth-order-2026-12-05 (Drive
1wnPwuaA3foSkUDA0jrYYb_0d2XfR1HXuW65QLEqxv4g), PL1: on the stored f_ring A6
saves, the K equation K_t = primary_l2(K) + primary_l3_with_matter(K) evaluated
with the solved lapse equals the projected kdot at cells 0..n-2 to <= 1e-11.
No time step is taken. The full table is research/w1_fring_a6/lapse_operator_check.py.
"""
import copy
from pathlib import Path

import numpy as np
import pytest

from engine import cmc_gauge
from engine import v55_pirk_adapter as ad
from engine.production_kernel import V55ProductionKernel
from research.w1_fring_a6.m_profile import load_state

ARMS = Path(__file__).resolve().parents[1] / "results/research/w1_fring_a6/arms"


@pytest.fixture(scope="module")
def kernel_state():
    _, vac, _ = ad.vendor_modules()
    state = V55ProductionKernel().initialize(
        resolution=1200, r_max=60., outer_edge="open_edge",
        eight_node_areal=True, initial_structure="none",
    )
    return state, vac


def _k_rhs(grid, geometry, scalars, matter, vac, alpha):
    g = copy.deepcopy(geometry)
    np.copyto(g.alpha, alpha)
    return (np.asarray(vac.primary_l2_rhs(grid, g)["K"], float)
            + np.asarray(ad.primary_l3_with_matter(grid, g, scalars, matter)["K"], float))


@pytest.mark.parametrize("save", ["A1-t3.291", "A2-t3.291", "B1-t3.291", "A1-t0.8235"])
def test_k_equation_holds_to_roundoff_on_stored_states(kernel_state, save):
    state, vac = kernel_state
    with np.load(ARMS / f"{save}.npz") as z:
        load_state(state, z, vac)
    grid = state.grid
    alpha, kdot = cmc_gauge.solve_cmc_lapse(grid, state.geometry, state.scalars, state.matter)
    residual = _k_rhs(grid, state.geometry, state.scalars, state.matter, vac, alpha) - kdot
    assert float(np.max(np.abs(residual[:-1]))) <= 1e-11
    assert alpha[-1] == 1.0
    assert float(np.min(alpha)) > 0.0


def test_derived_rows_equal_vendor_lap_alpha(kernel_state):
    state, vac = kernel_state
    with np.load(ARMS / "A1-t3.291.npz") as z:
        load_state(state, z, vac)
    grid, geometry = state.grid, state.geometry
    a, b, X = (np.asarray(v, float) for v in (geometry.a, geometry.b, geometry.X))
    r = np.asarray(grid.centers, float)
    d1 = lambda f: np.asarray(grid.cell_derivative_fourth(f, parity=1), float)  # noqa: E731
    inv = X * X / a
    c = 0.5 * d1(a) / a - d1(b) / b + d1(X) / X - 2.0 / r
    n, h = grid.n, float(grid.dr)
    v = np.random.default_rng(20261205).standard_normal(n)
    ours = np.zeros(n - 1)
    for i, (first, w1s, w2s) in enumerate(cmc_gauge._lapse_operator_rows(n)):
        for k, (w1, w2) in enumerate(zip(w1s, w2s)):
            ours[i] += inv[i] * (w2 / (12.0 * h**2) - c[i] * w1 / (12.0 * h)) * v[first + k]
    g = copy.deepcopy(geometry)
    np.copyto(g.alpha, v)
    theirs = np.asarray(vac.geometry_terms(grid, g)["lap_alpha"], float)[:-1]
    assert float(np.max(np.abs(ours - theirs))) <= 1e-14 * float(np.max(np.abs(theirs)))


@pytest.mark.parametrize("power", [2, 4])
def test_centre_rows_exact_on_even_polynomials(power):
    h = 0.05
    r = (np.arange(8) + 0.5) * h
    f = r**power
    for i, (first, w1s, w2s) in enumerate(cmc_gauge._lapse_operator_rows(8)[:2]):
        d1 = sum(w * f[first + k] for k, w in enumerate(w1s)) / (12 * h)
        d2 = sum(w * f[first + k] for k, w in enumerate(w2s)) / (12 * h**2)
        exact = power * (power + 1) * r[i] ** (power - 2)
        assert abs(d2 + 2.0 / r[i] * d1 - exact) <= 1e-12 * abs(exact)
