"""Zero-time tests only. Run from the repository root."""
from dataclasses import replace

import numpy as np
import pytest

from .audit import CASES, GRIDS, manufacture, read
from .geometry import vacuum_rows


@pytest.mark.parametrize("bounded", [False, True])
@pytest.mark.parametrize("case", CASES)
def test_footprint(bounded, case):
    for n in GRIDS:
        data = read(n, bounded, case)
        for key, old in data["original"].items():
            unchanged = slice(None, -2 if bounded else None)
            assert old[unchanged].tobytes() == data["r3"][key][unchanged].tobytes()
        for key, old in data["r3"].items():
            assert old[-2:].tobytes() == data["r4"][key][-2:].tobytes()


def test_wall_and_negative_control():
    d = read(192, True, "flat")
    ref = d["adapter"]["Aa_L2"][-2:]
    regular = d["r4"]["Aa_L2"][-2:]
    np.testing.assert_allclose(d["original"]["Aa_L2"][-2:], regular, rtol=0, atol=1e-13)
    np.testing.assert_allclose(regular, ref, rtol=0, atol=1e-13)

    # Rebuild the historical zero-wall R ghosts without asking the live
    # engine for its (now repaired) curvature. For this flat, constant-
    # lapse slice the Hessian and connection terms vanish and A is constant.
    _, flat_grid, flat, _, _ = manufacture(192, True, "flat")
    radius = flat_grid.centers * np.sqrt(flat.b) / flat.X
    A = flat.a[-2:] / flat.X[-2:]**2
    h = flat_grid.dr
    u = np.r_[radius[-4:], flat_grid._wall_ghosts(radius, 2, wall_value=0.)]
    dR = (u[:-4] - 8*u[1:-3] + 8*u[3:-1] - u[4:]) / (12*h)
    ddR = (-u[:-4] + 16*u[1:-3] - 30*u[2:-2] + 16*u[3:-1] - u[4:]) / (12*h*h)
    R = radius[-2:]
    radial = ddR / A
    rr = -2 * radial / R
    theta = (1 - (dR / np.sqrt(A))**2 - R * radial) / R**2
    legacy = flat.alpha[-2:] * (rr - (rr + 2*theta)/3)
    assert max(abs(legacy - ref)) > 600
    _, grid, state, origin, _ = manufacture(48, True, "tensor")
    with pytest.raises(ValueError, match="binding"):
        vacuum_rows(grid, state.copy(), origin=origin, regular=True)


def test_cone_refusal():
    _, grid, state, origin, _ = manufacture(48, False, "negative")
    assert state.a[0] != state.b[0]
    vacuum_rows(grid, state, origin=origin, regular=True)
    state.a[:] += .01
    with pytest.raises(ValueError, match="origin"):
        vacuum_rows(grid, state, origin=replace(origin, a=origin.a+.01), regular=True)


@pytest.mark.parametrize("case", ["gauge", "negative", "positive",
                                  "mapped_negative", "mapped_positive"])
@pytest.mark.parametrize("bounded", [True, False])
def test_regular_curvature(case, bounded):
    errors = []
    for n in GRIDS:
        d = read(n, bounded, case)
        q, k = d["r4"], d["k"]
        # Constant curvature is a local oracle. It violates the outer W1 data.
        err = max(abs(q["R"][:-2] - 6*k))
        errors.append(err)
        np.testing.assert_allclose(q["M"], 0., atol=1e-12)
        if k <= 0:
            np.testing.assert_allclose(q["H"][:-2], q["R"][:-2]-6*k, atol=1e-14)
        else:
            np.testing.assert_allclose(q["H"][:-2], 6*k, atol=err, rtol=0)
        if n == 192:
            assert err < 1e-9
            for name in ("Rrr", "Rtheta_metric"):
                assert max(abs(q[name][:-2]-2*k)) < 1e-9
    assert np.all(np.array(errors[:-1]) > 10*np.array(errors[1:]))


def tensor_oracle(r):
    """Analytic warped-metric curvature from log derivatives, no grid stencils."""
    x = r / 12
    B = 1-.01*x**2*(1-5*x**2/7)
    B1 = -.01*(2*x-20*x**3/7)/12
    B2 = -.01*(2-60*x**2/7)/144
    X = 1+.01*np.cos(np.pi*x)
    X1 = -.01*np.pi*np.sin(np.pi*x)/12
    X2 = -.01*np.pi**2*np.cos(np.pi*x)/144
    R = r*B**(1/3)/X
    A = B**(-4/3)/X**2
    u = 1/r+B1/(3*B)-X1/X
    du = -1/r**2+(B2/B-(B1/B)**2)/3-X2/X+(X1/X)**2
    v = -2*B1/(3*B)-X1/X
    return 2*(1/R**2-u**2/A)-4*(u**2+du-v*u)/A


def test_wall_compatible_tensor():
    errors = []
    for n in GRIDS:
        d = read(n, True, "tensor")
        error = abs(d["r4"]["R"] - tensor_oracle(d["r"]))
        errors.append([max(error[:2]), max(error[2:-2]), max(error[-2:])])
    print("Tensor scalar errors (centre, interior, wall)", errors)
    assert np.all(np.diff(errors, axis=0) < 0)


@pytest.mark.parametrize("bounded", [False, True])
def test_lapse_response(bounded):
    # Flat constant X, analytic nonuniform lapse with zero face slope.
    errors = []
    for n in GRIDS:
        d = read(n, bounded, "lapse")
        r, q = d["r"], d["r4"]
        w = np.pi/12
        first = -.01*w*np.sin(w*r)
        second = -.01*w*w*np.cos(w*r)
        k = -(31/32)**2*(second + 2*first/r)
        aa = -2/3*(31/32)**2*(second - first/r)
        errors.append([max(abs(q["K_L2"] - k)), max(abs(q["Aa_L2"] - aa))])
    assert np.all(np.diff(errors, axis=0) < 0)


@pytest.mark.parametrize("field", ["a", "b", "Aa"])
def test_scalar_wall_dispatch(field):
    _, g, q, origin, _ = manufacture(48, True, "tensor")
    if field == "Aa":
        q.Aa[:] = (g.centers/12)**2 * .01
    q.alpha[:] = getattr(q, field)
    q.K[:] = q.alpha
    assert not np.shares_memory(q.alpha, getattr(q, field))
    # Build W1 independently from the scalar quartic ghost values.
    h = g.dr
    f = np.r_[q.alpha[-4:], g._wall_ghosts(q.alpha, 2)]
    d = (f[:-4]-8*f[1:-3]+8*f[3:-1]-f[4:])/(12*h)
    dd = (-f[:-4]+16*f[1:-3]-30*f[2:-2]+16*f[3:-1]-f[4:])/(12*h*h)
    assert max(abs(d - g.cell_derivative_fourth(q.alpha, parity=1)[-2:])) > 1e-9
    # Compare the two scalar-bearing rates against a second state whose
    # lapse and trace are scaled away from the ambiguous tensor values.
    scaled = q.copy()
    scaled.alpha *= 2
    scaled.K *= 2
    from engine.lattice_wall import bind
    for regular in (False, True):
        got = vacuum_rows(g, q, origin=origin, regular=regular)
        other = vacuum_rows(bind(g, scaled), scaled, origin=origin, regular=regular)
        for key in ("K_L2", "Aa_L2"):
            np.testing.assert_allclose(2*got[key], other[key], atol=1e-13, rtol=0)
        np.testing.assert_allclose((got["M"]-other["M"])[-2:], 2*d/3, atol=1e-13)
        # Independently reconstruct the two scalar derivatives from W1.
        from .wall_metric import wall_rows
        A = q.a / q.X**2
        dA = g.cell_derivative_fourth(A, parity=1)
        wall_rows(g, q, dA, np.zeros_like(A), np.zeros_like(A))
        radius = g.centers*np.sqrt(q.b)/q.X
        lap = ((dd - 0.5*dA[-2:]*d/A[-2:]) / A[-2:]
               + 2*got["radius_prime"][-2:]*d/(A[-2:]*radius[-2:]))
        np.testing.assert_allclose(got["K_L2"][-2:], -lap, atol=1e-13, rtol=0)


def test_scalar_reference():
    for case in CASES:
        d = read(192, True, case)
        for i, row in enumerate(d["centre_decimal"]):
            assert abs(float(row["binary64_minus_reference"])) < 1e-11
            assert abs(float(row["total"])-d["r4"]["R"][i]) < 1e-11


def test_nonconstant_scalar_wall_footprint():
    _, g, q, origin, _ = manufacture(96, True, "lapse")
    q.K[:] = .02*np.cos(np.pi*g.centers/12)
    from engine import native_geometry as native
    ctrl = native.native_bssn_constraints(g, q)
    raw = native.native_primary_l2_rhs(g, q)
    got = vacuum_rows(g, q, origin=origin, regular=False)
    for key in ("Aa", "K"):
        assert got[key+"_L2"][:-2].tobytes() == raw[key][:-2].tobytes()
    assert got["M"].tobytes() == ctrl["M"].tobytes()
    np.testing.assert_allclose(got["M"], .02*np.pi/18*np.sin(np.pi*g.centers/12),
                               atol=2e-10, rtol=0)
