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
    assert max(abs(d["original"]["Aa_L2"][-2:] - ref)) > 600
    assert max(abs(d["r4"]["Aa_L2"][-2:] - ref)) < 1e-13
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
