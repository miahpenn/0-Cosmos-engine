"""P4 frozen source at the native stress and CMC consumers; no evolution."""
import math

import numpy as np
import pytest

from engine import cmc_gauge, stress_energy, v55_pirk_adapter
from engine.model_constants import KAPPA
from engine.sd_p4_zero_step import _signature

from test_sd_p4_stage_source import _assert_bytes, _flat, _native, _prepare, _roster


def _delta_kdot(grid):
    # CMC keeps midpoint volume weights on the whole grid. Ratios w_i/V_i
    # differ from one because the source uses exact shell volumes.
    numerator = (81/5)*(3/4) + 9*(27/28)
    return (4*math.pi/KAPPA)*numerator/sum(float(r)**2*grid.dr for r in grid.centers)


def test_canonical_stress_and_kdot_from_one_roster():
    sl = _flat()
    start = _signature(*sl)
    token = _prepare(sl, _roster())._source
    empty = _prepare(sl)._source
    lhs = stress_energy.assemble_total_stress_energy(*sl, p4_zero_step=token)
    rhs = stress_energy.assemble_total_stress_energy(*sl, p4_zero_step=empty)
    assert lhs.finite() and rhs.finite()
    for name, truth in dict(rho=(23/2, 6), pr=(47/10, 3/2),
                            pt=(0, 3/4), j=(2*math.sqrt(2)-9/2, 3)).items():
        diff = getattr(lhs, name)-getattr(rhs, name)
        np.testing.assert_allclose(diff[:2]*np.array([1/24, 7/24])*KAPPA, truth,
                                   rtol=5e-13, atol=5e-13)
        np.testing.assert_array_equal(diff[2:], 0.0)
        for prefix in ("scalar", "fluid", "electromagnetic"):
            key = f"{prefix}_{name}"
            _assert_bytes(getattr(lhs, key), getattr(rhs, key))
    actual = (cmc_gauge.target_kdot(*sl, p4_zero_step=token)
              - cmc_gauge.target_kdot(*sl, p4_zero_step=empty))
    assert actual == pytest.approx(_delta_kdot(sl[0]), rel=1e-12)
    assert _signature(*sl) == start


def test_lapse_operator_and_rhs_see_same_source(monkeypatch):
    sl = _flat()
    start = _signature(*sl)
    token = _prepare(sl, _roster())._source
    empty = _prepare(sl)._source
    matrices, seen_q, seen_k = [], [], []
    actual_q = cmc_gauge.total_matter_projection
    actual_k = v55_pirk_adapter.primary_l3_with_matter

    def read_q(*a, **kw):
        seen_q.append(kw["p4_zero_step"])
        return actual_q(*a, **kw)

    def read_k(*a, **kw):
        seen_k.append(kw["p4_zero_step"])
        return actual_k(*a, **kw)

    def read_banded(shape, band, rhs, *, check_finite):
        assert shape == (1, 1) and check_finite is False
        matrices.append((band.copy(), rhs.copy()))
        return np.ones_like(rhs)  # Exercise the actual assembly, not a gauge update.

    monkeypatch.setattr(cmc_gauge, "total_matter_projection", read_q)
    monkeypatch.setattr(v55_pirk_adapter, "primary_l3_with_matter", read_k)
    monkeypatch.setattr(cmc_gauge, "solve_banded", read_banded)
    _, k0 = cmc_gauge.solve_cmc_lapse(*sl, p4_zero_step=empty)
    _, k1 = cmc_gauge.solve_cmc_lapse(*sl, p4_zero_step=token)
    assert len(seen_q) == len(seen_k) == 2
    assert seen_q[0] is seen_k[0] is empty
    assert seen_q[1] is seen_k[1] is token
    (a0, b0), (a1, b1) = matrices
    delta = a1-a0
    q_diff = (4*math.pi/KAPPA)*np.array([(81/5)/(1/24), 9/(7/24)])
    np.testing.assert_allclose(delta[1, :2], -q_diff, rtol=5e-13)
    np.testing.assert_array_equal(delta[1, 2:], 0.0)
    np.testing.assert_array_equal(delta[[0, 2]], 0.0)
    dk = _delta_kdot(sl[0])
    assert k1-k0 == pytest.approx(dk, rel=1e-12)
    np.testing.assert_allclose(b1[:-1]-b0[:-1], -dk, rtol=1e-12)
    assert b1[-1] == b0[-1] == 1
    assert _signature(*sl) == start


@pytest.mark.parametrize("consumer", (stress_energy.assemble_total_stress_energy,
                                      cmc_gauge.target_kdot, cmc_gauge.solve_cmc_lapse))
def test_refusal_and_explicit_off_byte_parity(consumer):
    sl = _flat()
    token = _prepare(sl, _roster())._source
    with pytest.raises(ValueError, match="EM combination"):
        consumer(*sl, p4_zero_step=token, electromagnetic_projection={})
    sl[1].alpha[1] = 1.01
    with pytest.raises(ValueError, match="different frozen slice"):
        consumer(*sl, p4_zero_step=token)

    legacy = _native()
    implicit = consumer(*legacy)
    explicit = consumer(*legacy, p4_zero_step=None)
    if isinstance(implicit, tuple):
        for a, b in zip(implicit, explicit):
            _assert_bytes(a, b)
    else:
        _assert_bytes(implicit, explicit)
