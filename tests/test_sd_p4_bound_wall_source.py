"""Solver-free controls for the explicit P4 wall source factory."""
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from engine import lattice_wall as wall, production_kernel as native
from engine.sd_p4_zero_step import Stream, _prepare, prepare_bound_wall_source


def _fixture():
    grid = wall.lattice_wall_grid(24, 12.0, clock="i")
    zero = np.zeros(grid.n)
    q = SimpleNamespace(
        a=np.ones(grid.n), b=np.full(grid.n, 1.2), X=np.full(grid.n, 0.95),
        alpha=np.full(grid.n, 0.9), beta=zero.copy(), Aa=np.full(grid.n, 0.02),
        K=np.full(grid.n, 0.13), Lambda=np.full(grid.n, 0.03), B=zero.copy(),
    )
    fields = native.ScalarFields(*(zero.copy() for _ in range(4)),
                                  0.0001 * grid.centers**2, np.full(grid.n, 0.2))
    matter = native.V55MatterState(*(
        native.ConservedSpecies(zero.copy(), zero.copy(), zero.copy()) for _ in range(3)
    ))
    streams = (Stream(5, "D", "d", 0.01, 0.3, 0.0),
               Stream(8, "S", "free_s", 0.02, -0.4, 0.0))
    return wall.bind(grid, q), q, fields, matter, streams


def _read(token, grid, q, fields, matter):
    return token.stress(grid, q, fields, matter), token.scalar_charge(grid, q, fields, None)


@pytest.mark.parametrize("name", ("a", "b", "Aa", "Lambda"))
def test_equal_copy_requires_wall_rebind(name):
    g, q, f, m, streams = _fixture()
    old, rates = prepare_bound_wall_source(g, q, f, m, streams, enabled=True)
    expected_stress, expected_charge = _read(old, g, q, f, m)
    assert len(rates) == 2 and np.count_nonzero(expected_charge) == 2
    assert all(leg.matter_energy != 0 and leg.matter_momentum != 0 for leg in rates)
    original = getattr(q, name)
    setattr(q, name, original.copy())
    assert getattr(q, name).tobytes() == original.tobytes()
    assert getattr(g.tensor_fields, name) is original
    with pytest.raises(ValueError, match=f"stale tensor reference: {name}"):
        old.stress(g, q, f, m)
    with pytest.raises(ValueError, match=f"stale tensor reference: {name}"):
        old.scalar_charge(g, q, f, None)
    with pytest.raises(ValueError, match=f"stale tensor reference: {name}"):
        prepare_bound_wall_source(g, q, f, m, streams, enabled=True)

    rebound = wall.bind(g, q)
    fresh, fresh_rates = prepare_bound_wall_source(rebound, q, f, m, streams, enabled=True)
    with pytest.raises(ValueError, match="different frozen slice"):
        old.stress(rebound, q, f, m)
    assert fresh.grid is rebound and fresh_rates == rates
    stress, charge = _read(fresh, rebound, q, f, m)
    assert {k: a.tobytes() for k, a in stress.items()} == {
        k: a.tobytes() for k, a in expected_stress.items()
    }
    assert charge.tobytes() == expected_charge.tobytes()


def test_unbound_and_explicit_opt_in():
    g, q, f, m, streams = _fixture()
    unbound = replace(g, tensor_fields=None)
    # Historical private unbound fixture remains callable, but is not guarded.
    archived, faces, legs, blocked = _prepare(unbound, q, f, m, streams, (), -0.04)
    assert not faces and not blocked and len(legs) == 2 and not archived.guarded_wall
    with pytest.raises(ValueError, match="requires bound lattice-wall tensors"):
        prepare_bound_wall_source(unbound, q, f, m, streams, enabled=True)

    def should_not_iterate():
        raise AssertionError("disabled opt-in touched streams")
        yield
    for options in ({}, {"enabled": False}, {"enabled": 1}):
        with pytest.raises(ValueError, match="explicit P4 bound wall source opt-in"):
            prepare_bound_wall_source(None, None, None, None, should_not_iterate(), **options)


def test_rejects_lazy_streams_before_operand_work(monkeypatch):
    from engine import sd_p4_zero_step as source_module

    g, q, f, m, streams = _fixture()
    original = q.a
    observed = []

    def replace_during_iteration():
        observed.append("iterated")
        q.a = q.a.copy()
        yield from streams

    def operand_work(*args, **kwargs):
        raise AssertionError("operand work preceded concrete tuple validation")

    monkeypatch.setattr(source_module, "_prepare", operand_work)
    with pytest.raises(TypeError, match="concrete tuple"):
        prepare_bound_wall_source(g, q, f, m, replace_during_iteration(), enabled=True)
    assert observed == []
    assert q.a is original and g.tensor_fields.a is original


def test_rechecks_aliases_before_returning_source_and_legs(monkeypatch):
    from engine import sd_p4_zero_step as source_module

    g, q, f, m, streams = _fixture()
    original = q.a
    prepare = source_module._prepare
    staged = []

    def replace_after_mint(*args, **kwargs):
        result = prepare(*args, **kwargs)
        staged.append((result[0].guarded_wall, len(result[2])))
        q.a = q.a.copy()
        return result

    monkeypatch.setattr(source_module, "_prepare", replace_after_mint)
    with pytest.raises(ValueError, match="stale tensor reference: a"):
        prepare_bound_wall_source(g, q, f, m, streams, enabled=True)
    assert staged == [(True, 2)]
    assert g.tensor_fields.a is original and q.a is not original
    assert q.a.tobytes() == original.tobytes()
