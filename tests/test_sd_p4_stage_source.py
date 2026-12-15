"""Manufactured no-step witnesses through the existing three P4 consumers."""
from dataclasses import fields as dc_fields, is_dataclass, replace
from math import sqrt
from types import SimpleNamespace

import numpy as np
import pytest

from engine import v55_matter, v55_pirk_adapter
from engine.model_constants import KAPPA
from engine.production_kernel import V55ProductionKernel
from engine.scalar_system import scalar_rhs_arrays
from engine.sd_p4_stage_source import NATIVE_FRAME, RosterEntry, prepare_stage
from engine.sd_p4_zero_step import _signature

BETA = -0.04
N_ACTIVE = 23


def _native(edge="open_edge"):
    state = V55ProductionKernel().initialize(
        resolution=24, r_max=12.0, include_radiation=True, outer_edge=edge,
    )
    return state.grid, state.geometry.copy(), state.scalars.copy(), state.matter.copy()


def _flat(edge="open_edge"):
    g, q, f, m = _native(edge)
    for key in ("a", "b", "X", "alpha"):
        getattr(q, key)[:] = 1.0
    for key in ("beta", "Aa", "K", "Lambda", "B"):
        getattr(q, key)[:] = 0.0
    for key in ("S", "PS", "D", "PD", "phi"):
        getattr(f, key)[:] = 0.0
    f.Pi[:] = 0.25
    for key in ("rest", "energy_t", "momentum_r"):
        getattr(m.dark_matter, key)[:] = 0.0
    return g, q, f, m


def _roster():
    return (
        RosterEntry("d/inner", 0, "D", 2, sqrt(2)),
        RosterEntry("s/inner", 0, "free_S", 3, -1.5),
        RosterEntry("d/next", 1, "D", 3, 1, 9/16),
    )


def _prepare(sl, roster=(), **kwargs):
    options = dict(frame=NATIVE_FRAME, active_cells=N_ACTIVE, enabled=True, beta=BETA)
    options.update(kwargs)
    return prepare_stage(*sl, roster, **options)


def _assert_bytes(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            _assert_bytes(a[k], b[k])
    elif is_dataclass(a):
        assert type(a) is type(b)
        for f in dc_fields(a):
            _assert_bytes(getattr(a, f.name), getattr(b, f.name))
    else:
        x, y = np.asarray(a), np.asarray(b)
        assert (x.shape, x.dtype, x.tobytes()) == (y.shape, y.dtype, y.tobytes())


def test_exact_shell_measure_and_one_source_for_three_consumers():
    sl = _flat()
    g, q, f, m = sl
    initial = _signature(*sl)
    packets = _roster()
    stage = _prepare(sl, reversed(packets))
    empty = _prepare(sl)
    assert stage.volumes[:2] == pytest.approx((1/24, 7/24), rel=0, abs=1e-16)
    assert stage.volumes[0] / (g.centers[0]**2 * 0.5) == pytest.approx(4/3)
    assert stage.roster == tuple(sorted(packets, key=lambda p: (p.cell, p.packet_id)))
    assert empty.centre_densitized_exchange == empty.shell_exchange == ()
    observed, phi, geom = stage.observe(*sl)
    ref, ref_phi, ref_geom = empty.observe(*sl)
    volumes = np.asarray(stage.volumes[:2])
    targets = dict(rho=(23/2, 6), j=(2*sqrt(2)-9/2, 3),
                   pr=(47/10, 3/2), pt=(0, 3/4))
    for k, values in targets.items():
        delta = observed[k] - ref[k]
        np.testing.assert_allclose(delta[:2] * KAPPA * volumes, values,
                                   rtol=5e-13, atol=5e-13)
        np.testing.assert_array_equal(delta[2:], 0.0)
    charge = stage.charge_density(g, q, f)
    np.testing.assert_allclose(charge[:2]*volumes, (28*BETA/5, 3*BETA), rtol=1e-13)
    np.testing.assert_array_equal(charge[2:], 0)
    np.testing.assert_allclose(phi.Pi-ref_phi.Pi, charge, rtol=1e-12, atol=1e-13)
    for k in ("S", "PS", "D", "PD", "phi"):
        np.testing.assert_array_equal(getattr(phi, k), getattr(ref_phi, k))
    e, p_r, p_t = (np.asarray(targets[k]) for k in ("rho", "pr", "pt"))
    # Spell the increments out in physical (pre-KAPPA) source units.
    for name, values in (("K", (e+p_r+2*p_t)/2), ("Aa", -2*(p_r-p_t)/3)):
        diff = geom["primary_l3"][name]-ref_geom["primary_l3"][name]
        np.testing.assert_allclose(diff[:2]*volumes, values, rtol=1e-12, atol=1e-13)
        np.testing.assert_array_equal(diff[2:], 0)
    diff = geom["lambda_l3"]-ref_geom["lambda_l3"]
    np.testing.assert_allclose(diff[:2]*volumes, -2*np.asarray(targets["j"]),
                               rtol=1e-12, atol=1e-13)
    np.testing.assert_array_equal(diff[2:], 0)
    np.testing.assert_array_equal(g.centers[:2], (.25, .75))
    for i, c in enumerate((28*BETA/5, 3*BETA)):
        legs = [x for x in stage.shell_exchange if x.cell == i]
        assert sum(x.matter_energy for x in legs) == pytest.approx(-c/4)
        assert all(x.scalar_energy == -x.matter_energy and
                   x.matter_radial_momentum == x.scalar_radial_momentum == 0 for x in legs)
    assert _signature(*sl) == initial


def test_one_projection_call_uses_no_faces_and_one_source(monkeypatch):
    from engine import scalar_system, sd_p4_stage_source as adapter

    sl = _flat()
    original = adapter._prepare
    seen = []
    def capture(*args, **kwargs):
        assert kwargs["faces"] == () and kwargs["centre_open"] is True
        streams = args[4]
        assert len(streams) == 3
        actual = {(s.cell, s.stream_id): s.number for s in streams}
        for p in _roster():
            v = (1/24, 7/24)[p.cell]
            assert actual[p.cell, p.packet_id] == pytest.approx(p.count/v)
        result = original(*args, **kwargs)
        seen.append(result[0])
        return result
    monkeypatch.setattr(adapter, "_prepare", capture)
    found = []
    def read(fn):
        def wrapped(*a, **kw):
            found.append(kw["p4_zero_step"])
            return fn(*a, **kw)
        return wrapped
    monkeypatch.setattr(v55_matter, "total_matter_projection", read(v55_matter.total_matter_projection))
    monkeypatch.setattr(scalar_system, "scalar_rhs_arrays", read(scalar_system.scalar_rhs_arrays))
    monkeypatch.setattr(v55_pirk_adapter, "geometry_stage_terms", read(v55_pirk_adapter.geometry_stage_terms))
    stage = _prepare(sl, _roster())
    stage.observe(*sl)
    assert len(seen) == 1 and len(found) >= 3 and all(s is seen[0] for s in found)


def test_nonzero_gradient_sign_and_exact_volume_not_midpoint_measure():
    sl = _flat()
    g, q, f, m = sl
    r = np.asarray(g.centers)
    f.phi[:] = (r*r-9/16)/8
    i = 1
    assert f.phi[i] == 0
    derivative = g.cell_derivative_fourth(f.phi, parity=1)
    assert derivative[i] == pytest.approx(3/16, rel=1e-13, abs=1e-14)
    stage = _prepare(sl, (_roster()[2],))
    empty = _prepare(sl)
    _, phi, _ = stage.observe(*sl)
    _, ref_phi, _ = empty.observe(*sl)
    assert (phi.Pi[i]-ref_phi.Pi[i])*stage.volumes[i] == pytest.approx(3*BETA)
    (raw,) = stage.centre_densitized_exchange
    (extensive,) = stage.shell_exchange
    assert raw.matter_energy == pytest.approx((-3*BETA/4) * r[i]**2 / (7/24))
    assert raw.matter_momentum == pytest.approx((9*BETA/16) * r[i]**2 / (7/24))
    assert extensive.matter_energy == pytest.approx(-3*BETA/4)
    assert extensive.matter_radial_momentum == pytest.approx(9*BETA/16)
    assert extensive.scalar_energy == -extensive.matter_energy
    assert extensive.scalar_radial_momentum == -extensive.matter_radial_momentum


def test_refusal_is_atomic_and_old_source_cannot_follow_new_slice():
    sl = _flat()
    g, q, f, m = sl
    row = _roster()[0]
    initial = _signature(*sl)
    good = _prepare(sl, (row,))
    for roster, settings, match in (
        ((row, replace(row, cell=1)), {}, "unique global"),
        ((replace(row, owner="EXTERNAL"),), {}, "resolved ownership"),
        ((SimpleNamespace(receiver="EXTERNAL", packet_id="old"),), {}, "resolved ownership"),
        ((replace(row, cell=N_ACTIVE),), {}, "active cells"),
        ((replace(row, species="held_S"),), {}, "already-free"),
        ((replace(row, count=0),), {}, "positive count"),
        ((row,), {"frame": "flat-common-normal-v1"}, "native radial frame"),
        ((row,), {"enabled": False}, "explicit opt-in"),
        ((row,), {"electromagnetic_projection": {}}, "does not admit EM"),
    ):
        with pytest.raises(ValueError, match=match):
            _prepare(sl, roster, **settings)
        assert _signature(*sl) == initial
    with pytest.raises(ValueError, match="legacy scalar charge overlap"):
        good.charge_density(g, q, f, rho_dm=np.ones_like(f.Pi))
    with pytest.raises(ValueError, match="different frozen slice"):
        good.observe(g, q.copy(), f, m)
    q.alpha[1] = 1.01
    with pytest.raises(ValueError, match="different frozen slice"):
        good.observe(*sl)
    with pytest.raises(ValueError, match="flat frozen"):
        _prepare(sl, (row,))
    q.alpha[1] = 1.0
    good.observe(*sl)
    m.dark_matter.rest[1] = 1
    with pytest.raises(ValueError, match="overlapping legacy"):
        _prepare(sl, (row,))
    with pytest.raises(ValueError, match="lattice wall"):
        _prepare(_flat("lattice_wall"), (row,))


def test_flag_off_byte_parity_on_valid_legacy_slice():
    sl = _native()
    g, q, f, m = sl
    assert np.any(m.dark_matter.rest > 0)
    _assert_bytes(v55_matter.total_matter_projection(*sl),
                  v55_matter.total_matter_projection(*sl, p4_zero_step=None))
    _assert_bytes(scalar_rhs_arrays(g, q, f), scalar_rhs_arrays(g, q, f, p4_zero_step=None))
    _assert_bytes(v55_pirk_adapter.geometry_stage_terms(*sl),
                  v55_pirk_adapter.geometry_stage_terms(*sl, p4_zero_step=None))
