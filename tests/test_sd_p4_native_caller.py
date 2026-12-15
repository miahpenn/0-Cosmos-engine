"""Native open-edge dispatch, on copies only. No evolution or particle movement."""
from dataclasses import replace
import math

import numpy as np
import pytest

from engine import production_kernel as prod
from engine.model_constants import BETA_DM, KAPPA
from engine.sd_p4_stage_source import NATIVE_FRAME, RosterEntry, prepare_stage
from engine.sd_p4_zero_step import _signature

from test_sd_p4_stage_source import _assert_bytes, _flat, _native, _roster


def state_from(sl):
    return prod.ProductionState(*sl, t=3., tau=2., e_folds=.4,
                                history=[{"keep": 17}], handoffs=["unchanged"])


def observe(kernel, state, roster):
    return kernel.observe_p4_no_step(
        state, roster, frame=NATIVE_FRAME, active_cells=state.grid.n-1, enabled=True,
    )


def test_real_native_boundary_lapse_and_endpoint_use_bound_roster(monkeypatch):
    state = state_from(_flat())
    kernel = prod.V55ProductionKernel()
    g, q, f, m = state.grid, state.geometry, state.scalars, state.matter
    original = _signature(g, q, f, m)
    count = 1e-4
    # Occupy the last permitted cell to distinguish a real stress-aware
    # boundary call from a legacy/empty call. No flux is requested.
    near = RosterEntry("near-open-edge", g.n-2, "D", count, 1.)
    seeds = (replace(_roster()[0], count=count), near)
    boundary_calls, lapse_calls, rhs_calls, geom_calls = [], [], [], []
    apply = kernel._apply_outer_light_boundary
    solve = kernel._solve_lapse_for_state
    scalar_and_fluid = kernel._rhs
    geometry = kernel._geometry_stage_terms

    def boundary(*args, p4_zero_step, **kw):
        token = p4_zero_step
        token._check(*args)
        boundary_calls.append(token)
        apply(*args, p4_zero_step=token, **kw)
        assert args[1].Aa[-1] != 0
        with pytest.raises(ValueError, match="different frozen slice"):
            token._check(*args)

    def lapse(grid, q_trial, f_trial, m_trial, em, *, p4_zero_step):
        p4_zero_step._check(grid, q_trial, f_trial, m_trial)
        assert q_trial.Aa[-1] != 0
        np.testing.assert_array_equal(q_trial.alpha, 1.0)
        lapse_calls.append(p4_zero_step)
        return solve(grid, q_trial, f_trial, m_trial, em, p4_zero_step=p4_zero_step)

    def rhs(trial, *, p4_zero_step):
        rhs_calls.append(p4_zero_step)
        return scalar_and_fluid(trial, p4_zero_step=p4_zero_step)

    def geom(*args, p4_zero_step):
        geom_calls.append(p4_zero_step)
        return geometry(*args, p4_zero_step=p4_zero_step)

    def forbidden(*args, **kw):
        pytest.fail("legacy dark recovery/coupling or evolution used by a P4 observation")

    species_rhs = prod.species_rhs
    def only_ordinary(metric, deriv, cons, species, **kw):
        assert species in (prod.Species.BARYON, prod.Species.RADIATION)
        return species_rhs(metric, deriv, cons, species, **kw)

    monkeypatch.setattr(kernel, "_apply_outer_light_boundary", boundary)
    monkeypatch.setattr(kernel, "_solve_lapse_for_state", lapse)
    monkeypatch.setattr(kernel, "_rhs", rhs)
    monkeypatch.setattr(kernel, "_geometry_stage_terms", geom)
    monkeypatch.setattr(kernel, "step", forbidden)
    monkeypatch.setattr(prod, "dm_density", forbidden)
    monkeypatch.setattr(prod._scalar_system, "dark_matter_coupling", forbidden)
    monkeypatch.setattr(prod, "species_rhs", only_ordinary)

    empty = observe(kernel, state, ())
    full = observe(kernel, state, iter(seeds))
    assert [len(z) for z in (boundary_calls,lapse_calls,rhs_calls,geom_calls)] == [2]*4
    assert rhs_calls[1] is geom_calls[1]
    assert boundary_calls[1] is not lapse_calls[1] and lapse_calls[1] is not rhs_calls[1]
    assert lapse_calls[1].geometry is not rhs_calls[1].geometry
    assert np.all(full["alpha"] > 0) and full["alpha"][-1] == 1
    assert np.any(full["alpha"] != 1) and np.any(full["alpha"] != empty["alpha"])

    i = g.n-2
    V = ((i+1)**3-i**3)*g.dr**3/3
    # In the flat, unit-lapse incoming light reconstruction the stress
    # increment at n-2 changes the written outer Aa by 2dr times this source.
    rho_delta = count*math.sqrt(3)/(KAPPA*V)
    j_delta = count/(KAPPA*V)
    delta_Aa = 2*g.dr*(8*math.pi*j_delta+(8*math.pi/3)*rho_delta)
    assert full["outer_Aa"]-empty["outer_Aa"] == pytest.approx(delta_Aa, rel=2e-9, abs=1e-13)
    assert full["stress"].rho[i]-empty["stress"].rho[i] == pytest.approx(rho_delta, rel=2e-9)
    assert full["stress"].j[i]-empty["stress"].j[i] == pytest.approx(j_delta, rel=2e-9)
    assert set(full["ordinary_matter_rhs"]) == {"baryons","radiation"}
    assert full["legacy_fluid_clock"] is None and full["roster"] == seeds
    assert all(np.isfinite(full[k]).all() for k in ("hamiltonian","momentum","alpha"))
    assert _signature(g, q, f, m) == original
    assert (state.t,state.tau,state.e_folds,state.history,state.handoffs) == (
        3.,2.,.4,[{"keep":17}],["unchanged"],
    )


def test_rebound_exchange_uses_new_alpha_exactly_once():
    state = state_from(_flat())
    g, f = state.grid, state.scalars
    i = 1
    f.phi[:] = (g.centers**2-9/16)/8
    count = 3e-4
    row = RosterEntry("gradient", i, "D", count, 1, 9/16)
    kernel = prod.V55ProductionKernel()
    result = observe(kernel, state, (row,))
    empty = observe(kernel, state, ())
    alpha = result["alpha"][i]
    assert abs(alpha-1.) > 1e-10
    (leg,) = result["exchange"]
    charge = count*BETA_DM      # m²/epsilon=1 in this cell.
    assert leg.matter_energy == pytest.approx(-alpha*charge/4, rel=2e-12)
    assert leg.matter_radial_momentum == pytest.approx(alpha*charge*3/16, rel=2e-12)
    assert leg.scalar_energy == -leg.matter_energy
    assert leg.scalar_radial_momentum == -leg.matter_radial_momentum
    # Compare scalar RHS on the same measured post-lapse slice, not to the
    # different gauge in the empty run. No legacy charge in either side.
    from engine.scalar_system import scalar_rhs_arrays
    trial_geom = state.geometry.copy()
    trial_geom.alpha[:] = result["alpha"]
    trial_geom.Aa[-1] = result["outer_Aa"]
    bare = scalar_rhs_arrays(g, trial_geom, f)
    V = 7/24
    assert (result["scalar_rhs"].Pi[i]-bare.Pi[i])*V == pytest.approx(alpha*charge, rel=2e-9)
    assert empty["exchange"] == ()


def test_no_step_refuses_other_geometry_and_writes_atomically(monkeypatch):
    state = state_from(_flat())
    g, q, f, m = state.grid, state.geometry, state.scalars, state.matter
    kernel = prod.V55ProductionKernel()
    seed = replace(_roster()[0], count=1e-4)
    start = _signature(g,q,f,m)
    with pytest.raises(ValueError, match="explicit opt-in"):
        kernel.observe_p4_no_step(state, (seed,), active_cells=g.n-1, frame=NATIVE_FRAME)
    assert _signature(g,q,f,m) == start
    with pytest.raises(ValueError, match="wall"):
        observe(kernel, state_from(_flat("lattice_wall")), (seed,))
    with pytest.raises(ValueError, match="unique global"):
        observe(kernel, state, (seed, seed))

    def wrong_boundary(grid, trial_geom, fields, matter, *, p4_zero_step):
        trial_geom.Aa[0] = .01
    monkeypatch.setattr(kernel, "_apply_outer_light_boundary", wrong_boundary)
    with pytest.raises(ValueError, match="interior Aa"):
        observe(kernel, state, (seed,))
    assert _signature(g,q,f,m) == start
    original = prepare_stage(g,q,f,m,(seed,),active_cells=g.n-1,frame=NATIVE_FRAME,enabled=True)
    new = q.copy()
    new.a[1] = 1.001
    with pytest.raises(ValueError, match="unowned field"):
        original._rebind_gauge_only(g,new,f,m,transition="cmc_alpha")
    new = q.copy()
    new.alpha[1] = -.01
    with pytest.raises(ValueError, match="positive"):
        original._rebind_gauge_only(g,new,f,m,transition="cmc_alpha")


def test_no_keyword_and_explicit_off_use_same_native_defaults():
    state = state_from(_native())
    kernel = prod.V55ProductionKernel()
    sl = state.grid, state.geometry, state.scalars, state.matter, None
    for fn, args in ((kernel._rhs, (state,)),
                     (kernel._geometry_stage_terms, sl),
                     (kernel._solve_lapse_for_state, sl)):
        a,b = fn(*args),fn(*args, p4_zero_step=None)
        if isinstance(a,tuple):
            for x,y in zip(a,b,strict=True):
                _assert_bytes(x,y)
        else:
            _assert_bytes(a,b)
