import inspect
from fractions import Fraction as F
from types import SimpleNamespace as NS

import numpy as np
import pytest

from engine import lattice_wall as law
from engine import v55_pirk_adapter as adapter
from engine import worldtube as wt
from engine.production_kernel import V55ProductionKernel

@pytest.mark.parametrize("n", (8,16,320))
def test_flat_worldtube_outer_and_penultimate_rows(n):
    grid=law.lattice_wall_grid(n,1.,clock="i")
    geom=adapter.vendor_modules()[1].flat_state(grid)
    bound=law.bind(grid,geom)
    prior=bound.cell_derivative_fourth(grid.centers,parity=-1)
    np.testing.assert_allclose(prior[-2:],[float(1+F(32*n,105)),float(1-F(32*n,35))],
                               rtol=8e-15,atol=5e-13)
    np.testing.assert_allclose(wt.areal_radius_derivative(grid,geom),1.,rtol=0,atol=2e-13)
    np.testing.assert_allclose(wt.invariant_chi(bound,geom),1.,rtol=0,atol=4e-13)
    np.testing.assert_allclose(wt.misner_sharp(grid,geom),0.,rtol=0,atol=3e-13)
    assert wt.summarize(bound,geom).coordinate_r==grid.centers[-1]

def test_equal_nonconstant_metric_samples_keep_distinct_field_roles(monkeypatch):
    grid=law.lattice_wall_grid(8,1.,clock="i")
    row=1.+grid.centers**2/16
    # This deliberate role collision exercises dispatch, not a physical state.
    g=NS(a=row,b=row.copy(),X=row.copy())
    calls=[]
    old=law._WallOperators._wall_ghosts
    def record(self,values,*args,**kwargs):
        calls.append(np.array(values,copy=True))
        return old(self,values,*args,**kwargs)
    monkeypatch.setattr(law._WallOperators,"_wall_ghosts",record)
    r=grid.centers*np.sqrt(g.b)/g.X
    prior=grid.cell_derivative_fourth(r,parity=-1)
    got=wt.areal_radius_derivative(grid,g)
    assert got[:-2].tobytes()==prior[:-2].tobytes()
    assert len(calls)==3
    rc=grid.r_max-(np.arange(grid.n)[::-1]+.5)*grid.dr
    assert calls[1].tobytes()==(rc**3*(1-g.b**1.5)).tobytes()
    assert calls[2].tobytes()==g.X.tobytes()
    assert min(got[-2:])>0

def test_ordinary_production_uses_shared_helper_without_executing_diagnostics():
    # Wrapper delegation and static core check only: no wall solve, initialization, or full diagnostics.
    from unittest.mock import Mock
    kernel, state = Mock(), object()
    for profiles in (False, True):
        kernel.reset_mock()
        result = V55ProductionKernel.diagnostics(kernel, state, profiles=profiles)
        kernel._diagnostics_core.assert_called_once_with(state, profiles=profiles)
        assert result is kernel._diagnostics_core.return_value
    src=inspect.getsource(V55ProductionKernel._diagnostics_core)
    assert "Rr = areal_radius_derivative(grid, geom)" in src
    assert V55ProductionKernel._diagnostics_core.__globals__["areal_radius_derivative"] is wt.areal_radius_derivative
