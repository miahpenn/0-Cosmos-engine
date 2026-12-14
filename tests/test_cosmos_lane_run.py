"""Static comparisons and synthetic solver control flow; no physical integration."""

from dataclasses import replace
from math import exp, log, nextafter

import numpy as np
import pytest

from engine import cosmos, cosmos_lane_run as lane, sd_held_node, sd_populations as sd


P = cosmos.CosmosParams()
J0 = 90.42731203321492
SPEC = sd.SolverSpec(1e-11,1e-18,.125)
Y = cosmos.state_vector(cosmos.construct_present_day(P),P)
NODE = cosmos.potential_node(P)
NODE_U = exp(-2*P.beta_D*NODE)


def active():
    return sd.Adapter(P,True,SPEC,"node")


def test_engine_table_recovers_old_bits_and_node_target():
    for u in (.98,1.,1.02):
        for j in (90.38,J0,90.43):
            lhs = np.asarray(sd_held_node.family(j,u),dtype="<f8").tobytes()
            rhs = np.asarray(sd.family(j,u),dtype="<f8").tobytes()
            assert lhs == rhs
    assert NODE_U < sd_held_node.US[-1]
    assert sd_held_node.family(J0,exp(.08*2.00968)) == pytest.approx(
        (191.39029221577238,2.0122502340458492,62.59590120020548,0.0013276750741999554),rel=2e-13)
    with pytest.raises(sd.CoverageStop) as e:
        sd_held_node.family(nextafter(90.43,100.),nextafter(1.18,2.))
    assert [row[0] for row in e.value.bounds] == ["u","J"]
    B,_=sd_held_node._polynomial(J0)
    lo,mid,hi=(np.asarray(sd.family(J0,u)[:2]) for u in (.98,1.,1.02))
    old_jet=(hi,50*(0.5*lo-2*mid+1.5*hi),2500*(lo-2*mid+hi))
    for k,want in enumerate(old_jet):
        np.testing.assert_allclose(B(1.02,nu=k),want,atol=2e-8,rtol=0)
    for u in sd_held_node.US[1:-1]:
        for k in (0,1,2):
            left,right=(B(nextafter(u,x),nu=k) for x in (0.,2.))
            np.testing.assert_allclose(left,right,atol=2e-8,rtol=0)


def test_static_start_a3_and_version_bound_restart():
    a = active()
    zero, state = lane.initial_snapshot(P,Y,adapter=a,held_share=0.)
    ld = cosmos.cosmos_rhs(Y,P)
    legacy = (ld[0],ld[1],ld[2],ld[3],ld[5],ld[6],ld[7])
    np.testing.assert_allclose(zero.stage.rhs,legacy,atol=1e-18,rtol=1e-10)
    for share in (.5,1.):
        x,bins = lane.initial_snapshot(P,Y,adapter=a,held_share=share,J=J0)
        assert x.stage.rho == pytest.approx(zero.stage.rho,abs=1e-18,rel=0)
        assert bins.held[0].J==J0
        resumed,ll = lane.initial_snapshot(P,None,adapter=a,restart=x.checkpoint)
        assert x==resumed and bins==ll
        with pytest.raises(sd.PopulationError,match="binding mismatch"):
            replace(a,family_version="join1").decode(x.checkpoint)
        with pytest.raises(sd.PopulationError,match="encoder binding mismatch"):
            replace(a,family_version="join1").encode(a.decode(x.checkpoint))
    with pytest.raises(sd.PopulationError,match="does not accept active"):
        lane.initial_snapshot(P,Y,held_share=.5,J=J0)


def _solver_factory(*, stage=None, over_node=False):
    """Supply manufactured trial backgrounds, never call SciPy."""
    class FakeSolver:
        def __init__(self,rhs,time,y,end,**opts):
            self.fun,self.t,self.y,self.end=rhs,time,np.asarray(y),end
            self.old_t,self.old_y=time,self.y
            self.status="running"
            self.kwargs=opts
            rhs(time,self.y)  # on the exact starting state
            if stage=="startup":
                self.bad(time+.01)

        def bad(self,t):
            y=self.y.copy()
            y[2]=log(1.181)/(-2*P.beta_D)
            self.fun(t,y)

        def step(self):
            self.old_t,self.old_y=self.t,self.y.copy()
            self.t=min(self.end,self.t+0.1)
            if stage=="step":
                self.bad(self.t+.01)
            self.y=self.old_y.copy()
            self.y[0]+=0.1
            self.y[2]=NODE+0.02 if over_node else self.y[2]+0.01
            if stage=="endpoint":
                self.y[2]=log(1.181)/(-2*P.beta_D)
            self.status="finished" if self.t==self.end else "running"

        def dense_output(self):
            if stage=="dense":
                self.bad((self.t+self.old_t)/2)
            def dense(t):
                if t==self.t:
                    x=self.y.copy()
                else:
                    x=self.old_y+(self.y-self.old_y)*((t-self.old_t)/(self.t-self.old_t))
                if stage=="sample" and self.old_t+.06<t<self.t:
                    x[2]=log(1.181)/(-2*P.beta_D)
                return x
            return dense
    return FakeSolver


@pytest.mark.parametrize("phase",["startup","step","endpoint","dense","sample"])
def test_refused_trial_preserves_external_snapshot_and_discards_staged_samples(monkeypatch,phase):
    monkeypatch.setattr(lane,"DOP853",_solver_factory(stage=phase))
    a = active()
    start,_ = lane.initial_snapshot(P,Y,adapter=a,held_share=.5,J=J0)
    got = lane.run(P,Y,.1,SPEC,adapter=a,held_share=.5,J=J0,sample_t=(.0,.025,.075))
    assert got.reason=="coverage"
    assert got.refusal.phase==("station" if phase=="sample" else phase)
    assert got.refusal.u > 1.18 and got.refusal.J==J0
    assert got.accepted==start and got.samples==(start,)
    assert a.decode(got.accepted.checkpoint).steps==0


def test_node_event_and_restart_remain_bounded_without_live_integration(monkeypatch):
    monkeypatch.setattr(lane,"DOP853",_solver_factory(over_node=True))
    a = active()
    result = lane.run(P,Y,.1,SPEC,adapter=a,held_share=.5,J=J0,sample_t=(0,.02,.1))
    assert result.reason=="node"
    assert result.accepted.background[2]==pytest.approx(NODE,abs=1e-12)
    assert result.accepted.u==pytest.approx(NODE_U,abs=1e-12)
    assert result.accepted.time < .1 and len(result.samples)==2
    assert result.accepted.stage.sectors==a.evaluate(a.decode(result.accepted.checkpoint).state).sectors

    monkeypatch.setattr(lane,"DOP853",_solver_factory())
    result = lane.run(P,Y,.1,SPEC,adapter=a,held_share=.5,J=J0,sample_a=(Y[0],Y[0]+.05))
    assert len(result.samples)==2 and result.samples[-1].background[0]==pytest.approx(Y[0]+.05)
    resumed = lane.run(P,None,.2,SPEC,adapter=a,restart=result.accepted.checkpoint)
    assert resumed.accepted.steps==2 and resumed.accepted.background[0]==pytest.approx(Y[0]+.2)
    assert a.decode(resumed.accepted.checkpoint).state.held==a.decode(result.accepted.checkpoint).state.held


def test_legacy_path_calls_exact_rhs_without_active_registration(monkeypatch):
    expected=cosmos.cosmos_rhs(Y,P)
    seen=[]
    def capture(time_rhs,start,y,t_end,**opts):
        assert opts==SPEC.options()
        seen.append(time_rhs(start,y))
        return _solver_factory()(time_rhs,start,y,t_end,**opts)
    monkeypatch.setattr(lane,"DOP853",capture)
    got=lane.run(P,Y,.1,SPEC,sample_t=(0.,.025,.1))
    assert seen==[expected]
    assert got.reason=="time" and len(got.samples)==3 and got.accepted.checkpoint is None


def test_power_column_does_not_drive_rhs(monkeypatch):
    a = active()
    _,start = lane.initial_snapshot(P,Y,adapter=a,held_share=1.,J=J0)
    probe = replace(start,background=(*start.background[:2],NODE,*start.background[3:]))
    before = a.evaluate(probe)
    table = sd_held_node.family
    def changed_power(j,u):
        E,w,Eu,P = table(j,u)
        return E,w,Eu,1e100*P
    monkeypatch.setattr(sd_held_node,"family",changed_power)
    assert a.evaluate(probe) == before
