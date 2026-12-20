"""Detached manufacture: no physical inputs, file state, or postings."""
from types import SimpleNamespace as NS
from unittest.mock import patch
import json
import sys
import numpy as np
from engine import lattice_wall as w
from engine import sd_p4_coupled_step as f21
from engine.native_geometry import metric_connection_lambda, native_pirk2_step
from engine.native_geometry.constraints import native_bssn_constraints

def manufacture(n):
    grid=w.LatticeNativeWallGrid(n,6.,clock='i-w1-face')
    r=grid.centers/grid.r_max
    z=.003*r*r*(1-r*r)**4
    a,b=np.exp(-2*z),np.exp(z)
    X=1+.006*(1-r*r)**4
    g=NS(a=a,b=b,X=X,Aa=.002*r*r*(1-r*r)**4,K=np.full(n,-.02),
         beta=np.zeros(n),B=np.zeros(n),Lambda=np.zeros(n),alpha=np.ones(n))
    g.Lambda=metric_connection_lambda(w.bind(grid,g),g)
    f=np.linspace(0,grid.r_max,4*n+1)
    x=(f[:-1]+f[1:])/(2*grid.r_max)
    q=np.c_[.02+.04*(1-x*x)**4,np.sqrt(2)+.03*(1-x*x)**4]
    p=np.c_[.02*(1-x*x)**4,-.03*(1-x*x)**4]*((4*np.pi/3)*np.diff(f**3))[:,None]
    s=f21.evaluate_stage(grid,g,q,p,stage_id='initial',medium=1.,source_scale=.001,enabled=True)
    g.alpha=s.coarse_lapse
    return grid,g,q,p

def record(z):
    return {**dict(z.geometry),"q":z.q,"p":z.p}

def run(n):
    grid,g,q,p=manufacture(n)
    kw=dict(enabled=True,medium=1.,source_scale=.001,lambda_m=1.25)
    d=.006
    assert d<.5*grid.r_max/(4*n)
    seed={k:v.tobytes() for k,v in vars(g).items()}
    p0=p.tobytes();q0=q.tobytes()
    e=native_pirk2_step(grid,g,d,lambda_m=1.25)
    f=f21.coupled_trial(grid,g,q,p,d,lambda_m=1.25)
    for k in vars(e): np.testing.assert_array_equal(getattr(e,k),getattr(f,k))
    ev=f21.evaluate_stage
    inputs=[]
    def hook(grid,state,q,p,**kw):
        s=ev(grid,state,q,p,**kw)
        inputs.append((q.tobytes(),p.tobytes(),state,s))
        return s
    with patch.object(f21,"evaluate_stage",side_effect=hook):
        z=f21.coupled_trial(grid,g,q,p,d,trial_id='traced',**kw)
    assert len(inputs)==10 and len({s.digest for s in z.stages})==8
    assert all(a[:2]==inputs[1][:2] for a in inputs[1:-2])
    assert inputs[-1][:2]==(z.q.tobytes(),z.p.tobytes())
    assert inputs[-1][:2]!=inputs[1][:2]
    assert all(abs(s.wall_lapse_rate)<1e-19 for s in z.stages)
    assert not z.qualified and not z.accepted and z.wall_work==0.
    assert seed=={k:v.tobytes() for k,v in vars(g).items()} and p0==p.tobytes() and q0==q.tobytes()
    assert not any(v.flags.writeable for v in record(z).values())
    with patch.object(f21,"evaluate_stage",return_value=z.stages[0]):
        try:f21.coupled_trial(grid,g,q,p,d,trial_id='traced',**kw)
        except ArithmeticError:pass
        else:raise AssertionError('stale stage accepted')
    trajectory=[]
    for stride in (1,2,4):
        G,Q,P=g,q,p
        for j in range(stride*2):
            z=f21.coupled_trial(grid,G,Q,P,d/stride,trial_id=f'{stride}-{j}',**kw)
            G,Q,P=NS(**z.geometry),z.q,z.p
        trajectory.append(record(z))
    diffs=[{k:float(np.max(abs(a[k]-b[k]))) for k in a} for a,b in zip(trajectory,trajectory[1:])]
    ratios={k:diffs[0][k]/diffs[1][k] for k in diffs[0] if diffs[1][k]>1e-13}
    # The full-state differences are reported, including near-floor lapse.
    loud={k:v for k,v in ratios.items() if diffs[1][k]>1e-11}
    assert {"q","p","Lambda"} <= loud.keys() and all(3.6<v<4.4 for v in loud.values()),loud
    M=native_bssn_constraints(w.bind(grid,G),G,rho=z.stages[-1].source['rho'],
                              radial_momentum_source=z.stages[-1].source['j'])
    return dict(n=n,dt=d,tau=2*d,stage_bindings=8,clock_predictors=2,D=diffs,ratios=ratios,
                raw_H=float(max(abs(M['H']))),raw_M=float(max(abs(M['M']))),
                max_W4=float(max(np.max(abs(v.cmc_stencil_residual)) for v in z.stages)),
                max_trace=float(max(np.max(abs(v.curvature_trace_residual)) for v in z.stages)))
if __name__=='__main__':
    for n in map(int,sys.argv[1:] or ('24','48','96')):
        print(json.dumps(run(n)),flush=True)
