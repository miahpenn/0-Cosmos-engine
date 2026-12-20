from dataclasses import replace
from types import SimpleNamespace as NS
from unittest.mock import patch

import numpy as np

from engine import lattice_wall as w
from engine import sd_p4_coupled_step as f21
from engine.native_geometry import (metric_connection_lambda, native_lambda_l2_rhs,
    native_lambda_l3_rhs, native_primary_l2_rhs, native_primary_l3_rhs)

n=12
grid=w.LatticeNativeWallGrid(n, 6., clock='i-w1-face')
r=grid.centers; t=r/grid.r_max
x=.015*t*t*(1-.3*t*t)
a,b=np.exp(-2*x),np.exp(x)
X=1+.02*(1-t*t)**2
g=NS(a=a,b=b,X=X,Aa=-.007*t*t*(1-.5*t*t),K=np.full(n,-.16),
     beta=np.zeros(n),B=np.zeros(n),Lambda=np.zeros(n),alpha=np.full(n,3.))
g.Lambda=metric_connection_lambda(w.bind(grid,g),g)
nf=4*n
faces=np.arange(nf+1)*grid.r_max/nf
t=(faces[1:]+faces[:-1])/(2*grid.r_max)
q=np.column_stack((.04+.02*(1.-t*t)**2, np.sqrt(2.)+.01*(1.-t*t)**2))
p=np.column_stack((.002*(1+t*t),-.003*(.8+.2*t*t)))*((4*np.pi/3)*np.diff(faces**3))[:,None]
scale=1e-3
kw=dict(stage_id='manufactured-A',medium=1.,source_scale=scale,enabled=True)
run=lambda state=g, q_=q, p_=p, **updates: f21.evaluate_stage(grid,state,q_,p_,**(kw|updates))
orig={k:v.tobytes() for k,v in vars(g).items()}; orig_q=q.tobytes(); orig_p=p.tobytes()
s=run(lambda_m=1.25)
assert s.owner_scope.startswith('manufactured field only')
assert s.field_rate_readback["p"].shape==p.shape and s.fixed_wall_work==0. and s.wall_traction!=0.
assert not s.evolution and not s.qualification
assert not s.geometry_rate["beta"].any() and not s.geometry_rate["B"].any()
for field in ("Aa", "Lambda"):
    np.testing.assert_array_equal(s.geometry_rate[field],s.geometry_l2[field]+s.geometry_l3[field]+s.source_terms[field])
np.testing.assert_array_equal(s.curvature_trace_residual, s.geometry_l2["K_trace"]+
                              s.geometry_l3["K_trace"]+s.source_terms["K_trace"]-s.K_rate)
assert abs(s.wall_lapse_rate)<1e-18
assert abs(w.w1_face_lapse(s.coarse_lapse)-1.) <= 4*np.finfo(float).eps
assert np.array_equal(s.geometry_rate["K"],np.full(n,s.K_rate))
assert not any(x.flags.writeable for x in (*s.source.values(),*s.geometry_rate.values(),s.lapse_rate))
assert orig == {k:v.tobytes() for k,v in vars(g).items()} and orig_q==q.tobytes() and orig_p==p.tobytes()

# Independent native evaluator check uses the F6 point sources, with the old
# packet projection monkeypatched ONLY inside this detached test harness.
with patch.object(w,'total_matter_projection',return_value=s.source):
    Nref,Kref=w.solve_wall_lapse(grid,g,None,None)
assert np.max(abs(Nref-s.coarse_lapse)) < 1e-12 and abs(Kref-s.K_rate)<1e-13
c, inv = f21._coef(grid,g.a,g.b,g.X)
Q = 1.5*g.Aa*g.Aa+g.K*g.K/3+4*np.pi*(s.source['rho']+s.source['pr']+2*s.source['pt'])
def stencil_res(N,kdot):
    return -inv*(grid.cell_second_derivative_fourth(N,parity=1)+c*grid.cell_derivative_fourth(N,parity=1))+Q*N-kdot
assert np.max(abs(stencil_res(Nref,Kref)-s.cmc_stencil_residual)) < 4e-14

z=NS(**(vars(g)|dict(alpha=s.coarse_lapse)))
bnd=w.bind(grid,z)
l2=native_primary_l2_rhs(bnd,z);l3=native_primary_l3_rhs(bnd,z)
alpha=s.coarse_lapse
wantA=-16*np.pi/3*alpha*(s.source["pr"]-s.source["pt"])
wantL=-10*np.pi*alpha*s.source["j"]/g.a
wantK=4*np.pi*alpha*(s.source["rho"]+s.source["pr"]+2*s.source["pt"])
assert np.max(abs(wantA))>1e-9 and np.max(abs(wantL))>1e-10 and np.max(abs(wantK))>1e-8
np.testing.assert_allclose(s.geometry_rate["Aa"]-l2["Aa"]-l3["Aa"],wantA,rtol=1e-10,atol=3e-18)
np.testing.assert_allclose(s.geometry_rate["Lambda"]-native_lambda_l2_rhs(bnd,z,lambda_m=1.25)
                            -native_lambda_l3_rhs(bnd,z),wantL,rtol=1e-10,atol=3e-18)
np.testing.assert_allclose(s.curvature_trace_residual+s.K_rate-l2["K"]-l3["K"],wantK,atol=3e-18,rtol=1e-10)
s0=run(lambda_m=0)
assert not s0.source_terms["Lambda"].any()
np.testing.assert_array_equal(s0.geometry_rate["Lambda"],native_lambda_l2_rhs(bnd,z,lambda_m=0)+native_lambda_l3_rhs(bnd,z))
np.testing.assert_array_equal(s0.geometry_rate["K"],s.geometry_rate["K"])

# Opposite canonical momenta independently reverse the observed current and
# Lambda source, without changing the solved CMC lapse/trace source.
neg=run(p_=-p,lambda_m=1.25)
np.testing.assert_array_equal(s.source_terms["Lambda"],-neg.source_terms["Lambda"])
np.testing.assert_array_equal(s.coarse_lapse,neg.coarse_lapse)
np.testing.assert_array_equal(s.source_terms["Aa"],neg.source_terms["Aa"])

# Fresh receipt on changed geometry with identical canonical q and p.
g2=NS(**(vars(g)|dict(b=g.b*(1+1e-3*(r/grid.r_max)**2))))
s2=run(g2,lambda_m=1.25)
assert s.digest!=s2.digest and s.producer.digest!=s2.producer.digest
assert not np.array_equal(s.producer.velocity,s2.producer.velocity) # not frozen velocities
assert not np.array_equal(s.source["rho"],s2.source["rho"])
assert run(lambda_m=1.25).digest==s.digest
assert run(lambda_m=1.25,stage_id="manufactured-B").digest!=s.digest
assert run(NS(**(vars(g)|dict(alpha=np.ones(n)))),lambda_m=1.25).digest==s.digest

# Pure signed source/lapse re-solves with fixed q,p, not time integration.
def point(tau):
    gs = NS(**(vars(g)|{k:vars(g)[k]+tau*dv for k,dv in s.geometry_rate.items()}))
    return run(gs,lambda_m=1.25).coarse_lapse
def finite(e):
    return (point(e)-point(-e))/(2*e)
rich=(4*finite(.002)-finite(.004))/3
assert np.max(abs(rich-s.lapse_rate))<2e-10

for bad in (dict(enabled=False),dict(enabled=1),dict(source_scale=0.),dict(lambda_m=float("nan"))):
    try: run(**bad)
    except ValueError: pass
    else: raise AssertionError(f"did not reject {bad}")
try: run(NS(**(vars(g)|dict(beta=np.ones(n)))))
except ValueError: pass
else: raise AssertionError("did not reject nonzero shift")

# Exactly stationary field vacuum for this potential; native CMC on,
# distinct from legacy dispatch with its enable flag off.
qvac=np.column_stack((np.zeros(nf),np.ones(nf)))
flat=NS(a=np.ones(n),b=np.ones(n),X=np.ones(n),Aa=np.zeros(n),
        K=np.full(n,-.16),beta=np.zeros(n),B=np.zeros(n),Lambda=np.zeros(n))
v=run(flat,qvac,np.zeros_like(p),medium=.5)
assert all(not x.any() for x in v.source.values())
assert np.max(abs(v.coarse_lapse-1.)) < 1e-13
assert abs(v.K_rate-(.16**2/3.))<1e-14
assert np.max(abs(v.lapse_rate)) < 5e-14

print('manufactured detached checks PASS (no advancement)')
print('Kdot',s.K_rate,'max W4 defect',np.max(abs(s.cmc_stencil_residual)),
      'max native trace defect',np.max(abs(s.curvature_trace_residual)))
print('max signed tangent error',np.max(abs(rich-s.lapse_rate)),
      'W1 raw/tangent',s.raw_wall_lapse_rate,s.wall_lapse_rate)
print('nonzero source maxima',float(np.max(abs(wantA))),float(np.max(abs(wantL))),float(np.max(abs(wantK))))
print('fresh stages',s.digest,s2.digest,'nonzero traction at zero fixed-wall work',s.wall_traction)
