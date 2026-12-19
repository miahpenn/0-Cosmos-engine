from dataclasses import replace
import numpy as np
from unittest import TestCase
from engine.sd_p4_field_source import prepare_field_stage,_action_terms

def fixture(n=64):
    f=np.linspace(0,12,n+1);r=(f[1:]+f[:-1])*.5
    nr=lambda x:1+.025*(1+np.cos(np.pi*x/12))
    lr=lambda x:1+.004*(1+np.cos(np.pi*x/12))
    N,L=nr(r),lr(r); fn,fl=nr(f),lr(f)
    V=4*np.pi/3*np.diff(f**3)*L**3
    q=np.c_[.2*np.cos(np.pi*r/12),1.2+.09*np.cos(np.pi*r/6)]
    p=V[:,None]*np.c_[.05*np.cos(np.pi*r/12),.03*np.cos(np.pi*r/6)]
    return dict(q=q,p=p,radius=12.,lapse=N,radial_scale=L,angular_scale=L,
        face_lapse=fn,face_radial_scale=fl,face_angular_scale=fl,
        coarse_face_indices=tuple(range(0,n+1,4)),medium=.81,stage_id='manufactured-wall',
        clock='i-w1-face',metric_log_rates=np.zeros((4,n)),face_metric_log_rates=np.zeros((3,n+1)))

def test_opt_in_and_clock():
    a=fixture()
    with TestCase().assertRaises(ValueError):prepare_field_stage(**a)
    with TestCase().assertRaises(ValueError):prepare_field_stage(**a,enabled=1)
    bad=dict(a,clock='i')
    with TestCase().assertRaises(ValueError):prepare_field_stage(**bad,enabled=True)
    bad=dict(a,coarse_face_indices=(0,16,15,64))
    with TestCase().assertRaises(ValueError):prepare_field_stage(**bad,enabled=True)
    bad=dict(a,face_lapse=a['face_lapse'].copy())
    bad['face_lapse'][-1]=1.000001
    with TestCase().assertRaises(ValueError):prepare_field_stage(**bad,enabled=True)

def test_modes_and_incidence():
    a=fixture()
    b=prepare_field_stage(**a,enabled=True)
    c=prepare_field_stage(**a,enabled=True,bond_momentum=True)
    assert b.current_mode=='mirror' and c.current_mode=='arm-c-bond'
    assert b.digest!=c.digest and not b.evolution and not c.qualification
    for v in ('energy_legs','force','velocity','density_rate','power_one_hop','power_two_hop'):
        np.testing.assert_array_equal(getattr(b,v),getattr(c,v))
    F=np.sum(c.power_one_hop+c.power_two_hop,axis=1)
    np.testing.assert_allclose(c.energy_storage_rate,-np.diff(F),rtol=0,atol=64*np.finfo(float).eps)
    assert F[0]==F[-1]==0 and F[1]!=0 and F[-2]!=0
    assert np.any(c.power_two_hop[1]!=0) and np.any(c.power_two_hop[-2]!=0)
    assert not np.array_equal(b.lowered_current,c.lowered_current)
    np.testing.assert_allclose(c.coarse_lowered_current,c.lowered_current.reshape(-1,4).sum(1),atol=1e-17)
    np.testing.assert_allclose(c.coarse_primitive_half_loads,c.primitive_half_loads.reshape(-1,2,4).sum(2),atol=1e-17)
    assert c.wall_traction_on_field==-c.wall_traction_on_wall
    assert not c.physical_wall_owner_measured
    assert c.virtual_wall_exchange(0.)==(0.,0.)
    assert c.virtual_wall_exchange(+1.)==tuple(-a for a in c.virtual_wall_exchange(-1.))
    assert sum(c.virtual_wall_exchange(1.))==0.
    with TestCase().assertRaises(ValueError):c.force.setflags(write=True)
    with TestCase().assertRaises(ValueError):c.fine_faces[0]=1.

def test_mirror_and_boundary_variation():
    a=fixture()
    b=prepare_field_stage(**a,enabled=True)
    h=a['radius']/len(a['q']);r=(b.fine_faces[:-1]+b.fine_faces[1:])/2
    a['q'][:,0]=r*r;a['p'][:,0]=1;a['q'][:,1]=0;a['p'][:,1]=0
    c=prepare_field_stage(**a,enabled=True)
    assert c.mirror_current[0]==-h
    f=b.fine_faces.copy()
    def H(d):
        ff=f.copy();ff[-1]+=d
        return sum(_action_terms(ff,r,fixture()['q'],fixture()['p'],a['lapse'],a['radial_scale'],a['angular_scale'],a['medium'],fixed_kdk_width=np.diff(f))['legs'])
    finite=(H(2e-5)-H(-2e-5))/4e-5
    assert abs(finite-b.boundary_field_dH_dcoordinate_wall)<1e-7
    assert b.boundary_field_dH_dcoordinate_wall!=0

def test_moving_measure_signed_replay():
    a=fixture(); n=len(a['q'])
    c=a['metric_log_rates'];w=a['face_metric_log_rates']
    c[0]=np.linspace(.03,.001,n)
    c[1]=.002;c[2]=-.001;c[3]=.01
    w[0]=np.linspace(.03,0,n+1);w[1]=.002;w[2]=-.001
    r=prepare_field_stage(**a,enabled=True,bond_momentum=True)
    step=2e-4
    def q_at(e):
        b=dict(a,q=a['q']+e*r.velocity,p=a['p']+e*r.force,medium=a['medium']*np.exp(e*.01))
        for key,rate in zip(('lapse','radial_scale','angular_scale'),c[:3],strict=True):
            b[key]=a[key]*np.exp(e*rate)
        for key,rate in zip(('face_lapse','face_radial_scale','face_angular_scale'),w,strict=True):
            b[key]=a[key]*np.exp(e*rate)
        return prepare_field_stage(**b,enabled=True,bond_momentum=True)
    x,y=q_at(step),q_at(-step)
    np.testing.assert_allclose((x.lowered_current-y.lowered_current)/(2*step),r.lowered_current_rate,
        atol=2e-8,rtol=1e-7)
    np.testing.assert_allclose((x.density_load-y.density_load)/(2*step),r.density_rate,
        atol=2e-8,rtol=1e-7)
    np.testing.assert_allclose((x.primitive_half_loads-y.primitive_half_loads)/(2*step),r.primitive_half_rates,
        atol=2e-8,rtol=1e-7)
    np.testing.assert_allclose(r.energy_storage_rate,r.explicit_geometry_rate-np.diff(np.sum(r.power_one_hop+r.power_two_hop,axis=1)),
        atol=64*np.finfo(float).eps,rtol=0)


def test_fixed_and_second_order_half_current_faults():
    # Unit ruler for the amount seam only. This is not a native H'/M solve.
    for n in (64,128):
        a=fixture(n)
        a["coarse_face_indices"]=tuple(range(0,n+1,n//16))
        b=prepare_field_stage(**a,enabled=True,bond_momentum=True)
        end=n//16
        for size in (1e-6,1e-6*(64/n)**2):
            for sign in (-1.,+1.):
                injected=b.lowered_current.copy()
                injected[0]+=sign*size
                injected[end-1]-=sign*size
                blind=np.add.reduceat(injected,np.arange(0,n,end))
                np.testing.assert_allclose(blind,b.coarse_lowered_current,rtol=0,atol=1e-17)
                independent_left=(injected[:end//2]-b.lowered_current[:end//2]).sum()
                assert abs(independent_left)>1e-8
                assert np.sign(independent_left)==np.sign(sign)


def test_endpoint_kdk_width_and_nonunit_geometry():
    a=fixture(); n=len(a["q"]); f=np.linspace(0,12,n+1); r=(f[1:]+f[:-1])/2
    q,p=a["q"],a["p"]; N=a["lapse"].copy(); L=a["radial_scale"].copy(); T=L.copy()
    N[-1],L[-1],T[-1]=.55,1.9,.8
    A=_action_terms(f,r,q,p,N,L,T,a["medium"])
    W=f.astype(complex); eps=1j*1e-19; W[-1]+=eps
    arch=_action_terms(W,r,q,p,N,L,T,a["medium"],fixed_kdk_width=np.diff(f))["legs"].imag/eps.imag
    move=_action_terms(W,r,q,p,N,L,T,a["medium"])["legs"].imag/eps.imag
    Vdot=4*np.pi*12**2*L[-1]*T[-1]**2
    h=f[-1]-f[-2]; m=Vdot/A["V"][-1]
    sl,dl=q[-1]; U=sl**2/2+(sl**4+6*sl**2*dl**2+(dl**2-2*a["medium"])**2)/8.
    expected_ku=Vdot*(N[-1]*U-.5*np.sum(A['velocity'][-1]**2)/N[-1])
    np.testing.assert_allclose(arch[0]+arch[1],expected_ku,rtol=16*np.finfo(float).eps,atol=0.)
    assert arch[2]==move[2]==0.
    np.testing.assert_allclose(arch[3],-A["z_energy"][-1]*m,rtol=0,atol=1e-15)
    np.testing.assert_allclose(move[3],A["z_energy"][-1]*(2/h-m),rtol=0,atol=1e-15)


if __name__=="__main__":
    tests=[(name,test) for name,test in globals().copy().items() if name.startswith('test_')]
    for name,test in tests:
        test()
        print("PASS",name)
    print(len(tests),"checks passed")
