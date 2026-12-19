from unittest import TestCase
import numpy as np
from engine import lattice_wall as wall
from engine import sd_p4_scalar_wall as scalar_wall
from engine.v55_pirk_adapter import vendor_modules
from engine.sd_p4_field_observer import observe

def fixture(n=24,fine=768,activity=False):
    grid=wall.LatticeNativeWallGrid(n,12.,clock="i-w1-face")
    _,vac,_=vendor_modules()
    g=vac.flat_state(grid)
    r=(np.arange(fine)+.5)*(12./fine)
    q=np.c_[np.zeros(fine),np.full(fine,np.sqrt(2.))]
    p=np.zeros_like(q)
    if activity:
        q[:,0]=.05*np.cos(np.pi*r/12.)
        q[:,1]+=.001*np.cos(np.pi*r/6.)
        p[:,0]=.01*r*r*np.cos(np.pi*r/12.)*12./fine
        p[:,1]=.001*r*r*np.cos(np.pi*r/6.)*12./fine
    return grid,g,dict(q=q,p=p,stage_id="manufactured",medium=1.,source_scale=.03,
        lapse_log_rate=np.zeros(n),wall_X=1.,wall_X_log_rate=0.,curvature_K_rate=0.)

def test_refusals_and_unchanged_owner_path():
    t=TestCase()
    clock,g,z=fixture()
    with t.assertRaises(ValueError):observe(clock,g,**z)
    with t.assertRaises(ValueError):observe(clock,g,enabled=1,**z)
    bad=wall.LatticeNativeWallGrid(24,12.,clock="i")
    with t.assertRaises(ValueError):observe(bad,g,enabled=True,**z)
    g.alpha[-1]=1.000001
    with t.assertRaises(ValueError):observe(clock,g,enabled=True,**z)
    g.alpha[-1]=1.
    g.beta[0]=1e-6
    with t.assertRaises(ValueError):observe(clock,g,enabled=True,**z)

def test_flat_vacuum_native_outer_geometry_agrees_with_independent_reader():
    grid,g,z=fixture()
    a=observe(grid,g,enabled=True,**z)
    assert a.producer.current_mode=="mirror" and a.producer.clock=="i-w1-face"
    assert np.max(abs(a.independent["H"]))<1e-11
    assert np.max(abs(a.native["H"][:-2]))<1e-11
    np.testing.assert_allclose(a.native["H"][-2:], a.independent["H"][-2:],
                               rtol=0, atol=1e-11)
    assert np.max(abs(a.native["H"][-2:]))<1e-11
    for u in (a.native,a.independent):
        assert np.max(abs(u["M"]))<1e-11
    assert max(abs(a.Hdot_native))<1e-11 and max(abs(a.Hdot_independent))<1e-11
    assert max(abs(a.CMC_rate_residual))<1e-11
    assert not a.independent_action_M_scored and not a.physical_wall_owner_measured
    assert not a.signed_GJ_scored and not a.evolution and not a.qualified
    assert a.status.startswith("HOLD_")

def test_flat_vacuum_legacy_zero_wall_radius_control():
    grid,g,_=fixture()
    radius=grid.centers*np.sqrt(g.b)/g.X
    # Deliberately impose the former generic odd-field outer closure.
    # Evaluate the flat-slice scalar curvature from its radius jets.
    u=np.r_[radius[-4:],grid._wall_ghosts(radius,2,wall_value=0.)]
    h=grid.dr
    dR=(u[:-4]-8*u[1:-3]+8*u[3:-1]-u[4:])/(12*h)
    ddR=(-u[:-4]+16*u[1:-3]-30*u[2:-2]+16*u[3:-1]-u[4:])/(12*h*h)
    R=radius[-2:]
    legacy=2*(1-dR*dR)/R**2-4*ddR/R
    np.testing.assert_allclose(legacy,(-6.277850138573948,48.44012601509594),
                               rtol=0,atol=2e-13)
    assert np.max(abs(legacy))>1.


def test_bond_flag_reaches_rhs_and_constraint_not_wall_or_density():
    grid,g,z=fixture(activity=True)
    before={k:getattr(g,k).tobytes() for k in ("a","b","X","alpha","Aa","K","Lambda","beta","B")}
    q0,p0=z["q"].tobytes(),z["p"].tobytes()
    m=observe(grid,g,enabled=True,**z)
    c=observe(grid,g,enabled=True,bond_momentum=True,**z)
    assert c.producer.current_mode=="arm-c-bond"
    assert np.any(c.point_source["j"]!=m.point_source["j"])
    for k in ('rho','pr','pt','rho_dot','mirror'):
        np.testing.assert_array_equal(c.point_source[k],m.point_source[k])
    dj=c.point_source["j"]-m.point_source["j"]
    np.testing.assert_allclose(c.native["M"]-m.native["M"],-8.*np.pi*dj,atol=2e-16,rtol=1e-12)
    np.testing.assert_allclose(c.independent["M"]-m.independent["M"],-8.*np.pi*dj,atol=2e-16,rtol=1e-12)
    np.testing.assert_allclose(c.geometry_rate["Lambda"]-m.geometry_rate["Lambda"],-16.*np.pi*dj,atol=2e-16,rtol=1e-12)
    np.testing.assert_array_equal(c.mirror_M,m.mirror_M)
    np.testing.assert_array_equal(c.field_rate["p"],m.field_rate["p"])
    assert c.wall_outward_traction==m.wall_outward_traction
    assert c.wall_endpoint_traction==m.wall_endpoint_traction
    assert z["q"].tobytes()==q0 and z["p"].tobytes()==p0
    assert all(getattr(g,k).tobytes()==v for k,v in before.items())
    assert not c.qualified and not c.evolution


def test_signed_w1_face_tangent_checked_before_interpolation():
    grid,g,z=fixture()
    from unittest import TestCase
    # A uniform chart rescale cannot be made valid by overwriting its endpoint.
    z['lapse_log_rate'][:]=.01
    with TestCase().assertRaisesRegex(ValueError,"signed W1-face lapse tangent"):
        observe(grid,g,enabled=True,**z)
    # Make the lapse nonconstant, but leave its W1 face value exactly 1.
    g.alpha[-2]=1.001
    g.alpha[-1]=1.+(g.alpha[-2]-1.)/3.
    z['lapse_log_rate'][:]=0.
    z['lapse_log_rate'][-1]=.01/g.alpha[-1]
    z['lapse_log_rate'][-2]=.03/g.alpha[-2]
    # Raw log rates do not obey a zero W1 contraction; alpha times the
    # rates does. A sign-blind/normalization-blind check would fail here.
    w=np.array([3675.,-1225.,441.,-75.])/2816.
    assert abs(w@z['lapse_log_rate'][-1:-5:-1])>1e-7
    a=observe(grid,g,enabled=True,**z)
    assert abs(a.signed_input_wall_lapse_rate)<1e-17
    assert not a.qualified


def test_posts_once_with_legacy_endpoint_value_and_refuses_substitutes():
    grid,g,z=fixture(activity=True)
    from unittest import TestCase
    from unittest.mock import patch
    with patch.object(scalar_wall,"scalar_wall_exchange",wraps=scalar_wall.scalar_wall_exchange) as run:
        base=observe(grid,g,enabled=True,**z)
        assert base.scalar_wall_posting is None and run.call_count==0
        with TestCase().assertRaisesRegex(ValueError,"explicit wall-traction opt-in"):
            observe(grid,g,enabled=True,wall_proper_displacement=1.,**z)
        with TestCase().assertRaisesRegex(ValueError,"finite scalar"):
            observe(grid,g,enabled=True,post_wall_traction=True,**z)
        out=observe(grid,g,enabled=True,post_wall_traction=True,wall_proper_displacement=.25,**z)
        assert run.call_count==1
        assert run.call_args.args[0] is out.producer
    r=out.scalar_wall_posting
    assert out.wall_endpoint_traction!=out.wall_outward_traction
    expected=-.25*sum(out.producer.endpoint_legacy_legs)*z["wall_X"]
    np.testing.assert_allclose(r["wall_work"],expected,rtol=4*np.finfo(float).eps,atol=0.)
    assert r["field_work"]==-r["wall_work"]
    np.testing.assert_array_equal(out.native["H"],base.native["H"])
    np.testing.assert_array_equal(out.native["M"],base.native["M"])
    for multiplier in [0.,2.]:
        def wrong(stage,dl,**kw):
            x,y,d=wall_impl(stage,dl,**kw)
            return multiplier*x,multiplier*y,d
        wall_impl=scalar_wall.scalar_wall_exchange
        with patch.object(scalar_wall,"scalar_wall_exchange",side_effect=wrong):
            with TestCase().assertRaisesRegex(ArithmeticError,"fixed-h"):
                observe(grid,g,enabled=True,post_wall_traction=True,wall_proper_displacement=.25,**z)
    def w1_only(stage,dl,**kw):
        _,_,d=wall_impl(stage,dl,**kw)
        y=stage.wall_traction_on_wall*dl
        return -y,y,d
    with patch.object(scalar_wall,"scalar_wall_exchange",side_effect=w1_only):
        with TestCase().assertRaisesRegex(ArithmeticError,"fixed-h"):
            observe(grid,g,enabled=True,post_wall_traction=True,wall_proper_displacement=.25,**z)

if __name__=="__main__":
    items=[(name,fn) for name,fn in globals().copy().items() if name.startswith("test_")]
    for name,fn in items:
        fn(); print("PASS",name)
    print(len(items),"checks passed")
