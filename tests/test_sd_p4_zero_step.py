"""Manufactured read-only coverage through the actual zero-step consumers."""
from math import sqrt, pi

import numpy as np
import pytest

from engine import v55_matter
from engine.model_constants import KAPPA
from engine.production_kernel import V55ProductionKernel
from engine.scalar_system import scalar_rhs_arrays
from engine.sd_p4_zero_step import Stream, _prepare, _signature, evaluate
from engine import v55_pirk_adapter as pirk


def _slice():
    state = V55ProductionKernel().initialize(resolution=24, r_max=24.0, include_radiation=True)
    return state.grid, state.geometry.copy(), state.scalars.copy(), state.matter.copy()


def _empty_dark(grid, geom, fields, matter):
    for tag in ("S", "PS", "D", "PD", "phi"):
        getattr(fields, tag)[:] = 0.0
    fields.Pi[:] = 0.2
    for tag in ("rest", "momentum_r", "energy_t"):
        getattr(matter.dark_matter, tag)[:] = 0.0
    return grid, geom, fields, matter


def _assert_bytes(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            _assert_bytes(x[k], y[k])
    elif hasattr(x, "__dataclass_fields__"):
        for k in x.__dataclass_fields__:
            _assert_bytes(getattr(x,k),getattr(y,k))
    else:
        ax,ay = np.asarray(x),np.asarray(y)
        assert (ax.shape,ax.dtype,ax.tobytes()) == (ay.shape,ay.dtype,ay.tobytes())


def test_default_dispatch_parity():
    sl = _slice()
    g,q,f,m = sl
    _assert_bytes(v55_matter.total_matter_projection(*sl),
                  v55_matter.total_matter_projection(*sl,p4_zero_step=None))
    _assert_bytes(scalar_rhs_arrays(g,q,f),scalar_rhs_arrays(g,q,f,p4_zero_step=None))
    _assert_bytes(pirk.geometry_stage_terms(*sl),pirk.geometry_stage_terms(*sl,p4_zero_step=None))


def test_momentum_scalar_and_geometry_slots_and_double_normalization_witness():
    g,q,f,m = _empty_dark(*_slice())
    i = 6
    f.phi[:] = -0.01*np.asarray(g.centers)
    G = q.a[i]/q.X[i]**2
    H = q.b[i]*g.centers[i]**2/q.X[i]**2
    u = np.exp(0.08*f.phi[i])
    eps = sqrt(2*u)*5/4
    canonical_p = sqrt(G)*eps*3/5
    beam = Stream(i,"beam","d",1/eps,canonical_p,0.0)
    sl = g,q,f,m
    initial = _signature(*sl)
    base = evaluate(*sl,[])
    val = evaluate(*sl,[beam])
    assert _signature(*sl) == initial
    assert np.isclose(KAPPA,8*pi)
    p_hat = 0.6
    Sr = sqrt(G)*p_hat
    increments = {"rho":1,"j":Sr,"pr":0.36,"pt":0}
    for k,target in increments.items():
        got = val["projection"][k]-base["projection"][k]
        expected = np.zeros_like(got)
        expected[i] = target/KAPPA
        np.testing.assert_allclose(got,expected,rtol=1e-12,atol=1e-13)
    geo, ref = val["geometry"],base["geometry"]
    expected_rates = {"K":q.alpha[i]*1.36/2, "Aa":-2*q.alpha[i]*0.36/3}
    for k,expected in expected_rates.items():
        delta = geo["primary_l3"][k][i]-ref["primary_l3"][k][i]
        assert delta == pytest.approx(expected,rel=1e-12,abs=1e-13)
        assert abs(delta-expected/KAPPA) > 1e-13 + 1e-12*abs(expected)
    expected_lambda = -2*q.alpha[i]*Sr/q.a[i]
    assert geo["lambda_l3"][i]-ref["lambda_l3"][i] == pytest.approx(expected_lambda)
    assert expected_lambda != 0
    charge = -0.04*0.64
    assert val["scalar"].Pi[i]-base["scalar"].Pi[i] == pytest.approx(q.alpha[i]*charge)
    x, = val["exchanges"]
    volume = sqrt(G)*H
    assert x.matter_energy == pytest.approx(-volume*q.alpha[i]*charge*f.Pi[i])
    assert x.matter_momentum == pytest.approx(volume*q.alpha[i]*charge*(-0.01))
    assert x.scalar_energy == -x.matter_energy and x.scalar_momentum == -x.matter_momentum


def test_directional_faces_same_net_different_directions_and_no_boundary_admission():
    g,q,f,m = _empty_dark(*_slice())
    r = np.asarray(g.centers)
    q.a[:] = 4
    q.X[:] = 1
    left,right = 5,6
    q.b[:] = 9/(0.5*(r[left]+r[right]))**2
    q.alpha[:] = 1.5
    q.beta[:] = 9/80
    eps = sqrt(2)*5/4
    def rates(mu,weight):
        bins=[Stream(left,"left","d",weight/eps,2*eps*0.6*mu,9*(eps*0.6)**2*(1-mu*mu)),
              Stream(right,"right","d",(1-weight)/eps,-2*eps*0.6*mu,9*(eps*0.6)**2*(1-mu*mu))]
        value = evaluate(g,q,f,m,bins,faces=(right,))
        out,inc=value["faces"]
        assert (out.donor,inc.donor)==(left,right)
        assert (out.coordinate_speed > 0) and (inc.coordinate_speed < 0)
        for leg in (out,inc):
            np.testing.assert_array_equal(leg.donor_delta,-np.asarray(leg.receiver_delta))
            assert leg.receiver_delta[0] != leg.receiver_delta[1]
        return np.array([out.receiver_delta[2],-inc.receiver_delta[2]])/18
    p1,p2 = rates(1,5/8),rates(0.5,3/4)
    np.testing.assert_allclose(p1,(27/128,-27/128),atol=1e-13,rtol=1e-12)
    np.testing.assert_allclose(p2,(27/320,-27/320),atol=1e-13,rtol=1e-12)
    assert np.sum(p1) == pytest.approx(np.sum(p2),abs=1e-13) and not np.allclose(p1,p2)
    with pytest.raises(ValueError,match="boundary face"):
        evaluate(g,q,f,m,[],faces=(0,))


def test_no_result_from_rejected_trial_and_later_retry(monkeypatch):
    sl = _empty_dark(*_slice())
    sl[1].beta[:] = 0.0
    beam = Stream(5,"beam","d",0.5,0.1,0.01)
    initial = _signature(*sl)
    accepted = evaluate(*sl,[beam],faces=(6,))
    with pytest.raises(ValueError,match="duplicate face"):
        evaluate(*sl,[beam],faces=(6,6))
    with pytest.raises(ValueError,match="duplicate stream/exchange"):
        evaluate(*sl,[beam,beam],faces=(6,))
    def refuse(*args,**kwargs):
        raise ValueError("manufactured late refusal")
    with monkeypatch.context() as patch:
        patch.setattr(pirk,"geometry_stage_terms",refuse)
        with pytest.raises(ValueError,match="manufactured late refusal"):
            evaluate(*sl,[beam],faces=(6,))
    assert _signature(*sl)==initial
    retry = evaluate(*sl,[beam],faces=(6,))
    assert accepted["faces"]==retry["faces"]
    assert accepted["exchanges"]==retry["exchanges"]
    assert len(retry["faces"])==len(retry["exchanges"])==1


def test_scope_and_stale_frozen_source_refuse():
    sl = _slice()
    with pytest.raises(ValueError,match="overlapping legacy"):
        evaluate(*sl,[])
    g,q,f,m = _empty_dark(*sl)
    with pytest.raises(ValueError,match="unsupported species"):
        evaluate(*sl,[Stream(7,"held","held",0.5,0,0)])
    src,_,_,_ = _prepare(*sl,[],(),-0.04)
    with pytest.raises(ValueError,match="legacy scalar charge overlap"):
        scalar_rhs_arrays(g,q,f,rho_dm=np.ones_like(f.Pi),p4_zero_step=src)
    f.Pi[7] *= 2
    with pytest.raises(ValueError,match="different frozen slice"):
        v55_matter.total_matter_projection(*sl,p4_zero_step=src)


def test_equal_conserved_triple_does_not_collapse_anisotropic_sources():
    g,q,f,m = _empty_dark(*_slice())
    i=6
    root_g=sqrt(q.a[i])/q.X[i]
    def streams(spec):
        result=[]
        for j,(energy,speed) in enumerate(spec):
            eps=sqrt(2/(1-speed**2))
            result.append(Stream(i,str(j),"d",energy/eps,root_g*eps*speed,0.0))
        return result
    A=evaluate(g,q,f,m,streams(((0.5,0.6),(0.5,-0.6))))
    B=evaluate(g,q,f,m,streams(((0.5,0),(0.25,0.8),(0.25,-0.8))))
    for key in ("rho","j","pt"):
        np.testing.assert_allclose(A["projection"][key],B["projection"][key],atol=1e-13,rtol=1e-12)
    assert (A["projection"]["pr"][i]-B["projection"]["pr"][i])*KAPPA == pytest.approx(1/25)
    for key,target in (("K",1/50),("Aa",-2/75)):
        delta=A["geometry"]["primary_l3"][key][i]-B["geometry"]["primary_l3"][key][i]
        assert delta == pytest.approx(q.alpha[i]*target)
    np.testing.assert_allclose(A["geometry"]["lambda_l3"],B["geometry"]["lambda_l3"],atol=1e-13,rtol=1e-12)


def _legacy_spatial_case():
    from engine.matter_system import _metric_arrays, initialize_dust

    g,q,f,m = _empty_dark(*_slice())
    r = np.asarray(g.centers)
    t = r / r[-1]
    q.a[:] = 1.4 + 0.6*t**2
    q.b[:] = 0.9 - 0.1*t**2
    q.X[:] = 0.95 + 0.07*t**2
    q.alpha[:] = 0.8 + 0.3*t**2
    q.beta[:] = 0.22*t - 0.04*t**3
    f.phi[:] = 0.12 + 0.42*t**2
    f.Pi[:] = 0.03 - 0.08*t
    indices = (7, 12)
    vhat = np.linspace(-0.21,0.43,g.n)
    vhat[list(indices)] = 0.0,-0.6
    metric = v55_matter.metric_slice_from_q(g,q)
    cells = _metric_arrays(metric)
    v = vhat/np.sqrt([cell.gamma_rr for cell in cells])
    rho0 = 0.2 + 0.13*t
    legacy = m.copy()
    legacy.dark_matter = initialize_dust(cells,rho0,v)
    return g,q,f,m,legacy,metric,cells,indices,rho0


def _matched_spatial_bins(fields,legacy,cells,indices,beta,phi_today,d_share):
    from engine.valencia import FluidConserved, recover_dust

    result = {}
    u0 = np.exp(-2*beta*phi_today)
    for i in indices:
        c = cells[i]
        raw = legacy.dark_matter
        prim = recover_dust(c,FluidConserved(raw.rest[i],raw.energy_t[i],raw.momentum_r[i]))
        u = np.exp(-2*beta*fields.phi[i])
        s = (1-d_share)*sqrt((1+3*u)/(1+3*u0))
        d = d_share*sqrt(u/u0)
        D = raw.rest[i]/c.sqrt_gamma
        assert D == pytest.approx(prim.rho*prim.lorentz(),rel=1e-13)
        result[i] = tuple(
            Stream(i,species,species,share*D/mass,mass*prim.lorentz()*c.gamma_rr*prim.v_r,0.0)
            for species,share,mass in (("free_s",s/(s+d),sqrt(1+3*u)),("d",d/(s+d),sqrt(2*u)))
        )
    return result


def test_spatial_a3_moving_and_rest_dust():
    from engine.model_constants import BETA_DM, PHI_TODAY, SD_DR_SHARE_TODAY
    from engine.scalar_system import dark_matter_coupling

    g,q,f,m,legacy,metric,cells,I,rho0 = _legacy_spatial_case()
    beta = BETA_DM
    bins = _matched_spatial_bins(f,legacy,cells,I,beta,PHI_TODAY,SD_DR_SHARE_TODAY)
    snap = _signature(g,q,f,m)
    got = evaluate(g,q,f,m,[stream for ss in bins.values() for stream in ss],beta=beta)
    blank = evaluate(g,q,f,m,[],beta=beta)
    reference = v55_matter.total_matter_projection(g,q,f,legacy)
    coupling = dark_matter_coupling(f.phi,beta)
    rho = v55_matter.dm_density(metric,legacy)
    scalar = scalar_rhs_arrays(g,q,f,beta_dm=coupling,rho_dm=rho)
    geom = pirk.geometry_stage_terms(g,q,f,legacy)
    J=list(I)
    residuals = []
    for key in ("rho","j","pr","pt"):
        residuals.extend(got["projection"][key][J]-reference[key][J])
        np.testing.assert_allclose(got["projection"][key][J],reference[key][J],atol=1e-10,rtol=0)
    for key in ("K","Aa"):
        residuals.extend(got["geometry"]["primary_l3"][key][J]-geom["primary_l3"][key][J])
        np.testing.assert_allclose(got["geometry"]["primary_l3"][key][J],geom["primary_l3"][key][J],atol=1e-10,rtol=0)
    np.testing.assert_allclose(got["geometry"]["lambda_l3"][J],geom["lambda_l3"][J],atol=1e-10,rtol=0)
    np.testing.assert_allclose(got["scalar"].Pi[J],scalar.Pi[J],atol=1e-10,rtol=0)
    residuals.extend(got["geometry"]["lambda_l3"][J]-geom["lambda_l3"][J])
    residuals.extend(got["scalar"].Pi[J]-scalar.Pi[J])
    print(f"spatial A3 maximum absolute residual={max(map(abs,residuals)):.3g}")
    for i, vhat,W in ((I[0],0.0,1.0),(I[1],-0.6,1.25)):
        E = rho0[i]*W**2
        for k,raw in (("rho",E),("j",E*sqrt(cells[i].gamma_rr)*vhat),("pr",E*vhat**2),("pt",0.0)):
            assert (got["projection"][k][i]-blank["projection"][k][i])*KAPPA == pytest.approx(raw,abs=1e-12)
        assert (got["scalar"].Pi[i]-blank["scalar"].Pi[i]) == pytest.approx(q.alpha[i]*coupling[i]*rho0[i],abs=1e-12)
        assert sum(s.number*sqrt(s.p_r**2/cells[i].gamma_rr+
                   (1+3*np.exp(-2*beta*f.phi[i]) if s.species=="free_s" else 2*np.exp(-2*beta*f.phi[i])))
                   for s in bins[i]) == pytest.approx(E,abs=1e-12)
    assert _signature(g,q,f,m) == snap


def test_canonical_force_recovers_local_momentum_source_by_leg():
    from dataclasses import replace
    from engine.matter_rhs import species_rhs
    from engine.matter_system import Species, _species_rhs_components, geometry_metric_derivatives
    from engine.model_constants import BETA_DM, PHI_TODAY, SD_DR_SHARE_TODAY
    from engine.scalar_system import dark_matter_coupling
    from engine.sd_p4_zero_step import radial_force

    g,q,f,_,legacy,metric,cells,I,_ = _legacy_spatial_case()
    beta = BETA_DM
    bins = _matched_spatial_bins(f,legacy,cells,I,beta,PHI_TODAY,SD_DR_SHARE_TODAY)
    derivatives = geometry_metric_derivatives(metric,lambda arr,p:g.cell_derivative_fourth(arr,parity=p))
    phi_t = scalar_rhs_arrays(g,q,f).phi
    phi_r = g.cell_derivative_fourth(f.phi,parity=1)
    coupling = dark_matter_coupling(f.phi,beta)
    fields = {"lapse":"alpha","shift":"beta","radial_metric":"rr","angular_metric":"thth"}
    full = _species_rhs_components(metric,derivatives,legacy.dark_matter,Species.DARK_MATTER,
                                   dphi_t=phi_t,dphi_r=phi_r,beta_dm=coupling)
    rhs = species_rhs(metric,derivatives,legacy.dark_matter,Species.DARK_MATTER,
                      dphi_t=phi_t,dphi_r=phi_r,beta_dm=coupling)
    no_flux = rhs.momentum_r+np.diff(full[0][:,2])/(metric.r[1]-metric.r[0])
    for i in I:
        c = cells[i]
        kw = dict(G=c.gamma_rr,H=c.gamma_thth,alpha=c.alpha,u=np.exp(-2*beta*f.phi[i]),beta=beta,
                  dr_alpha=derivatives.radial["alpha"][i],dr_shift=derivatives.radial["beta"][i],
                  dr_G=derivatives.radial["rr"][i],dr_H=derivatives.radial["thth"][i],dr_phi=phi_r[i])
        parts = [radial_force(s,**kw) for s in bins[i]]
        def densitize(name):
            return c.sqrt_gamma*sum(s.number*getattr(p,name) for s,p in zip(bins[i],parts,strict=True))
        for leg,component in fields.items():
            only = replace(derivatives,radial={key:val if key==component else np.zeros_like(val)
                                              for key,val in derivatives.radial.items()})
            reference = _species_rhs_components(metric,only,legacy.dark_matter,Species.DARK_MATTER,
                                                dphi_t=phi_t,dphi_r=phi_r,beta_dm=coupling)[2][i]
            assert densitize(leg) == pytest.approx(reference,abs=1e-10,rel=0)
        assert densitize("scalar") == pytest.approx(full[4][i],abs=1e-10,rel=0)
        assert densitize("total") == pytest.approx(no_flux[i],abs=1e-10,rel=0)
        assert all(p.angular_metric == 0 for p in parts)
        assert abs(densitize("lapse")) > 1e-5
        if i == I[1]:
            for leg in ("shift","radial_metric","scalar"):
                assert abs(densitize(leg)) > 1e-5
        # The charge-to-inertial-mass distinction is present per stream.
        assert abs(parts[0].scalar/sqrt(1+3*kw["u"])-parts[1].scalar/sqrt(2*kw["u"])) > 1e-8
        print(f"cell {i}: dp_r/dt(S,D)={parts[0].total:.16g},{parts[1].total:.16g}; "
              f"local momentum residual={densitize('total')-no_flux[i]:.3g}")


def test_canonical_angular_metric_force_is_separate():
    from engine.sd_p4_zero_step import radial_force

    stream = Stream(5,"angular","d",0.25,0.0,18.0)
    point = dict(G=4.0,H=9.0,alpha=1.5,u=1.0,beta=-0.04,
                 dr_alpha=0.0,dr_shift=0.0,dr_G=0.0,dr_H=12.0,dr_phi=0.0)
    for sign in (-1,0,1):
        force = radial_force(stream,**(point | {"dr_H":sign*12.0}))
        assert force.angular_metric == sign
        assert force.total == sign


@pytest.mark.parametrize("velocity", (0.31,-0.27))
def test_uniform_p4_face_recovers_legacy_hll_and_particle_number(velocity):
    from engine.matter_system import _metric_arrays, _species_rhs_components, geometry_metric_derivatives, initialize_dust, Species
    from engine.model_constants import BETA_DM, PHI_TODAY, SD_DR_SHARE_TODAY

    g,q,f,m = _empty_dark(*_slice())
    q.a[:],q.b[:],q.X[:],q.alpha[:],q.beta[:] = 1.8,0.7,0.93,0.77,0.13
    f.phi[:] = 0.2
    face = 8
    metric = v55_matter.metric_slice_from_q(g,q)
    cells = _metric_arrays(metric)
    derivatives = geometry_metric_derivatives(metric,lambda a,p:g.cell_derivative_fourth(a,parity=p))
    zeros = np.zeros(g.n)
    legacy = m.copy()
    rho = 0.38
    legacy.dark_matter = initialize_dust(cells,np.full(g.n,rho),np.full(g.n,velocity))
    hll = _species_rhs_components(metric,derivatives,legacy.dark_matter,Species.DARK_MATTER,
                                 dphi_t=zeros,dphi_r=zeros)[0][face]
    I = list(range(face-2,face+2))
    bins = _matched_spatial_bins(f,legacy,cells,I,BETA_DM,PHI_TODAY,SD_DR_SHARE_TODAY)
    legs = evaluate(g,q,f,m,[s for group in bins.values() for s in group],faces=[face])["faces"]
    speed = q.alpha[0]*velocity-q.beta[0]
    direction = 1 if speed > 0 else -1
    donor = face-1 if direction>0 else face
    assert len(legs) == 2 and all(x.donor == donor for x in legs)
    signed = direction*np.sum([x.receiver_delta for x in legs],axis=0)
    np.testing.assert_allclose(signed[1:],hll,rtol=0,atol=1e-10)
    rf = (g.centers[face-1]+g.centers[face])*0.5
    G = 1.8/0.93**2
    volume = sqrt(G)*0.7*rf**2/0.93**2
    u,u0 = np.exp(-2*BETA_DM*np.array([0.2,PHI_TODAY]))
    s,d = (1-SD_DR_SHARE_TODAY)*sqrt((1+3*u)/(1+3*u0)),SD_DR_SHARE_TODAY*sqrt(u/u0)
    rate = volume*speed*rho/sqrt(1-G*velocity**2)/(s+d)
    expected = (rate*s/sqrt(1+3*u),rate*d/sqrt(2*u))
    np.testing.assert_allclose([direction*leg.receiver_delta[0] for leg in legs],expected,atol=1e-12,rtol=0)
    print(f"uniform v={velocity}: max HLL flux residual={max(abs(signed[1:]-hll)):.3g}")


def test_face_uses_averaged_primaries_face_phi_and_limited_number():
    g,q,f,m = _empty_dark(*_slice())
    face = 8
    l,h = face-1,face
    # Deliberately make derived cell means and derived face values different.
    q.a[l],q.a[h] = 1.0,2.0
    q.b[l],q.b[h] = 0.7,1.1
    q.X[l],q.X[h] = 0.8,1.2
    q.alpha[l],q.alpha[h] = 0.7,1.1
    q.beta[l],q.beta[h] = 0.03,0.07
    f.phi[l],f.phi[h] = -0.3,0.9
    S = [Stream(i,"out","d",n,0.9,0.4) for i,n in ((l-1,0.5),(l,1.0),(h,2.0))]
    S += [Stream(i,"in","d",n,-0.9,0.4) for i,n in ((l,1.25),(h,2.0),(h+1,2.5))]
    snap = _signature(g,q,f,m)
    out,inc = evaluate(g,q,f,m,S,faces=[face])["faces"]
    G,H = 1.5,0.9*((g.centers[l]+g.centers[h])/2)**2
    mass = sqrt(2*np.exp(0.08*0.3))
    eps = sqrt(mass**2+0.9**2/G+0.4/H)
    V = sqrt(G)*H
    for leg,sign,N in ((out,1,1.25),(inc,-1,1.75)):
        speed = 0.9*sign*0.9/(G*eps)-0.05
        count = sign*V*speed*N
        np.testing.assert_allclose(leg.receiver_delta,count*np.array([1,mass,eps,sign*0.9]),atol=1e-12,rtol=0)
        np.testing.assert_array_equal(leg.donor_delta,-np.asarray(leg.receiver_delta))
    assert _signature(g,q,f,m) == snap
    # Local extremum has zero slope; a change of species under the same ID is refused.
    peak = [Stream(i,"peak","d",n,0.9,0.4) for i,n in ((l-1,0.5),(l,2.),(h,1.))]
    result, = evaluate(g,q,f,m,peak,faces=[face])["faces"]
    assert result.receiver_delta[0] == pytest.approx(2*V*out.coordinate_speed)
    mismatch = peak[:2] + [Stream(h,"peak","free_s",1.,0.9,0.4)]
    with pytest.raises(ValueError,match="changes species"):
        evaluate(g,q,f,m,mismatch,faces=[face])
    assert _signature(g,q,f,m) == snap


@pytest.mark.parametrize('profile', ('opposed_jump','smooth'))
def test_nonuniform_velocity_face_comparison(profile):
    from engine.matter_system import _metric_arrays, _species_rhs_components, geometry_metric_derivatives, initialize_dust, Species
    from engine.model_constants import BETA_DM, PHI_TODAY, SD_DR_SHARE_TODAY

    g,q,f,m = _empty_dark(*_slice())
    q.a[:],q.b[:],q.X[:],q.alpha[:],q.beta[:] = 1.,1.,1.,1.,0.
    face = 8
    metric = v55_matter.metric_slice_from_q(g,q)
    cells = _metric_arrays(metric)
    derivatives = geometry_metric_derivatives(metric,lambda a,p:g.cell_derivative_fourth(a,parity=p))
    zeros = np.zeros(g.n)
    v = (np.r_[np.full(face,0.3),np.full(g.n-face,-0.2)] if profile=="opposed_jump"
         else np.linspace(0.13,0.35,g.n))
    legacy = m.copy()
    legacy.dark_matter = initialize_dust(cells,np.full(g.n,0.2),v)
    hll = _species_rhs_components(metric,derivatives,legacy.dark_matter,Species.DARK_MATTER,
                                 dphi_t=zeros,dphi_r=zeros)[0][face]
    bins = _matched_spatial_bins(f,legacy,cells,list(range(face-2,face+2)),BETA_DM,PHI_TODAY,SD_DR_SHARE_TODAY)
    legs = evaluate(g,q,f,m,[s for group in bins.values() for s in group],faces=[face])["faces"]
    kinetic = np.sum([np.sign(x.coordinate_speed)*np.asarray(x.receiver_delta[1:]) for x in legs],axis=0)
    assert len(legs) == (4 if profile=="opposed_jump" else 2)
    diff = kinetic-hll
    assert np.all(np.isfinite(diff))
    if profile=="opposed_jump":
        # Both limiters leave the traces unchanged at this jump. For
        # pressureless traces HLL reduces to the same incoming streams.
        np.testing.assert_allclose(kinetic,hll,atol=1e-10,rtol=0)
    # On the smooth profile HLL extrapolates v_r and the kinetic probe
    # carries canonical momenta; record the difference without a gate.
    print(f"{profile}: kinetic minus HLL (mass, energy, momentum): {diff.tolist()}")


def test_face_grazing_is_zero_and_ends_are_refused():
    g,q,f,m = _empty_dark(*_slice())
    q.beta[:] = 0.0
    face = 8
    rest = [Stream(i,"grazing","d",1.,0.,0.5) for i in (face-1,face)]
    assert not evaluate(g,q,f,m,rest,faces=[face])["faces"]
    for end in (0,1,g.n-1,g.n):
        with pytest.raises(ValueError,match="centre or boundary"):
            evaluate(g,q,f,m,rest,faces=[end])


def test_face_limits_canonical_momentum_and_does_not_borrow_other_streams():
    g,q,f,m = _empty_dark(*_slice())
    q.a[:],q.b[:],q.X[:],q.alpha[:],q.beta[:] = 1.,1.,1.,1.,0.
    face = 8
    left = face-1
    streams = [Stream(i,"out","d",n,p,0.) for i,n,p in
               ((left-1,0.25,0.2),(left,1.0,0.6),(face,2.0,0.8))]
    streams += [Stream(i,"in","d",n,p,0.) for i,n,p in
                ((left,0.25,-0.8),(face,1.0,-0.6),(face+1,2.0,-0.2))]
    # If p stayed at the cell centre, these canonical flux ratios would be ±0.6.
    legs = evaluate(g,q,f,m,streams,faces=[face])["faces"]
    assert [x.receiver_delta[3]/x.receiver_delta[0] for x in legs] == pytest.approx([0.7,-0.7])
    # Wrong ID in a needed neighbour is absent, not a sample of this stream.
    from dataclasses import replace
    streams[0] = replace(streams[0],stream_id="other")
    out,inc = evaluate(g,q,f,m,streams,faces=[face])["faces"]
    assert out.receiver_delta[3]/out.receiver_delta[0] == pytest.approx(0.6)
    assert out.receiver_delta[0] == pytest.approx(8.0**2*0.6/sqrt(2+0.6**2))
    assert inc.receiver_delta[3]/inc.receiver_delta[0] == pytest.approx(-0.7)


def test_smooth_face_refinement_is_second_order_on_fixed_face():
    from engine.matter_system import _metric_arrays, _species_rhs_components, geometry_metric_derivatives, initialize_dust, Species
    from engine.model_constants import BETA_DM, PHI_TODAY, SD_DR_SHARE_TODAY

    errors = []
    for n in (24,48,96):
        state = V55ProductionKernel().initialize(resolution=n,r_max=24.,include_radiation=True)
        g,q,f,m = _empty_dark(state.grid,state.geometry.copy(),state.scalars.copy(),state.matter.copy())
        q.a[:],q.b[:],q.X[:],q.alpha[:],q.beta[:] = 1.,1.,1.,1.,0.
        dr = 24/n
        face = round(8/dr)
        assert (g.centers[face-1]+g.centers[face])/2 == 8.
        metric = v55_matter.metric_slice_from_q(g,q)
        cells = _metric_arrays(metric)
        derivatives = geometry_metric_derivatives(metric,lambda a,p:g.cell_derivative_fourth(a,parity=p))
        vel = 0.13+0.22*(np.asarray(g.centers)-0.5)/23
        legacy = m.copy()
        legacy.dark_matter = initialize_dust(cells,np.full(n,0.2),vel)
        zeros = np.zeros(n)
        hll = _species_rhs_components(metric,derivatives,legacy.dark_matter,Species.DARK_MATTER,
                                     dphi_t=zeros,dphi_r=zeros)[0][face]
        bins = _matched_spatial_bins(f,legacy,cells,list(range(face-2,face+2)),BETA_DM,PHI_TODAY,SD_DR_SHARE_TODAY)
        legs = evaluate(g,q,f,m,[s for group in bins.values() for s in group],faces=[face])["faces"]
        assert len(legs)==2 and all(x.donor==face-1 for x in legs)
        errors.append(abs(np.sum([x.receiver_delta[1:] for x in legs],axis=0)-hll))
    errors = np.asarray(errors)
    assert np.all(errors > 1e-12)
    ratios = errors[:-1]/errors[1:]
    assert np.all((3.8 < ratios) & (ratios < 4.2))
    print(f"fixed-face refinement errors (mass, energy, momentum): {errors.tolist()}; ratios: {ratios.tolist()}")


def _named_boundary_slice(edge):
    s = V55ProductionKernel().initialize(resolution=24,r_max=24.0,
                                         include_radiation=True,outer_edge=edge)
    return _empty_dark(s.grid,s.geometry.copy(),s.scalars.copy(),s.matter.copy())


def test_centre_pair_has_even_stresses_and_no_origin_transfer():
    from dataclasses import replace
    from engine.sd_p4_zero_step import _face_trace

    sl = _named_boundary_slice("open_edge")
    radial = Stream(0,"in","d",0.5,-0.2,0.)
    mirror = replace(radial,stream_id="out",p_r=0.2)
    reference = evaluate(*sl,[],centre_open=True)
    got = evaluate(*sl,[radial,mirror],faces=(0,),centre_open=True)
    assert got["faces"] == got["blocked_open"] == ()
    increments = {k:(got["projection"][k]-reference["projection"][k])[0]*KAPPA
                  for k in ("rho","j","pr","pt")}
    G = sl[1].a[0]/sl[1].X[0]**2
    eps = sqrt(2+0.2**2/G)
    assert increments["rho"] == pytest.approx(eps)
    assert increments["j"] == pytest.approx(0.,abs=1e-13)
    assert increments["pr"] == pytest.approx(0.2**2/(G*eps))
    assert increments["pt"] == pytest.approx(0.,abs=1e-13)
    for L2 in (0.,0.4):
        donor = replace(radial,L2=L2)
        neighbour = replace(donor,cell=1,p_r=-0.5)
        stencil = {0:{"in":donor},1:{"in":neighbour}}
        assert _face_trace(stencil,donor,1) == donor
        trace = _face_trace(stencil,donor,1,centre_ghost=True)
        assert trace.p_r == pytest.approx(-0.35)
        assert (trace.number,trace.L2) == (donor.number,donor.L2)
        # Angular support in the first finite cell cannot create an origin leg.
        assert evaluate(*sl,[donor],faces=(0,),centre_open=True)["faces"] == ()


def test_centre_first_interface_matches_legacy_on_matched_traces():
    from engine.matter_system import _metric_arrays, _species_rhs_components, geometry_metric_derivatives, initialize_dust, Species
    from engine.model_constants import BETA_DM, PHI_TODAY, SD_DR_SHARE_TODAY

    g,q,f,m = _named_boundary_slice("open_edge")
    q.a[:],q.b[:],q.X[:],q.alpha[:] = 1.3,0.9,0.95,0.8
    r = np.asarray(g.centers)
    q.beta[:] = -0.014*r
    metric = v55_matter.metric_slice_from_q(g,q)
    cells = _metric_arrays(metric)
    derivatives = geometry_metric_derivatives(metric,lambda arr,p:g.cell_derivative_fourth(arr,parity=p))
    legacy = m.copy()
    legacy.dark_matter = initialize_dust(cells,np.full(g.n,0.3))
    zeros = np.zeros(g.n)
    hll = _species_rhs_components(metric,derivatives,legacy.dark_matter,Species.DARK_MATTER,
                                  dphi_t=zeros,dphi_r=zeros)[0]
    bins = _matched_spatial_bins(f,legacy,cells,(0,1,2),BETA_DM,PHI_TODAY,SD_DR_SHARE_TODAY)
    got = evaluate(g,q,f,m,[s for ss in bins.values() for s in ss],faces=(0,1),centre_open=True)
    assert len(got["faces"]) == 2 and all((leg.face,leg.donor,leg.receiver)==(1,0,1) for leg in got["faces"])
    packet = np.sum([leg.receiver_delta[1:] for leg in got["faces"]],axis=0)
    np.testing.assert_allclose(hll[0],0,rtol=0,atol=0)
    np.testing.assert_allclose(packet,hll[1],rtol=0,atol=1e-10)
    print(f"first interior face matched residual={max(abs(packet-hll[1])):.3g}")


def test_open_edge_outflow_recovers_legacy_and_records_inward_refusal():
    from engine.matter_system import _metric_arrays, _species_rhs_components, geometry_metric_derivatives, initialize_dust, Species
    from engine.model_constants import BETA_DM, PHI_TODAY, SD_DR_SHARE_TODAY

    g,q,f,m = _named_boundary_slice("open_edge")
    q.a[:],q.b[:],q.X[:],q.alpha[:],q.beta[:] = 1.3,0.9,0.95,0.8,0.12
    r = np.asarray(g.centers)
    f.phi[:] = 0.18+0.01*r
    metric = v55_matter.metric_slice_from_q(g,q)
    cells = _metric_arrays(metric)
    derivatives = geometry_metric_derivatives(metric,lambda arr,p:g.cell_derivative_fourth(arr,parity=p))
    zeros = np.zeros(g.n)
    legacy = m.copy()
    legacy.dark_matter = initialize_dust(cells,np.full(g.n,0.3),np.full(g.n,0.31))
    hll = _species_rhs_components(metric,derivatives,legacy.dark_matter,Species.DARK_MATTER,
                                  dphi_t=zeros,dphi_r=zeros)[0][-1]
    i = g.n-1
    bins = _matched_spatial_bins(f,legacy,cells,(i-1,i),BETA_DM,PHI_TODAY,SD_DR_SHARE_TODAY)
    S = [s for group in bins.values() for s in group]
    incoming = Stream(i,"incoming","d",0.1,-0.4,0.)
    initial = _signature(g,q,f,m)
    value = evaluate(g,q,f,m,S+[incoming],faces=(g.n,),centre_open=True)
    out = value["faces"]
    assert len(out)==2 and {x.species for x in out}=={"free_s","d"}
    assert all(x.receiver is None and x.donor==i and x.face==g.n for x in out)
    for leg in out:
        np.testing.assert_array_equal(leg.donor_delta,-np.asarray(leg.receiver_delta))
        assert leg.receiver_delta[0] > 0
    flux = np.sum([x.receiver_delta[1:] for x in out],axis=0)
    np.testing.assert_allclose(flux,hll,rtol=0,atol=1e-10)
    print(f"open-edge outward flux residual={max(abs(flux-hll)):.3g}")
    refused, = value["blocked_open"]
    assert (refused.stream_id,refused.species,refused.cell)==("incoming","d",i)
    assert refused.coordinate_speed < 0 and _signature(g,q,f,m)==initial
    only_incoming = evaluate(g,q,f,m,[incoming],faces=(g.n,),centre_open=True)
    assert only_incoming["faces"]==() and only_incoming["blocked_open"]==(refused,)


def test_open_boundary_mode_refuses_reflecting_wall():
    sl = _named_boundary_slice("lattice_wall")
    with pytest.raises(ValueError,match="reflecting lattice wall"):
        evaluate(*sl,[],faces=(sl[0].n,),centre_open=True)
