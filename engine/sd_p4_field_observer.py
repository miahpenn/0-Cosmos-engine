"""Opt-in native reflecting field observer. No installs, commits or steps."""
from copy import deepcopy
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.interpolate import CubicSpline

from . import lattice_wall as wall
from . import sd_p4_scalar_wall as scalar_wall
from .native_geometry import (
    native_bssn_constraints, native_cmc_explicit_metric_rhs,
    native_lambda_l2_rhs, native_lambda_l3_rhs, native_primary_l2_rhs,
    native_primary_l3_rhs,
)
from .sd_p4_field_source import CLOCK, _check, _frozen, prepare_field_stage


@dataclass(frozen=True, slots=True)
class ReflectingObservation:
    producer: object
    source_convention: str
    point_source: object
    field_rate: object
    geometry_rate: object
    native: object
    independent: object
    Hdot_native: np.ndarray
    Hdot_independent: np.ndarray
    Hdot_readback_sensitivity: np.ndarray
    CMC_rate_residual: np.ndarray
    mirror_M: np.ndarray
    wall_outward_traction: float
    wall_endpoint_traction: float
    signed_input_wall_lapse_rate: float
    scalar_wall_posting: object | None
    status: str
    physical_wall_owner_measured: bool = False
    independent_action_M_scored: bool = False
    signed_GJ_scored: bool = False
    evolution: bool = False
    qualified: bool = False


def _map(values):
    return MappingProxyType({k:_frozen(v) for k,v in values.items()})


def _stage_scalars(grid, y, boundary):
    r=np.asarray(grid.centers)
    centre=(9.*y[0]-y[1])/8.
    return CubicSpline(np.r_[0.,r,grid.r_max],np.r_[centre,y,boundary],bc_type='clamped')


def _projection(f,cuts,records):
    """Coordinate-volume moment fit, with locked weighted shell amounts.

    The caller applies X³ to convert the reconstructed coordinate averages
    to physical density on the conformally flat base. No fitted repair.
    """
    m=cuts[1]-cuts[0]
    if m<4 or any(b-a!=m for a,b in zip(cuts,cuts[1:])):
        raise ValueError("regular cubic projection needs >=4 equal fine cells per coarse shell")
    N=len(cuts)-1
    left,right=f[:-1],f[1:]
    r0=.5*(f[np.asarray(cuts[:-1])]+f[np.asarray(cuts[1:])])
    H=f[cuts[1]]-f[cuts[0]]
    nodes,w=np.polynomial.legendre.leggauss(13)
    x=.5*(left+right)[:,None]+.5*(right-left)[:,None]*nodes
    rc=np.repeat(r0,m)[:,None]
    u=(x*x-rc*rc)/(rc*H+H*H/4.)
    basis=np.polynomial.legendre.legvander(u,3)
    vflat=4.*np.pi/3.*np.diff(f**3)
    shape=(N,m)
    wf=vflat.reshape(shape)
    res={}
    for key,amt,odd in records:
        samples=basis*(x/rc)[:,:,None] if odd else basis
        B=(np.sum((w*x*x)[:,:,None]*samples,axis=1)/np.sum(w*x*x,axis=1)[:,None]).reshape(N,m,4)
        point=np.polynomial.legendre.legvander([0.],3)[0]
        target=np.asarray(amt).reshape(shape)
        Q,R=np.linalg.qr(B*np.sqrt(wf)[:,:,None])
        co=np.linalg.solve(R,np.einsum('nmk,nm->nk',Q,target/np.sqrt(wf))[...,None])[...,0]
        measure=np.einsum('nm,nmk->nk',wf,B)
        co[:,0]+=(target.sum(1)-np.einsum('nk,nk->n',measure,co))/measure[:,0]
        if max(abs(target.sum(1)-np.einsum('nk,nk->n',measure,co)))>2e-12:
            raise ArithmeticError("detached source moment was not retained")
        res[key]=co@point
    return res


def observe(grid, geometry, q, p, *, stage_id, medium, source_scale,
            lapse_log_rate, wall_X, wall_X_log_rate, curvature_K_rate,
            enabled=False, bond_momentum=False, post_wall_traction=False,
            wall_proper_displacement=None):
    """One read-only field-only stage, no fit/solve of the supplied geometry.

    The caller supplies the CMC K rate and a wall-time lapse tangent, not a
    secant or a missing-owner substitution. Only the conformally flat
    zero-shift initial chart is supported. The vendor comparator and native
    evaluator see the exact same bound producer source. This receipt does
    not certify independent action M, G-J, or an external wall reaction.
    """
    if enabled is not True or type(bond_momentum) is not bool or type(post_wall_traction) is not bool:
        raise ValueError("explicit reflecting observer opt-in required")
    if post_wall_traction:
        dl=np.asarray(wall_proper_displacement)
        if dl.shape!=() or dl.dtype.kind not in "iuf" or not np.isfinite(dl):
            raise ValueError("supply a finite scalar proper wall displacement")
        dl=float(dl)
    elif wall_proper_displacement is not None:
        raise ValueError("wall displacement requires explicit wall-traction opt-in")
    if type(grid) is not wall.LatticeNativeWallGrid or grid.clock!=CLOCK:
        raise ValueError("requires the native W1-face lattice-wall chart")
    if (not np.isfinite(source_scale) or source_scale<=0 or not np.isfinite(wall_X)
        or wall_X<=0 or not np.isfinite(wall_X_log_rate) or not np.isfinite(curvature_K_rate)):
        raise ValueError("explicit finite source normalization and wall/gauge data required")
    if np.any(geometry.beta!=0.) or np.any(geometry.B!=0.) or np.any(geometry.a!=1.) or np.any(geometry.b!=1.):
        raise ValueError("field-only observer requires conformally flat zero-shift geometry")
    if not np.all(geometry.K==geometry.K[0]):
        raise ValueError("expected CMC profile")
    if abs(wall.w1_face_lapse(geometry.alpha)-1.)>4*np.finfo(float).eps:
        raise ValueError("input lapse is not W1-face normalized")
    qshape=np.shape(q)
    if len(qshape)!=2 or qshape[1]!=2 or qshape[0]%grid.n or qshape[0]//grid.n<4:
        raise ValueError("fine action cells must be nested into the native geometry")
    n=qshape[0]
    g=deepcopy(geometry)
    native_grid=wall.bind(grid,g)
    cuts=tuple(range(0,n+1,n//grid.n))
    f=np.arange(n+1)*float(grid.r_max)/n
    r=.5*(f[:-1]+f[1:])
    N=_stage_scalars(grid,g.alpha,1.); X=_stage_scalars(grid,g.X,wall_X)
    dlogN=_check(lapse_log_rate,(grid.n,),"lapse log tangent")
    # W1 is a linear face functional. Its signed tangent need not be
    # positive and must be zero for the normalized clock. Check the
    # caller's alpha-dot operands before imposing a spline face value.
    w1_terms=(np.array([3675.,-1225.,441.,-75.])/2816.)*(g.alpha*dlogN)[-1:-5:-1]
    if not np.all(np.isfinite(w1_terms)):
        raise ValueError("nonfinite signed W1-face lapse tangent")
    signed_face_rate=float(np.sum(w1_terms))
    roundoff=16.*np.finfo(float).eps*np.sum(abs(w1_terms))
    if abs(signed_face_rate)>roundoff:
        raise ValueError("signed W1-face lapse tangent is not zero")
    dlogN=_stage_scalars(grid,dlogN,0.)
    native_metric=native_cmc_explicit_metric_rhs(native_grid,g)
    # Input wall metric-rate declarations: W1a conformally flat base and
    # W1b tracefree shear regularity. Home-orbit rates are not substituted.
    # The stored shape interpolates the actual native a/X and b/X rates.
    last4=(np.asarray(grid.centers)**3*g.Aa)[-1:-5:-1]
    Aa_face=float(np.dot((3675,-1225,441,-75),last4)/(2816.*grid.r_max**3))
    lin_L=.5*native_metric['a']/g.a-native_metric['X']/g.X
    lin_T=.5*native_metric['b']/g.b-native_metric['X']/g.X
    dtL=_stage_scalars(grid,lin_L,-Aa_face-wall_X_log_rate)
    dtT=_stage_scalars(grid,lin_T,.5*Aa_face-wall_X_log_rate)
    face_N=N(f)
    face_n_rate=dlogN(f)
    if abs(face_N[-1]-1.)>4*np.finfo(float).eps or abs(face_n_rate[-1])>4*np.finfo(float).eps:
        raise ArithmeticError("W1 reconstructed boundary value/rate mismatch")
    face_N[-1]=1.; face_n_rate[-1]=0.
    face_L=1./X(f)
    stage=prepare_field_stage(q,p,radius=grid.r_max,lapse=N(r),radial_scale=1./X(r),angular_scale=1./X(r),
        face_lapse=face_N,face_radial_scale=face_L,face_angular_scale=1./X(f),
        coarse_face_indices=cuts,medium=medium,stage_id=stage_id,clock=CLOCK,
        metric_log_rates=np.vstack([dlogN(r),dtL(r),dtT(r),np.zeros(n)]),
        face_metric_log_rates=np.vstack([face_n_rate,dtL(f),dtT(f)]),
        enabled=True,bond_momentum=bond_momentum)
    src=_projection(f,cuts,
        [('rho',stage.density_load,False),('j',stage.lowered_current,True),
         ('mirror',stage.mirror_current,True),('pr',stage.radial_stress_load,False),
         ('pt',stage.tangential_stress_load,False),('rho_dot',stage.density_rate,False),
         ('j_dot',stage.lowered_current_rate,True)])
    W=source_scale*g.X**3
    for k in ('rho','j','mirror','pr','pt'):src[k]*=W
    for k,base in [('rho_dot','rho'),('j_dot','j')]:
        src[k]=W*src[k]+3.*native_metric['X']/g.X*src[base]
    kappa=8.*np.pi
    l2=native_primary_l2_rhs(native_grid,g)
    l3=native_primary_l3_rhs(native_grid,g)
    da=l2['Aa']+l3['Aa']-2.*kappa/3.*g.alpha*(src['pr']-src['pt'])
    dK=np.full(grid.n,float(curvature_K_rate))
    cmc_rhs=l2['K']+l3['K']+.5*kappa*g.alpha*(src['rho']+src['pr']+2.*src['pt'])
    dlam=native_lambda_l2_rhs(native_grid,g,lambda_m=2.)+native_lambda_l3_rhs(native_grid,g)-2.*kappa*g.alpha*src['j']/g.a
    direction=dict(native_metric,Aa=da,K=dK,Lambda=dlam)
    def read(state,rho,j):
        from .v55_pirk_adapter import geometry_constraints
        ng=wall.bind(grid,state)
        u=native_bssn_constraints(ng,state,rho=rho,radial_momentum_source=j,kappa=kappa)
        v=geometry_constraints(ng,state)
        other=dict(H=v['hamiltonian']-2.*kappa*rho,M=v['momentum']-kappa*j)
        return u,other
    u,v=read(g,src['rho'],src['j'])
    mirror=u['M_geometry']-kappa*src['mirror']
    def perturb(e):
        a=deepcopy(g)
        for k,vv in direction.items():
            getattr(a,k)[:]+=e*vv
        left,right=read(a,src['rho']+e*src['rho_dot'],src['j']+e*src['j_dot'])
        return np.vstack([left['H'],right['H']])
    def fd(h):return (perturb(h)-perturb(-h))/(2.*h)
    coarse=fd(2.**-8);fine=fd(2.**-9)
    out=(4.*fine-coarse)/3.
    wall_row=None
    if post_wall_traction:
        field_work,wall_work,readback=scalar_wall.scalar_wall_exchange(stage,dl,wall_radial_scale=float(face_L[-1]),enabled=True)
        expected=stage.exact_discrete_traction_on_wall*dl
        if (not np.isfinite(expected) or float(wall_work)!=expected or float(field_work)!=-expected
            or readback["posted_force"]!=stage.exact_discrete_traction_on_wall
            or readback["clock"]!=stage.clock or readback["posted_once"] is not True):
            raise ArithmeticError("invalid fixed-h scalar wall posting")
        # This is a signed virtual-displacement witness, not a wall
        # update. Never call stage.virtual_wall_exchange() here.
        wall_row=MappingProxyType(dict(field_work=float(field_work),wall_work=float(wall_work),
            proper_displacement=dl,posted_force=readback["posted_force"],clock=readback["clock"],
            endpoint_legs=stage.endpoint_legacy_legs,w1_face_readback=readback["w1_face_traction"],
            moving_width_readback=readback["moving_width_force"]))
    return ReflectingObservation(stage,'conservative coordinate-volume cubic, odd lowered current',
        _map(src),_map({'q':stage.velocity,'p':stage.force}),_map(direction),
        _map(u),_map(v),_frozen(out[0]),_frozen(out[1]),_frozen(fine-coarse),
        _frozen(cmc_rhs-dK),_frozen(mirror),stage.wall_traction_on_wall,
        stage.exact_discrete_traction_on_wall,signed_face_rate,wall_row,"HOLD_INDEPENDENT_GJ_AND_WALL_OWNER_UNSCORED")
