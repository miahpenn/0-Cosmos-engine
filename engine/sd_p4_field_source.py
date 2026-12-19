"""Default-off, zero-time reflecting S/D field source.

This isolated producer does not alter the packet roster, native evolution,
wall owner or installed state. The checked legacy action is the sampled
R10 field action on one uniform *coordinate* fine mesh. A prescribed W1
reflecting boundary is not a measured material wall reaction.
"""
from dataclasses import dataclass
import hashlib

import numpy as np
from scipy.interpolate import CubicSpline

CLOCK = "i-w1-face"
_W1 = np.array([3675.,-1225.,441.,-75.])/2816.


def _frozen(x):
    a = np.ascontiguousarray(x, dtype="<f8")
    return np.frombuffer(a.tobytes(), dtype="<f8").reshape(a.shape)


def _check(x, shape, name):
    a = np.asarray(x)
    if a.shape != shape or np.iscomplexobj(a) or not np.isfinite(a).all():
        raise ValueError(f"invalid {name}")
    return _frozen(a)


def _digest(arrays, labels):
    h = hashlib.sha256()
    for label in labels:
        h.update(str(label).encode() + b"\0")
    for a in arrays:
        h.update(repr(a.shape).encode() + b"\0")
        h.update(a.tobytes())
    return h.hexdigest()


@dataclass(frozen=True, slots=True)
class FieldStage:
    """Signed values are extensive unless their name ends in '_point'."""
    stage_id: str
    digest: str
    clock: str
    current_mode: str
    fine_faces: np.ndarray
    coarse_face_indices: tuple
    energy_legs: np.ndarray
    velocity: np.ndarray
    force: np.ndarray
    density_load: np.ndarray
    radial_stress_load: np.ndarray
    tangential_stress_load: np.ndarray
    density_rate: np.ndarray
    energy_storage_rate: np.ndarray
    explicit_geometry_rate: np.ndarray
    stress_storage_offset_rate: np.ndarray
    power_one_hop: np.ndarray
    power_two_hop: np.ndarray
    power_rate_one_hop: np.ndarray
    power_rate_two_hop: np.ndarray
    mirror_current: np.ndarray
    lowered_current: np.ndarray
    lowered_current_rate: np.ndarray
    coarse_density_load: np.ndarray
    coarse_density_rate: np.ndarray
    coarse_power: np.ndarray
    coarse_lowered_current: np.ndarray
    coarse_lowered_current_rate: np.ndarray
    coarse_mirror_current: np.ndarray
    primitive_half_loads: np.ndarray
    primitive_half_rates: np.ndarray
    coarse_primitive_half_loads: np.ndarray
    coarse_primitive_half_rates: np.ndarray
    boundary_field_dH_dcoordinate_wall: float
    exact_discrete_traction_on_wall: float
    moving_width_traction_on_wall: float
    endpoint_legacy_legs: np.ndarray
    endpoint_moving_width_legs: np.ndarray
    w1_face_pressure: float
    wall_traction_on_wall: float
    wall_traction_on_field: float
    physical_wall_owner_measured: bool = False
    evolution: bool = False
    qualification: bool = False

    def virtual_wall_exchange(self, proper_displacement):
        """Prescribed field/wall work pair per signed proper displacement."""
        if not np.isfinite(proper_displacement):
            raise ValueError("finite proper wall displacement required")
        work=self.wall_traction_on_wall*float(proper_displacement)
        return -work,work


def _action_terms(f, r, q, p, N, L, T, medium, *, fixed_kdk_width=None):
    """Pure action evaluation with extensive p; only closed internal links."""
    n = len(r)
    V = (4. * np.pi / 3.) * np.diff(f**3) * L * T * T
    M = V / N
    coeff = N * T * T / L
    k = 4. * np.pi * f[1:-1]**2 / np.diff(r) * np.sqrt(coeff[:-1]*coeff[1:])
    kdk_width=np.diff(f) if fixed_kdk_width is None else fixed_kdk_width
    D = kdk_width**2 / 12. * L**2 / (N**2*M)
    s, d = q.T
    U = s*s/2. + (s**4+6.*s*s*d*d+(d*d-2.*medium)**2)/8.
    Dq = np.diff(q, axis=0)
    z = _K(k, q)
    Dz = D[:, None] * z
    kin = np.sum(p*p, axis=1)/(2.*M)
    pot = N*V*U
    z_energy = .5*np.sum(z*Dz, axis=1)
    stress_link = k*np.sum(Dq*(.5*Dq + np.diff(Dz, axis=0)), axis=1)
    grad = .5*(np.r_[0.,stress_link]+np.r_[stress_link,0.])-z_energy
    density = (kin+pot+grad)/N
    radial = (kin-pot+grad)/N
    tangential = (kin-pot-grad)/N
    v = p/M[:,None]
    force = -z-_K(k,Dz)-(N*V)[:,None]*q*np.c_[1.+.5*s*s+1.5*d*d,-medium+.5*d*d+1.5*s*s]
    kd = np.r_[0.,k]+np.r_[k,0.]
    cross = (-k*(1.+kd[:-1]*D[:-1]+kd[1:]*D[1:]), k[:-1]*k[1:]*D[1:-1])
    local = kin+pot
    hops = []
    for hop,coeff in enumerate(cross,1):
        diff = q[hop:]-q[:-hop]
        endpoint_energy = -.25*coeff*np.sum(diff*diff,axis=1)
        local[:-hop] += endpoint_energy
        local[hop:] += endpoint_energy
        link_power = .5*coeff[:,None]*diff*(v[hop:]+v[:-hop])
        cut = np.zeros((n+1,2), dtype=link_power.dtype)
        for offset in range(1,hop+1):
            cut[offset:offset+len(coeff)] += link_power
        hops.append(cut)
    legs=np.array([kin.sum(),pot.sum(),.5*np.dot(k,np.sum(Dq*Dq,axis=1)),z_energy.sum()])
    return dict(V=V,legs=legs, local=local, density=density,radial=radial,
                tangential=tangential,velocity=v,force=force,hops=hops,
                M=M,k=k,D=D,z=z,kin=kin,pot=pot,z_energy=z_energy)


def _K(k, q):
    t=k[:,None]*np.diff(q,axis=0)
    return np.vstack([-t[:1],t[:-1]-t[1:],t[-1:]])


def _represent(r,f,centre,face):
    """W1 endpoint slopes, borrowing no external geometry samples."""
    grid=np.empty(2*len(r)+1)
    vals=np.empty(grid.shape,dtype=np.result_type(centre,face))
    grid[::2]=f;grid[1::2]=r
    vals[::2]=face; vals[1::2]=centre
    return CubicSpline(grid, vals, bc_type="clamped")


def _bond_integrals(f,r,N,L,T,face_N,face_L,face_T,F):
    if F[0]!=0 or F[-1]!=0:
        raise ValueError("reflecting boundary has no exterior energy posting")
    s=f*f; values=F[1:]/f[1:]**3
    y0=sum(values[i]*np.prod([-s[k+1]/(s[i+1]-s[k+1])
                            for k in range(3) if k!=i]) for i in range(3))
    G=CubicSpline(s,np.r_[y0,values])
    # One smooth off-base extension, also used for complex variations.
    # On a conformally flat slice this is precisely the 1/X convention.
    interp_N=_represent(r,f,N,face_N)
    inv_L=_represent(r,f,1./L,1./face_L)
    inv_T=_represent(r,f,1./T,1./face_T)
    interp_L=lambda x:1./inv_L(x)
    interp_T=lambda x:1./inv_T(x)
    nodes,w=np.polynomial.legendre.leggauss(16)
    def integ(a,b):
        d=(b-a)*.5
        x=(a+b)[:,None]*.5+d[:,None]*nodes
        nn,ll,tt=interp_N(x),interp_L(x),interp_T(x)
        if min(np.min(nn.real),np.min(ll.real),np.min(tt.real))<=0:
            raise ValueError("nonpositive reconstructed face metric")
        # F = N² (4πR²/L) j_r; q_odd continuation uses F/r³.
        j=ll*x*G(x*x)/(4.*np.pi*tt**2*nn**2)
        V=4.*np.pi*x*x*ll*tt**2
        P=(x*tt)**3
        return d*((V*j)@w),d*((P*j)@w)
    a,ap=integ(f[:-1],r);b,bp=integ(r,f[1:])
    return a+b,np.column_stack([ap,bp])


def _mirror_integrals(f,r,p,q,L,T,face_L,face_T):
    d=np.gradient(q,f[1]-f[0],axis=0)
    d[0]=(q[1]-q[0])/(2.*(f[1]-f[0]))
    inc=-np.sum(p*d,axis=1)
    # Independent mirror convention: constant lowered current on each
    # fine cell, scoped to that cell, with proper measure represented
    # by the same cell's sampled metric factor.
    baseV=(4.*np.pi/3.)*np.diff(f**3)*L*T*T
    prim0=.25*(r**4-f[:-1]**4)*T**3/baseV
    prim1=.25*(f[1:]**4-r**4)*T**3/baseV
    return inc, inc[:,None]*np.column_stack([prim0,prim1])


def prepare_field_stage(q, p, *, radius, lapse, radial_scale, angular_scale,
                        face_lapse, face_radial_scale, face_angular_scale,
                        coarse_face_indices, medium, stage_id, clock,
                        metric_log_rates, face_metric_log_rates,
                        enabled=False, bond_momentum=False):
    """Return an immutable zero-time receipt; no advancement or owner inference.

    Metric rates are logs of (lapse, radial scale, angular scale, medium)
    at fine centres, and logs of the first three at fine faces. They must
    be explicitly supplied, including zeros for a fixed metric. Face lapse
    at the reflecting wall is the W1-normalized actual lapse; no last-
    centre substitution. The input coordinate time is this wall time.
    """
    if enabled is not True or type(bond_momentum) is not bool:
        raise ValueError("explicit reflecting-field opt-in required")
    if clock!=CLOCK or type(stage_id) is not str or not stage_id.strip():
        raise ValueError("stage identity and W1-face clock required")
    if not np.isfinite(radius) or radius<=0 or not np.isfinite(medium) or medium<=0:
        raise ValueError("bad reference radius or medium")
    qq=np.asarray(q)
    if qq.ndim!=2 or qq.shape[1]!=2 or len(qq)<8:
        raise ValueError("expected two canonical fields on at least eight cells")
    n=len(qq)
    q,p=_check(q,(n,2),"q"),_check(p,(n,2),"p")
    N,L,T=[_check(x,(n,),k) for x,k in zip((lapse,radial_scale,angular_scale),("N","L","T"),strict=True)]
    fn,fl,ft=[_check(x,(n+1,),k) for x,k in zip((face_lapse,face_radial_scale,face_angular_scale),("face N","face L","face T"),strict=True)]
    centre_log=_check(metric_log_rates,(4,n),"centre rates")
    face_log=_check(face_metric_log_rates,(3,n+1),"face rates")
    if any(min(x)<=0 for x in (N,L,T,fn,fl,ft)) or fn[-1]!=1. or face_log[0,-1]!=0.:
        raise ValueError("positive metric and exact normalized wall-lapse value/rate required")
    if type(coarse_face_indices) is not tuple or any(type(i) is not int for i in coarse_face_indices):
        raise ValueError("coarse cuts must be exact integer fine-face indices")
    cuts=coarse_face_indices
    if len(cuts)<2 or cuts[0]!=0 or cuts[-1]!=n or any(y-x<=0 for x,y in zip(cuts,cuts[1:])):
        raise ValueError("invalid contiguous coarse support")
    f=np.arange(n+1)*float(radius)/n
    r=(f[:-1]+f[1:])*.5
    E=_action_terms(f,r,q,p,N,L,T,medium)
    e=1j*1e-19
    n1,l1,t1,u1=[a*np.exp(e*b) for a,b in zip((N,L,T,medium),centre_log,strict=True)]
    fn1,fl1,ft1=[a*np.exp(e*b) for a,b in zip((fn,fl,ft),face_log,strict=True)]
    q1=q+e*E['velocity'];p1=p+e*E['force']
    dyn=_action_terms(f,r,q1,p1,N,L,T,medium)
    met=_action_terms(f,r,q,p,n1,l1,t1,u1)
    all_rate=_action_terms(f,r,q1,p1,n1,l1,t1,u1)
    H1,H2=E['hops'];P=np.sum(H1+H2,axis=1)
    P1,P2=[h.imag/e.imag for h in all_rate['hops']]
    if max(abs(dyn['local'].imag/e.imag+np.diff(P)))>2e-9:
        raise ArithmeticError("same-action signed bond power failed")
    density_rate=all_rate['density'].imag/e.imag
    storage_rate=all_rate['local'].imag/e.imag
    explicit=met['local'].imag/e.imag
    offset=density_rate-(storage_rate-E['local']*centre_log[0])/N
    mirror,mirrorP=_mirror_integrals(f,r,p,q,L,T,fl,ft)
    if bond_momentum:
        current,prim=_bond_integrals(f,r,N,L,T,fn,fl,ft,P)
        # That velocity/coefficients variation is from the declared action
        # at this stage, not a time step or reuse of archived flux.
        rt,pd=_bond_integrals(f,r,n1,l1,t1,fn1,fl1,ft1,np.sum(all_rate['hops'][0]+all_rate['hops'][1],axis=1))
    else:
        current,prim=mirror,mirrorP
        rt,pd=_mirror_integrals(f,r,p1,q1,l1,t1,fl1,ft1)
    rate=rt.imag/e.imag;prate=pd.imag/e.imag
    c0=np.asarray(cuts[:-1])
    reduce=lambda y:np.add.reduceat(y,c0,axis=0)
    def half_reduce(y):
        flat=y.reshape(-1)
        return np.asarray([[flat[2*i:i+j].sum(),flat[i+j:2*j].sum()]
                           for i,j in zip(cuts,cuts[1:])])
    # Apply the variation to the same discrete action: keep all centres
    # and internal cuts fixed. This is coordinate endpoint work only.
    end=f.astype(complex);end[-1]+=e
    legacy_legs=_action_terms(end,r,q,p,N,L,T,medium,fixed_kdk_width=np.diff(f))['legs'].imag/e.imag
    moving_width_legs=_action_terms(end,r,q,p,N,L,T,medium)['legs'].imag/e.imag
    endpoint=float(np.sum(legacy_legs))
    # Keep the declared W1 face reconstruction distinct from the
    # exact discrete endpoint variation above. W1 is zero-slope; there
    # is no exterior energy flux, but a nonzero radial pressure.
    qw=_W1@q[-1:-5:-1]
    piw=_W1@(p/E['V'][:,None])[-1:-5:-1]
    sw,dw=qw
    Uw=sw*sw/2.+(sw**4+6.*sw*sw*dw*dw+(dw*dw-2.*medium)**2)/8.
    Pr=float(.5*(piw@piw)-Uw)
    traction=float(4.*np.pi*(radius*ft[-1])**2*fn[-1]*Pr)
    dg=_digest((q,p,N,L,T,fn,fl,ft,centre_log,face_log),(
        stage_id,clock,radius,medium,cuts,bond_momentum))
    arrays=(f,E['legs'],E['velocity'],E['force'],E['density'],E['radial'],E['tangential'],
        density_rate,storage_rate,explicit,offset,H1,H2,P1,P2,mirror,current,rate,
        reduce(E['density']),reduce(density_rate),P[list(cuts)],reduce(current),reduce(rate),
        reduce(mirror),prim,prate,half_reduce(prim),half_reduce(prate))
    a=list(map(_frozen,arrays))
    return FieldStage(stage_id,dg,clock,"arm-c-bond" if bond_momentum else "mirror",a[0],cuts,
        *a[1:],boundary_field_dH_dcoordinate_wall=endpoint,
        exact_discrete_traction_on_wall=-endpoint/fl[-1],
        moving_width_traction_on_wall=-float(np.sum(moving_width_legs))/fl[-1],
        endpoint_legacy_legs=_frozen(legacy_legs),endpoint_moving_width_legs=_frozen(moving_width_legs),w1_face_pressure=Pr,
        wall_traction_on_wall=traction,wall_traction_on_field=-traction)
