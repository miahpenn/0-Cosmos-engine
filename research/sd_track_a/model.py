"""Homogeneous research adapter. No production registration or inferred transfers."""
from dataclasses import dataclass, replace
from math import exp, fsum, hypot, isfinite, sqrt

from research.sd_exchange.resolved import matched


@dataclass(frozen=True)
class Cohort:
    weight: float  # conserved, gravitating comoving number
    q: float       # comoving momentum (zero is the cold limit)


@dataclass(frozen=True)
class Held:
    weight: float
    J: float


@dataclass(frozen=True)
class State:
    background: tuple  # a, H, phi, Pi, baryons, radiation, shear; cosmos units
    held: Held | None = None
    free_s: tuple[Cohort, ...] = ()
    cold_d: tuple[Cohort, ...] = ()
    hot_d: tuple[Cohort, ...] = ()


@dataclass(frozen=True)
class Stage:
    background: tuple
    Jdot: float
    birth_q: float
    birth_rate: float
    power: float
    stone_debit: float
    hot_credit: float
    rho: float
    pressure: float
    sectors: dict  # sector -> (physical density, pressure, scalar source)
    phi_dot: float
    H: float
    a: float

    def ledger(self):
        # Independent signed legs, in physical density/time units.
        return {name: (-self.phi_dot*Q, -3*self.H*(rho+p))
                for name,(rho,p,Q) in self.sectors.items()} | {
                    'scalar_credit': self.phi_dot * fsum(s[2] for s in self.sectors.values()),
                    'held_x2': self.stone_debit/self.a**3,
                    'd_birth_x2': self.hot_credit/self.a**3,
                }


def _require(ok, reason):
    if not ok:
        raise ValueError(reason)


def from_legacy(y, params):
    """A3 comparator only. Not an initializer for a physical held fraction."""
    x = matched(y, params)
    u = exp(-2*params.beta_D*x.phi)
    v = x.a**3
    return State((x.a,x.H,x.phi,x.Pi,x.baryon,x.radiation,x.shear),
                 free_s=(Cohort(v*x.stone/sqrt(1+3*u),0.),),
                 cold_d=(Cohort(v*x.cold/sqrt(2*u),0.),))



def supplied_mixture(y, params, *, held_fraction, J=None):
    """Replace matched legacy matter with an explicit held fraction of its S share."""
    _require(type(held_fraction) in (int,float) and 0<=held_fraction<=1,
             'choose a held fraction explicitly')
    ref=from_legacy(y,params)
    a,_,phi,*_=ref.background
    u=exp(-2*params.beta_D*phi)
    free,=ref.free_s
    if not held_fraction:
        _require(J is None,'unused held action')
        return ref
    from research.sd_x2_held.law import family
    _require(type(J) in (int,float) and isfinite(J) and J>0,'active held bin needs action')
    E,*_=family(J,u)
    held=Held(held_fraction*free.weight*sqrt(1+3*u)/E,J)
    remaining=(replace(free,weight=(1-held_fraction)*free.weight),) if held_fraction<1 else ()
    return replace(ref,held=held,free_s=remaining)

def _moments(group, a, m2, beta_rest):
    rows = []
    _require(type(group) is tuple,'cohorts must be immutable tuples')
    for c in group:
        _require(isinstance(c,Cohort) and isfinite(c.weight) and
                 isfinite(c.q) and c.weight>=0 and c.q>=0,'invalid cohort')
        k = c.q/a
        e = hypot(sqrt(m2), k)
        rho = (c.weight/a**3)*e
        rows.append((rho,rho*(k/e)**2/3,beta_rest*rho*(sqrt(m2)/e)**2))
    return tuple(fsum(row[i] for row in rows) for i in range(3))


def evaluate(cosmos, y, params, *, enabled=False, x2_clock=None,
             retained_legacy_dust=0.):
    """Default is exact legacy delegation. X2 needs an explicit toy/cosmos clock."""
    _require(type(enabled) is bool and retained_legacy_dust == 0,'one owner only')
    if not enabled:
        _require(not isinstance(y,State) and x2_clock is None,'explicit opt-in required')
        return cosmos.cosmos_rhs(y,params)
    _require(type(y) is State and params==cosmos.CosmosParams(),'production ruler and resolved state required')
    a,H,f,t,b,r,z = y.background
    _require(all(map(isfinite,y.background)) and a>0 and min(b,r,z)>=0,'invalid background')
    B = params.beta_D
    u = exp(-2*B*f)
    ms2,md2 = 1+3*u,2*u
    _require(all(isinstance(c,Cohort) and c.q==0 for c in y.cold_d),'cold D must have zero momentum')
    _require(all(isinstance(c,Cohort) and c.q==0 for c in y.free_s),'Track A free S is cold only')
    sectors = {'free_s':_moments(y.free_s,a,ms2,B*3*u/ms2),
               'cold_d':_moments(y.cold_d,a,md2,B),
               'hot_d':_moments(y.hot_d,a,md2,B),
               'held':(0.,0.,0.)}
    Jdot=q=rate=power=debit=credit=0.
    if x2_clock is not None:
        _require(type(x2_clock) in (int,float) and isfinite(x2_clock) and
                 x2_clock>0 and y.held is not None,'X2 requires held matter and a positive test clock')
    if y.held is not None:
        from research.sd_x2_held.law import family
        n,J = y.held.weight,y.held.J
        _require(isfinite(n) and n>0 and isfinite(J) and J>0,'invalid held bin')
        E,w,Eu,P = family(J,u)  # rejects unsupported branch points, no extrapolation
        density = n*E/a**3
        sectors['held'] = (density,0.,(n/a**3)*2*B*u*Eu)
        if x2_clock is not None:
            omega = 2*w
            _require(omega**2>md2,'unresolved X2 propagation')
            q = a*sqrt(omega**2-md2)
            power = n*P*x2_clock
            rate = power/omega
            Jdot = -P*x2_clock/w
            debit = n*w*Jdot
            credit = rate*hypot(q/a,sqrt(md2))
    potential = cosmos.potential(f,params)
    vp = cosmos.dV_dphi(f,params)
    rho = fsum((.5*t*t,potential,b,r,z,*(v[0] for v in sectors.values())))
    p = fsum((.5*t*t,-potential,r/3,z,*(v[1] for v in sectors.values())))
    Q = fsum(v[2] for v in sectors.values())
    dy = (H*a,-.5*(rho+p),t,-3*H*t-vp+Q,-3*H*b,-4*H*r,-6*H*z)
    _require(all(map(isfinite,(*dy,rho,p,Q,q,rate,Jdot,power))),'nonfinite RHS')
    return Stage(dy,Jdot,q,rate,power,debit,credit,rho,p,sectors,t,H,a)


def project_legacy(y, stage, params):
    """Project the matched, cold reference only, including the moving split."""
    _require(y.held is None and not y.hot_d and all(c.q==0 for c in y.free_s),
             'projection is only the cold A3 reference')
    a,H,f,t,*_ = y.background
    u = exp(-2*params.beta_D*f)
    g = 3*u/(1+3*u)
    dg = -2*params.beta_D*g*(1-g)*t
    s,_,qs = stage.sectors['free_s']
    d,_,qd = stage.sectors['cold_d']
    ds,dd = -3*H*s-t*qs,-3*H*d-t*qd
    ap,Hp,fp,tp,bp,rp,zp = stage.background
    return ap,Hp,fp,tp,dd+g*ds+dg*s,bp,rp,zp,(1-g)*ds-dg*s


def midpoint(cosmos, y, params, dt, *, x2_clock=None):
    """Research-only bounded step; one accepted cohort per X2 midpoint birth."""
    _require(isfinite(dt) and dt>0,'positive time step required')

    def advance(origin, st, h):
        kw = {'background':tuple(x+h*k for x,k in zip(origin.background,st.background,strict=True))}
        if origin.held is not None:
            kw['held'] = replace(origin.held,J=origin.held.J+h*st.Jdot)
        if st.birth_rate:
            kw['hot_d'] = origin.hot_d+(Cohort(h*st.birth_rate,st.birth_q),)
        return replace(origin,**kw)

    def rhs(state):
        return evaluate(cosmos,state,params,enabled=True,x2_clock=x2_clock)

    start = rhs(y)
    mid = rhs(advance(y,start,dt/2))
    end = advance(y,mid,dt)
    return end, start, mid, rhs(end)
