"""Patch B. Opt-in one-bin homogeneous RHS. No integrator or engine registration."""
from dataclasses import dataclass, astuple
from math import exp, sqrt, isfinite

@dataclass(frozen=True)
class Population:
    a: float
    H: float
    phi: float
    Pi: float
    stone: float          # excess over the sea, cosmos density units
    hot: float
    cold: float
    baryon: float
    radiation: float
    shear: float
    J: float
    q: float              # fixed comoving momentum of this single birth cohort

@dataclass(frozen=True)
class Powers:
    # Frozen density/time inputs. No inferred release, capture or cooling efficiencies.
    emitted: float = 0.
    returned: float = 0.
    to_cold: float = 0.

def sea_law(J,u):
    """Reference E, dE/dJ, dE/du. J units absorb constant normalization."""
    w = sqrt(1+3*u)
    return J*w,w,1.5*J/w

def matched(y,p,J=1.,q=1.):
    """Replace the entire represented share. Only defined on the production split."""
    a,H,f,t,c,b,r,z,s = y
    u,u0 = exp(-2*p.beta_D*f),exp(-2*p.beta_D*.179055)
    st = (1-p.dr_share_today)*sqrt((1+3*u)/(1+3*u0))
    dr = p.dr_share_today*sqrt(u/u0)
    stone = (c+s)*st/(st+dr)
    cold = (c+s)*dr/(st+dr)
    if abs(c-(cold+stone*3*u/(1+3*u)))>1e-18+1e-12*abs(c):
        raise ValueError('off the production share manifold')
    return Population(a,H,f,t,stone,0.,cold,b,r,z,J,q)

def rhs(cosmos,y,p,*,enabled=False,powers=Powers(),law=sea_law,retained_dust=0.):
    """Default delegates unchanged. Enabled calls accept only Population, never legacy dust."""
    if retained_dust!=0 or type(enabled) is not bool:
        raise ValueError('full replacement only, explicit boolean switch')
    if not enabled:
        if isinstance(y,Population) or powers!=Powers() or law is not sea_law:
            raise ValueError('resolved inputs require opt-in')
        return cosmos.cosmos_rhs(y,p)
    if not isinstance(y,Population) or p!=cosmos.CosmosParams():
        raise ValueError('production parameters and resolved state required')
    if not all(map(isfinite,astuple(y)+astuple(powers))):
        raise ValueError('nonfinite')
    a,H,f,t,s,h,c,b,r,z,J,q = astuple(y)
    out,inc,cool = astuple(powers)
    if min(s,h,c,b,r,z,out,inc,cool)<0 or min(a,J,q)<=0:
        raise ValueError('invalid state or power')
    if (not h and (inc or cool)) or (not s and (out or inc)):
        raise ValueError('empty donor or absent stone bin')
    B = p.beta_D
    u = exp(-2*B*f)
    E,w,Eu = law(J,u)
    if not all(map(isfinite,(E,w,Eu))) or min(E,w)<=0:
        raise ValueError('invalid family point')
    beta_st = 2*B*u*Eu/E
    # m_D^2=2u. q is immutable. Other birth momenta require separate cohorts.
    k2 = (q/a)**2
    ph = h*k2/(3*(2*u+k2))
    qs,qh,qc = beta_st*s,B*(h-3*ph),B*c
    transfer = inc-out
    ds = -3*H*s-qs*t+transfer
    dh = -3*H*(h+ph)-qh*t-transfer-cool
    dc = -3*H*c-qc*t+cool
    dJ = transfer*E/(s*w) if s else 0.
    # Full sea floor is in potential exactly once. No separate pocket force.
    v = cosmos.potential(f,p)
    vp = cosmos.dV_dphi(f,p)
    rho = .5*t*t+v+s+h+c+b+r+z
    pressure = .5*t*t-v+ph+r/3+z
    dt = -3*H*t-vp+qs+qh+qc
    dy = Population(H*a,-.5*(rho+pressure),t,dt,ds,dh,dc,-3*H*b,-4*H*r,-6*H*z,dJ,0.)
    if not all(map(isfinite,astuple(dy)+(rho,pressure,ph))):
        raise ValueError('nonfinite rhs')
    return dy,dict(rho=rho,pressure=pressure,hot_pressure=ph,
                   stone_charge=qs,hot_charge=qh,cold_charge=qc,
                   stone_transfer=transfer,hot_transfer=-transfer-cool,cold_transfer=cool)

def project(y,d,p):
    """Only for the sea-law, zero-hot comparison. Include the moving-share derivative."""
    if y.hot or d.hot:
        raise ValueError('no hot slot in reference')
    u = exp(-2*p.beta_D*y.phi)
    g = 3*u/(1+3*u)
    dg = -2*p.beta_D*g*(1-g)*y.Pi
    return (d.a,d.H,d.phi,d.Pi,d.cold+g*d.stone+dg*y.stone,
            d.baryon,d.radiation,d.shear,(1-g)*d.stone-dg*y.stone)
