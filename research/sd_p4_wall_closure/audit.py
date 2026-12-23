"""Manufactured continuum check; no nonlinear solve, fixture or time step."""
import json
import numpy as np
from .candidate import R, control, closed5, extension, NODES, POWERS

def _profile(r, kind, amplitude):
    t = r/R
    if kind == "polynomial":
        x = amplitude*(1-t*t)**3
        d = -6*amplitude*t*(1-t*t)**2/R
        dd = amplitude*(-6*(1-t*t)**2+24*t*t*(1-t*t))/R**2
    elif kind == "cosine":
        x = amplitude*(1+np.cos(np.pi*t))
        d = -amplitude*np.pi*np.sin(np.pi*t)/R
        dd = -amplitude*np.pi**2*np.cos(np.pi*t)/R**2
    elif kind == "lean":
        x = amplitude*(1-t*t)
        d = -2*amplitude*t/R
        dd = np.full_like(r,-2*amplitude/R**2)
    else:
        raise ValueError(kind)
    return x,d,dd

def check(m, op, kind, sign):
    h = R/m
    r = (np.arange(m)+.5)*h
    D1,D2,DA,face = op(m)
    x,d,dd = _profile(r,kind,sign*.01)
    n,dn,ddn = _profile(r,kind,-sign*.015)
    X,N = 1+x,1+n
    t = r/R
    # Nonzero A at the wall with A'(R)=-3A(R)/R: r³ A has zero wall slope.
    A = sign*.01*(t*t-FIVE_SEVENTHS*t**4)
    dA = sign*.01*(2*t-4*FIVE_SEVENTHS*t**3)/R
    K = -.2
    # Exact continuum source terms, not fitted to the discrete stencils.
    rho = (4*X*(dd+2*d/r)-6*d*d+2*K*K/3-1.5*A*A)/2
    j = dA+3*A*(1/r-d/X)
    # CMC manufactured reaction Q, with a fixed Kdot; no matter EOS assertion.
    Kdot = .1
    Q = (X**2*(ddn+(2/r-d/X)*dn)+Kdot)/N
    dx = D1@x
    H = 4*X*(D2@x+2*dx/r)-6*dx*dx+2*K*K/3-1.5*A*A-2*rho
    M = DA@A+3*A*(1/r-dx/X)-j
    C = X**2*(D2@n+(2/r-dx/X)*(D1@n))-N*Q+Kdot
    vals = dict(H=H,M=M,CMC=C)
    mx = lambda a: float(np.max(np.abs(a)))
    return dict(outer4={k:mx(v[-4:]) for k,v in vals.items()},
                outer2={k:mx(v[-2:]) for k,v in vals.items()},
                interior={k:mx(v[:-2]) for k,v in vals.items()},
                face_x=abs(float(face@x)),face_n=abs(float(face@n)),
                wall_slope=0. if kind!="lean" else -2*sign*.01/R)

FIVE_SEVENTHS=5/7

def conditioning(m,op):
    h=R/m;r=(np.arange(m)+.5)*h
    D1,D2,DA,face=op(m)
    L=R**2*(D2+2/r[:,None]*D1)
    border=np.block([[L,np.ones((m,1))],[face[None,:],np.zeros((1,1))]])
    ev=np.linalg.eigvals(L)
    return dict(ghost_l1=[float(sum(abs(x) for x in extension(z))) for z in (0,.5,1.5)] if op is closed5 else None,
                effective_D2_l1=float(h*h*np.linalg.norm(D2[-2:],ord=np.inf)),
                bordered_condition=float(np.linalg.cond(border)),
                max_real_eigenvalue=float(ev.real.max()),
                max_abs_imaginary=float(np.abs(ev.imag).max()))
def audit():
    result={}
    for m in (32,64,128,256):
        result[str(m)]={}
        for name,op in (("control",control),("candidate",closed5)):
            d={f"{k}:{s:+}":check(m,op,k,s) for k in ("polynomial","cosine","lean") for s in (1,-1)}
            d["conditioning"]=conditioning(m,op)
            result[str(m)][name]=d
    return result
if __name__=="__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
