"""Fixed continuum source check via the existing F23 equations/Jacobian.

Manufactured signed sources are independent of the discrete operator. This
is a small elliptic algebra check, not Action/shift, matter or time evolution.
"""
import numpy as np
from engine.sd_p4_weak_shift.geometry_solver import equations,jacobian
from .candidate import R,control,closed5
from .audit import _profile,FIVE_SEVENTHS

def check(m,op):
    r=(np.arange(m)+.5)*R/m;t=r/R
    x,d,dd=_profile(r,"polynomial",.01)
    n,dn,ddn=_profile(r,"polynomial",-.015)
    A=.01*(t*t-FIVE_SEVENTHS*t**4)
    dA=.01*(2*t-4*FIVE_SEVENTHS*t**3)/R
    X,N=1+x,1+n; K=-.2; Kd=.1
    rho=(4*X*(dd+2*d/r)-6*d*d+2*K*K/3-1.5*A*A)/2
    j=dA+3*A*(1/r-d/X)
    Q=(X**2*(ddn+(2/r-d/X)*dn)+Kd)/N
    pressure=(2*(Q-K*K/3-1.5*A*A)-rho)/3
    src=np.array([rho,j,pressure,pressure])
    exact=np.r_[x,A,K,n,Kd]
    ops=op(m)
    init=np.max(np.abs(equations(exact,src,ops)))
    # Independent prescribed perturbation to the initial guess, not a fitting knob.
    z=exact+np.r_[1e-5*(1-t*t)**2,1e-5*t*t*(1-t*t)**2,2e-5,-1e-5*(1-t*t)**2,-2e-5]
    for _ in range(5):
        z=z-np.linalg.solve(jacobian(z,src,ops),equations(z,src,ops))
    return dict(initial_residual=float(init),
                solved_residual=float(np.abs(equations(z,src,ops)).max()),
                max_error=float(np.abs(z-exact).max()),K_error=float(z[2*m]-K))

if __name__=="__main__":
    import json
    print(json.dumps({str(m):{name:check(m,op) for name,op in (("control",control),("candidate",closed5))} for m in (32,64,128)},indent=2))
