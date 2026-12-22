"""Unexecuted weak shift subproblem for source review. No archive I/O or driver."""
import numpy as np
from .scaling_proposal import scaled_candidate
from scipy.sparse.linalg import splu
from .action import Action

def candidate(q,v,N,X,u,beta,m,unit,R=12.,*,scaled=False,audit=None):
    # Conditional on an isotropic trial geometry L=T=1/X, piecewise constant.
    # unit is the multiplier of the action current in the gravitational equation.
    n=len(N)
    if n%m or R!=12. or unit<=0 or not np.isfinite(unit):
        raise ValueError('grid or coupling')
    if q.shape!=(n,2) or v.shape!=q.shape or not np.isfinite([q,v]).all():
        raise ValueError('datum')
    t=Action(R,N,1/X,1/X,u,np.zeros(m),beta,order=16)
    r=t.r
    # S=r F and dF/dr share the exact same grid and coefficients.
    df=t.shift_df
    coeff=(2/3)*t.w*r**2/t.N
    K=(df.T@df.multiply(coeff[:,None])).toarray()
    lu=splu(t.W.tocsc())
    H=K.copy()
    rhs=np.zeros(m)
    grad=t.G@q
    for c in range(2):
        C=(t.P.T@t.S.multiply((t.w*grad[:,c])[:,None])).toarray()
        H+=unit*C.T@lu.solve(C)
        rhs+=unit*C.T@lu.solve(t.M@v[:,c])
    if type(scaled) is not bool or (scaled and audit is None):
        raise ValueError("explicit mode and diagnostic sink required for scaling")
    if scaled:
        b,residual=scaled_candidate(H,rhs)
    else:
        b=np.linalg.solve(H,rhs)
        residual=H@b-rhs
    if audit is not None:
        audit(dict(matrix="H",scaled=scaled,system=H.copy(),K=K.copy(),
                   rhs=rhs.copy(),b=b.copy(),residual=residual.copy()))
    # Check against the candidate action with the shift actually present.
    a=Action(R,N,1/X,1/X,u,b,beta,order=16)
    p=a.lift(q,v)
    result=a.evaluate(q,p)
    return b,K@b+unit*result['shiftJ'],result['dq']-v,np.linalg.cond(H)
