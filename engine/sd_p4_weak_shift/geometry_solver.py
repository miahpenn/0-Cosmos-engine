"""F23 joint geometry solve. Source for review; not yet run as a solve.

Unknowns on m coarse centres: x=X-1, A, n=N-1, and the numbers K and Kdot.
Equations: point H=0, point M=0, W1(x)=0, bordered CMC lapse=0, W1(n)=0, the same rows as geometry_review.residual.
The shift b is not an unknown here. It is eliminated by shift_proposal.candidate each time the sources are refreshed,
so a reviewed change to that solve is picked up without editing this file.
A is solved from point M only. It is never set from, or fitted to, the shift.

The caller supplies q, the wall-clock velocity v, the uniform background and the four wall operators.
This module opens no file, archive or registry, and writes nothing.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from .action import Action
from .shift_proposal import candidate

R=12.
PAIRS={(64,2048),(128,2048),(256,2048),(64,1024),(256,4096),(512,512)}

def split(z):
    m=(len(z)-2)//3
    return z[:m],z[m:2*m],z[2*m],z[2*m+1:3*m+1],z[3*m+1]

def fine(d,n):
    """d is a deviation from 1. Clamped spline through the even origin value, the centres and 0 at the wall."""
    m=len(d);r=(np.arange(m)+.5)*R/m
    return CubicSpline(np.r_[0.,r,R],np.r_[(9*d[0]-d[1])/8,d,0.],bc_type='clamped')((np.arange(n)+.5)*R/n)

def sources(z,q,v,background,unit,medium,beta):
    """Refresh shell metric, shift, lift and point stresses at the current geometry."""
    x,_,_,n1,_=split(z);m,n=len(x),len(q)
    X,xf,nf=1+x,1+fine(x,n),1+fine(n1,n)
    if min(X.min(),xf.min(),nf.min(),(1+n1).min())<=0:raise ValueError('positivity')
    audit=[]
    b,weak,dq,cond=candidate(q,v,nf,xf,np.full(n,medium),beta,m,unit,scaled=True,audit=audit.append)
    record,=audit
    if record['matrix']!='H' or not record['scaled']:raise ValueError('full system required')
    t=Action(R,nf,1/xf,1/xf,np.full(n,medium),b,beta,order=16)
    p=t.lift(q,v);r=(np.arange(m)+.5)*R/m
    point=t.point(q,p,r,1/X,np.full(m,medium))
    return background+unit*point,dict(solve_record=record,b=b,p=p,N=nf,L=1/xf,T=1/xf,weak=weak,velocity_error=dq,condition=cond)

def equations(z,s,ops):
    """Point residual at fixed sources s=(rho,j,pr,pt,...). Written in x and n so no digits are lost against 1."""
    D1,D2,DA,face=ops;x,A,K,n1,Kd=split(z);r=(np.arange(len(x))+.5)*R/len(x)
    X=1+x;dx=D1@x;lx=dx/X;dn=D1@n1;rho,j,pr,pt=s[:4]
    H=4*X*(D2@x+2*dx/r)-6*dx**2+2*K*K/3-1.5*A*A-2*rho
    M=DA@A+3*A*(1/r-lx)-j
    Q=K*K/3+1.5*A*A+.5*(rho+pr+2*pt)
    C=X**2*(D2@n1+(2/r-lx)*dn)-(1+n1)*Q+Kd
    return np.r_[H,M,face@x,C,face@n1]

def jacobian(z,s,ops):
    """Exact derivative of equations() at fixed sources."""
    D1,D2,DA,face=ops;x,A,K,n1,_=split(z);m=len(x);r=(np.arange(m)+.5)*R/m;c=lambda a,B:a[:,None]*B
    X=1+x;dx=D1@x;lx=dx/X;dn=D1@n1;rho,_,pr,pt=s[:4]
    Q=K*K/3+1.5*A*A+.5*(rho+pr+2*pt);G=D2@n1+(2/r-lx)*dn
    J=np.zeros((3*m+2,3*m+2));h,mm,w,l=slice(0,m),slice(m,2*m),2*m,slice(2*m+1,3*m+1)
    J[h,h]=np.diag(4*(D2@x+2*dx/r))+c(4*X,D2)+c(8*X/r-12*dx,D1)
    J[h,mm]=np.diag(-3*A);J[h,w]=4*K/3
    J[mm,h]=np.diag(3*A*dx/X**2)-c(3*A/X,D1)
    J[mm,mm]=DA+np.diag(3*(1/r-lx))
    J[w,h]=face
    J[l,h]=np.diag(2*X*G+dn*dx)-c(X*dn,D1)
    J[l,mm]=np.diag(-3*(1+n1)*A);J[l,w]=-(1+n1)*2*K/3
    J[l,l]=c(X**2,D2+c(2/r-lx,D1))-np.diag(Q);J[l,3*m+1]=1.
    J[3*m+1,l]=face
    return J

def blocks(res):
    m=(len(res)-2)//3;p=lambda a:float(np.max(np.abs(a)))
    return dict(H=p(res[:m]),M=p(res[m:2*m]),Xface=abs(float(res[2*m])),cmc=p(res[2*m+1:3*m+1]),Nface=abs(float(res[3*m+1])))

def start(background,m):
    """Exact answer with the resolved source off: X=N=1, A=0, K<0 from the uniform density."""
    rho,_,pr,pt=background[:4,0]
    if not rho>0:raise ValueError('background')
    K=-np.sqrt(3*rho);return np.r_[np.zeros(2*m),K,np.zeros(m),K*K/3+.5*(rho+pr+2*pt)]

def solve(q,v,background,ops,*,unit,medium,beta,ladder,iterations,stop):
    """Continue the source multiplier along ladder (last value 1) from start(), on the connected K<0, X,N>0 branch.
    stop is a dict of limits for H, M, Xface, cmc, Nface and step, supplied by the caller and never defaulted here."""
    D1,D2,DA,face=ops;m,n=len(face),len(q)
    if (m,n) not in PAIRS:raise ValueError('pair')
    if v.shape!=q.shape or q.shape!=(n,2) or background.shape!=(5,1) or background[1,0]!=0:raise ValueError('operands')
    if any(o.shape!=(m,m) for o in (D1,D2,DA)) or face.shape!=(m,):raise ValueError('operators')
    if not all(np.isfinite(a).all() for a in (q,v,background,D1,D2,DA,face)) or not unit>0:raise ValueError('nonfinite')
    want=np.zeros(m);want[-4:]=np.array([-75.,441.,-1225.,3675.])/2816.
    if not np.array_equal(face,want):raise ValueError('W1')
    if len(ladder)==0 or ladder[-1]!=1. or not all(b>a for a,b in zip((0.,)+tuple(ladder),ladder)):raise ValueError('ladder')
    if set(stop)!={'H','M','Xface','cmc','Nface','step'} or not all(isinstance(t,float) and np.isfinite(t) and t>0 for t in stop.values()):raise ValueError('stop')
    if type(iterations) is not int or iterations<1 or not np.isfinite([unit,medium,beta]).all() or medium<=0:raise ValueError('settings')
    z=start(background,m);log=[]
    for s in ladder:
        for it in range(iterations):
            src,_=sources(z,q,v,background,s*unit,medium,beta)
            res=equations(z,src,ops)
            d=np.linalg.solve(jacobian(z,src,ops),-res);z=z+d
            x,_,K,n1,_=split(z)
            if not np.isfinite(z).all() or K>=0 or x.min()<=-1 or n1.min()<=-1:raise ArithmeticError('branch')
            log.append(dict(s=s,it=it,step=float(np.max(np.abs(d))),**blocks(res)))
    # Working state: sources refreshed at the final z. This is what the stop limits judge.
    src,_=sources(z,q,v,background,unit,medium,beta);final=blocks(equations(z,src,ops));final['step']=log[-1]['step']
    bad=[k for k in stop if not final[k]<=stop[k]]
    if bad:raise ArithmeticError(('not converged',{k:final[k] for k in bad}))
    # Exported state: X and N as float64 numbers near 1. Everything below is rebuilt from those exported numbers only,
    # so a reader of the record gets the same shells, shift and momentum. Its residual is reported, never gated here.
    x,A,K,n1,Kd=split(z);X,N=1+x,1+n1;ze=np.r_[X-1,A,K,N-1,Kd]
    se,extra=sources(ze,q,v,background,unit,medium,beta);audit=blocks(equations(ze,se,ops))
    return dict(X=X,N=N,A=A,K=float(K),Kdot=float(Kd),working=dict(x=x,n=n1),final=final,export_audit=audit,solve_record=extra["solve_record"],source=se,log=log,
                shell_N=extra['N'],shell_L=extra['L'],shell_T=extra['T'],**{k:extra[k] for k in ('b','p','weak','velocity_error','condition')})
