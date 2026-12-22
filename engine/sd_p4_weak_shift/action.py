"""Detached, fixed coordinate shells. No stepping. Column order S,D."""
import numpy as np
from scipy.sparse import diags, eye, csr_matrix
from scipy.sparse.linalg import splu

def basis(n,R,r):
    if n<4 or R<=0 or np.any((r<0)|(r>R)): raise ValueError('mesh')
    t=((np.arange(n)+.5)*R/n)**2
    i=np.arange(n)
    j=i.clip(1,n-2)[:,None]+np.arange(-1,2)
    x=t[j]-t[:,None]
    l,h=np.roll(x,1,1),np.roll(x,-1,1)
    D=csr_matrix(((-(l+h)/((x-l)*(x-h))).ravel(),(i.repeat(3),j.ravel())),shape=(n,n))
    k=(np.searchsorted(t,r*r)-1).clip(0,n-2)
    d=t[k+1]-t[k]
    z=(r*r-t[k])/d
    I=eye(n,format='csr')
    blocks=I[k],I[k+1],D[k],D[k+1]
    s=r*r-t[-1]; b=R*R-t[-1]
    def mat(c,end):
        return sum(diags(np.where(s>0,u,v))@A for v,u,A in zip(c,end,blocks)).tocsr()
    P=mat([(1+2*z)*(1-z)**2,z*z*(3-2*z),d*z*(1-z)**2,d*z*z*(z-1)],
          [0,1,0,s*(1-s/(2*b))])
    G=diags(2*r)@mat([6*z*(z-1)/d,6*z*(1-z)/d,(1-z)*(1-3*z),z*(3*z-2)],
                      [0,0,0,1-s/b])
    return P,G

def dot(x,y):
    return (x*y).sum(axis=1)

def fields(q,a,g,L,u,beta):
    s,d=q.T
    U=s*s/2+(s**4+6*s*s*d*d+(d*d-2*u)**2)/8
    F=np.column_stack([s*(1+.5*s*s+1.5*d*d),d*(-u+.5*d*d+1.5*s*s)])
    K=dot(a,a)/2
    E=dot(g,g)/(2*L**2)
    return np.array([K+U+E,-dot(a,g),K-U+E,K-U-E,2*beta*u*(u-d*d/2)]),F,K

def shift_basis(m,R,r):
    """Return F and dF/dr for f=B/r=F@b. The scalar basis stays unchanged."""
    P,G=basis(m,R,r)
    z=1-(r/R)**2
    h=z*(1+1.25*z)
    dh=(-2*r/R**2)*(1+2.5*z)
    return diags(h)@P, diags(h)@G+diags(dh)@P

def point_shift(b,R,r):
    """B, B_r, f and f_r at requested points, without dividing by r."""
    F,dF=shift_basis(len(b),R,r)
    f,df=F@b,dF@b
    return r*f,f+r*df,f,df

class Action:
    def __init__(self,R,N,L,T,u,b,beta,order=16):
        n=self.n=len(N)
        if n%len(b) or order<14: raise ValueError('nested grids and order >=14 required')
        for v in [N,L,T,u]:
            if v.shape!=(n,) or np.any(v.real<=0): raise ValueError('positive shell data required')
        if not all(np.isfinite(v).all() for v in [R,N,L,T,u,b,beta]): raise ValueError('nonfinite')
        self.R,self.beta=R,beta
        z,w=np.polynomial.legendre.leggauss(order)
        r=self.r=((np.arange(2*n)[:,None]+(1+z)/2)*R/(2*n)).ravel()
        self.i=np.arange(n).repeat(2*order)
        self.N,self.L,self.u=[v[self.i] for v in [N,L,u]]
        self.w=np.tile(w,2*n)*R/(4*n)*4*np.pi*r*r*self.L*T[self.i]**2
        self.P,self.G=basis(n,R,r)
        F,self.shift_df=shift_basis(len(b),R,r)
        self.S=diags(r)@F
        self.B=self.S@b
        self.M=self.P.T@diags(self.w)@self.P
        self.W=self.P.T@diags(self.w*self.N)@self.P
        self.lu=splu(self.M.tocsc())

    def solve(self,x):
        if np.iscomplexobj(x) and not np.iscomplexobj(self.M.data):
            return self.lu.solve(x.real)+1j*self.lu.solve(x.imag)
        return self.lu.solve(x)

    def shell(self,x):
        return x.reshape(self.n,-1).sum(1)

    def lift(self,q,velocity):
        # velocity is the coordinate-time nodal tangent
        rhs=self.M@velocity-self.P.T@((self.w*self.B)[:,None]*(self.G@q))
        return self.M@splu(self.W.tocsc()).solve(rhs)

    def point(self,q,p,r,L,u):
        P,G=basis(self.n,self.R,r)
        return fields(P@q,P@self.solve(p),G@q,L,u,self.beta)[0]

    def evaluate(self,q,p,logLdot=0,logTdot=0):
        if q.shape!=p.shape or q.shape!=(self.n,2) or not np.isfinite([q,p]).all():
            raise ValueError('state')
        P,G,w,N,L,B=self.P,self.G,self.w,self.N,self.L,self.B
        a=self.solve(p)
        A,g=P@a,G@q
        f,F,K=fields(P@q,A,g,L,self.u,self.beta)
        h=N*f[0]-B*f[1]
        hp=w[:,None]*(N[:,None]*A+B[:,None]*g)
        hq=(w*N)[:,None]*F
        hg=w[:,None]*((N/L**2)[:,None]*g+B[:,None]*A)
        dq=self.solve(P.T@hp)
        dp=-(P.T@hq+G.T@hg)
        v=P@dq
        z=dot(A,v)
        mu=np.broadcast_to(logLdot+2*logTdot,(self.n,))[self.i]
        da=self.solve(dp-P.T@((w*mu)[:,None]*A))
        # fixed-background Hamiltonian transfer, positive outward
        rates=self.shell(dot(hp,P@self.solve(dp))+dot(hq,v)+dot(hg,G@dq))
        return dict(H=self.shell(w*h),proper=self.shell(w*f[0]),lapse=self.shell(w*N*f[0]),
                    kinetic=self.shell(w*K),lapseK=self.shell(w*N*K),J=self.shell(w*f[1]),
                    shiftJ=self.S.T@(w*f[1]),dN=self.shell(w*f[0]),
                    dlogL=self.shell(w*(h-N*dot(g,g)/L**2-z)),
                    dlogT=self.shell(2*w*(h-z)),du=self.shell(w*N*(self.u-(P@q)[:,1]**2/2)),
                    dq=dq,dp=dp,da=da,cut=np.r_[0,-np.cumsum(rates)])
