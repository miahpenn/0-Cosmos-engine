"""A second code for the same question, written from the equations and sharing nothing with the engine or pair.py: no shells, no spline basis, no weak shift, no Newton solve.

ds^2 = -N^2 dt^2 + X^-2 ((dr + r f dt)^2 + r^2 dOmega^2), K uniform on each slice, A = K^r_r - K/3, t = proper time at r = 12. Units: k = 8 pi x 0.001.
Carried: S, D and the momentum density P (P = X^-3 x the rate along the normal) at points r = (i + 1/2) h, and X at the wall. Everything else is an integral, taken again on every stage:
  (A r^3 X^-3)' = j r^3 X^-3                                 j = -k pi . phi'
  (r^2 y')'     = -(r^2 y^5 / 8)(2 rho + 3 A^2/2 - 2 K^2/3)   y = X^-1/2, y'(12) = 0 fixes K < 0
  (r^2 N'/X)'   = r^2 X^-3 (N Q - Kdot)                       Q = K^2/3 + 3 A^2/2 + k (pi^2 - U), N'(12) = 0 fixes Kdot, N(12) = 1
  r f'          = 3 N A / 2                                   f(12) = 0
  dX_w/dt       = X_w (K/3 - A_w/2)
Matter: phi_t = N X^3 P + r f phi',   P_t = r^-2 (r^2 (r f P + (N/X) phi'))' - N X^-3 U'(phi).
Six-point stencils (sixth order), classical fourth order in time. Held arm: N, X, f stay those of the first slice."""
import sys,json,time,numpy as np
from math import comb
from scipy.sparse import csr_matrix
from scipy.interpolate import CubicHermiteSpline
R=12.
def weights(x,job):                                  # exact on polynomials of degree len(x) - 1
    n=len(x);V=np.vander(x,n,increasing=True).T;return np.linalg.solve(V,job(n))
class Grid:
    def __init__(g,M):
        g.M,g.h=M,R/M;g.r=(np.arange(M)+.5)*g.h;h=1.
        def build(job,k,par,right):                   # stencil of k points around i in units of h; ghosts at the left by parity, at the right by reflection or by moving the stencil inward
            I,J,W=[],[],[];cache={}
            for i in range(M):
                lo=i-(k-1)//2
                if not right:lo=min(lo,M-k)
                o=lo-i
                if o not in cache:cache[o]=weights(np.arange(k)+o+0.,job)
                for a,w in enumerate(cache[o]):
                    j=lo+a;s=1.
                    if j<0:j,s=-1-j,par
                    if j>=M:j=2*M-1-j
                    I.append(i);J.append(j);W.append(s*w)
            return csr_matrix((W,(I,J)),shape=(M,M))
        d1=lambda n:np.array([0,1]+[0]*(n-2),float);d2=lambda n:np.array([0,0,2]+[0]*(n-3),float)
        left=lambda n:np.array([-(-.5)**(j+1)/(j+1) for j in range(n)]);rite=lambda n:np.array([.5**(j+1)/(j+1) for j in range(n)])
        g.d1=build(d1,7,1.,True)/g.h;g.d2=build(d2,7,1.,True)/g.h**2
        g.L={p:build(left,6,p,False)*g.h for p in(1.,-1.)};g.Rt={p:build(rite,6,p,False)*g.h for p in(1.,-1.)}
        x2=(np.arange(4)+.5)**2;g.w0=np.array([np.prod([(0-x2[b])/(x2[a]-x2[b]) for b in range(4) if b!=a]) for a in range(4)])
    def cum(g,y,par):                                 # integral from 0 to every point, and to the wall
        a,b=g.L[par]@y,g.Rt[par]@y;c=a+b;t=np.cumsum(c);return t-b,t[-1]
    def zero(g,y):return float(g.w0@y[:4])
U=lambda s,d:s*s/2+(s**4+6*s*s*d*d+(d*d-2)**2)/8
def push(s,d):return s*(1+.5*s*s+1.5*d*d),d*(-1+.5*d*d+1.5*s*s)
def slice_(g,k,ph,P,Xw,X,N):
    """the geometry of one slice from the matter on it: fixed point of the integrals above"""
    r=g.r;s,d=ph;ds,dd=g.d1@s,g.d1@d;u=U(s,d);yw=Xw**-.5
    for it in range(40):
        X3=X**3;a2=X3*X3*(P[0]**2+P[1]**2);j=-k*X3*(P[0]*ds+P[1]*dd);rho=k*(a2/2+X*X*(ds*ds+dd*dd)/2+u)
        I,Iw=g.cum(j*r**3/X3,1.);A=I*X3/r**3;Aw=Iw*Xw**3/R**3;y=X**-.5;y5=y**5;q=2*rho+1.5*A*A
        _,a=g.cum(y5*q*r*r,1.);_,b=g.cum(y5*r*r,1.);K=-np.sqrt(1.5*a/b);F,_=g.cum(-(y5*(q-2*K*K/3)*r*r)/8,1.);yp=F/r**2;c,cw=g.cum(yp,-1.);yn=yw-(cw-c);Xn=yn**-2
        Q=K*K/3+1.5*A*A+k*(a2-u);v=r*r/X3;_,a=g.cum(N*Q*v,1.);_,b=g.cum(v,1.);Kd=a/b;F,_=g.cum(v*(N*Q-Kd),1.);Np=X*F/r**2;c,cw=g.cum(Np,-1.);Nn=1-(cw-c)
        e=max(np.abs(Xn-X).max(),np.abs(Nn-N).max());X,N=Xn,Nn
        if e<3e-16 or (it>5 and e<2e-15):break
    c,cw=g.cum(1.5*N*A/r,-1.);f=-(cw-c);Xp=-2*yn**-3*yp;return dict(X=X,N=N,A=A,Aw=Aw,K=K,Kd=Kd,f=f,Xp=Xp,Np=Np,its=it+1)
def rates(g,G,ph,P):
    r=g.r;X,N,f=G["X"],G["N"],G["f"];B=r*f;X3=X**3;NX=N/X;dNX=G["Np"]/X-N*G["Xp"]/X**2;div=3*f+1.5*N*G["A"];F=push(*ph);a,b=[],[]
    for i in(0,1):
        d1,d2=g.d1@ph[i],g.d2@ph[i];a.append(N*X3*P[i]+B*d1);b.append(B*(g.d1@P[i])+P[i]*div+NX*(d2+2*d1/r)+dNX*d1-N/X3*F[i])
    return np.array(a),np.array(b)
def inside(g,G,ph,P,areal):
    r=g.r;X=G["X"];ds,dd=g.d1@ph[0],g.d1@ph[1];e=4*np.pi*r*r*(X**3*(P[0]**2+P[1]**2)/2+(ds*ds+dd*dd)/(2*X)+U(*ph)/X**3);c,_=g.cum(e,1.);q=r/X;i=int(np.searchsorted(q,areal));w=slice(max(i-3,0),i+3)
    ra=float(CubicHermiteSpline(q[w],r[w],1/((1-r*G["Xp"]/X)/X)[w])(areal));return float(CubicHermiteSpline(r[w],c[w],e[w])(ra))
def run(M,per,pulse,k,tau,arm,first_row,times,areal=1.,every=None):
    g=Grid(M);r=g.r;z=(r-pulse["centre"])/pulse["half"];b=np.maximum(0,1-z*z)**4;ph=np.array([pulse["q"][0]*b,np.sqrt(2)+pulse["q"][1]*b]);P=np.array([pulse["p"][0]*b,pulse["p"][1]*b]);Xw=1.;X,N=np.ones(M),np.ones(M)
    x2=(np.arange(4)+.5)**2*g.h**2;t2=first_row**2;w1=np.array([np.prod([(t2-x2[b_])/(x2[a]-x2[b_]) for b_ in range(4) if b_!=a]) for a in range(4)])
    for _ in range(20):
        G=slice_(g,k,ph,P,Xw,X,N);X,N=G["X"],G["N"];m=float(w1@(X[:4]-1));Xw-=m
        if abs(m)<1e-16:break
    G=slice_(g,k,ph,P,Xw,X,N);G0=G;dt=1/per;T=[];Xw0=Xw
    def geo(ph,P,Xw,G):return G0 if arm=="held" else slice_(g,k,ph,P,Xw,G["X"],G["N"])
    def rec(i,G,ph,P,Xw,a):T.append((i*dt,g.zero(ph[0]),g.zero(a[0]),g.zero(ph[1])-np.sqrt(2),g.zero(G["N"]-1),G["K"],Xw))
    E={};small=[inside(g,G,ph,P,SMALL)];a,b_=rates(g,G,ph,P);rec(0,G,ph,P,Xw,a);n=round(tau*per);t0=time.time()
    for i in range(n):
        wd=lambda G,Xw:0. if arm=="held" else Xw*(G["K"]/3-G["Aw"]/2)
        a1,b1,w1_=a,b_,wd(G,Xw);G2=geo(ph+dt/2*a1,P+dt/2*b1,Xw+dt/2*w1_,G);a2,b2=rates(g,G2,ph+dt/2*a1,P+dt/2*b1);w2=wd(G2,Xw+dt/2*w1_)
        G3=geo(ph+dt/2*a2,P+dt/2*b2,Xw+dt/2*w2,G2);a3,b3=rates(g,G3,ph+dt/2*a2,P+dt/2*b2);w3=wd(G3,Xw+dt/2*w2);G4=geo(ph+dt*a3,P+dt*b3,Xw+dt*w3,G3);a4,b4=rates(g,G4,ph+dt*a3,P+dt*b3);w4=wd(G4,Xw+dt*w3)
        ph=ph+dt/6*(a1+2*a2+2*a3+a4);P=P+dt/6*(b1+2*b2+2*b3+b4);Xw=Xw+dt/6*(w1_+2*w2+2*w3+w4);G=geo(ph,P,Xw,G4);a,b_=rates(g,G,ph,P);rec(i+1,G,ph,P,Xw,a)
        small.append(inside(g,G,ph,P,SMALL))
        for t in times:
            if abs((i+1)*dt-t)<1e-9:E[t]=inside(g,G,ph,P,areal)
    return dict(T=np.array(T),E=E,small=np.array(small),seconds=time.time()-t0,quiet=float(max(np.abs(ph[0][r>11.5]).max(),np.abs(ph[1][r>11.5]-np.sqrt(2)).max())),Xw0=Xw0,K0=G0["K"])
def first_peak(t,E,pulse):
    """Finch's rule as on the card, written again: first maximum above the floor that is followed by a fall of `fall` of itself before the energy passes it or the window ends. Local fit: quartic through five steps."""
    r=np.linspace(0,R,120001);z=(r-pulse["centre"])/pulse["half"];b=np.maximum(0,1-z*z)**4;db=np.gradient(b,r);s,d=pulse["q"][0]*b,np.sqrt(2)+pulse["q"][1]*b;top=((pulse["p"][0]**2+pulse["p"][1]**2)*b*b/2+(pulse["q"][0]**2+pulse["q"][1]**2)*db**2/2+U(s,d)).max();floor=FLOOR*top*4/3*np.pi*SMALL**3
    for i in range(2,len(E)-2):
        if E[i-1]<E[i]>=E[i+1] and E[i]>floor:
            low=E[i]
            for y in E[i+1:]:
                if y>E[i]:break
                low=min(low,y)
            if low<=(1-FALL)*E[i]:
                V=np.vander(np.arange(-2.,3.),5);c=np.linalg.solve(V,E[i-2:i+3]/E[i]);u=0.
                for _ in range(50):u-=np.polyval(np.polyder(c),u)/np.polyval(np.polyder(c,2),u)
                return float(t[i]+u*(t[1]-t[0])),float(np.polyval(c,u)*E[i]),float(1-low/E[i])
    return float("nan"),float("nan"),0.
def turning(T,floor):
    t,y,v=T[:,0],T[:,1],T[:,2];out=[]
    for i in range(1,len(t)-1):
        if v[i]*v[i+1]<0:
            f=CubicHermiteSpline(t[i:i+2],y[i:i+2],v[i:i+2]);z=[u for u in f.derivative().roots(extrapolate=False)]
            if z and abs(f(z[0]))>=floor:out.append((float(z[0]),float(f(z[0]))))
    return out
def answers(o,per,pulse):
    k=first_peak(o["T"][:,0],o["small"],pulse);p=turning(o["T"],1e-3)+[(float("nan"),)*2]*2;n=o["T"][:,4];r={"energy peak, time":k[0],"energy peak, height":k[1]}
    for j in(0,1):r[f"S peak {j+1}, time"],r[f"S peak {j+1}, height"]=p[j]
    for t,e in o["E"].items():r[f"energy inside 1, tau {t}"]=e
    r["centre clock"]=float((n[0]+n[-1]+4*n[1:-1:2].sum()+2*n[2:-1:2].sum())/(3*per));return r
if __name__=="__main__":
    C=json.load(open("CARD.json"));SMALL,FLOOR,FALL=C["aperture"]["areal_radius"],C["aperture"]["floor"],C["aperture"]["fall"];st=sys.argv[1];M=int(sys.argv[2]);per=M//6 if len(sys.argv)<4 else int(sys.argv[3]);p=C["sets"][st]["pulse"]
    if st!="madeup":
        import hashlib;h=lambda f:hashlib.sha256(open(f,"rb").read()).hexdigest();z=json.load(open("clearance.json"));assert z["set"]==st and z["card"]==h("CARD.json") and z["second"]==h("second.py"),"locked"
    res={}
    for arm in("moving","held"):
        o=run(M,per,p,8*np.pi*C["source_scale"],C["tau"],arm,6/128,C["wide"]["times"]);res[arm]=answers(o,per,p);print(f"{M} points, step 1/{per}, {arm}: {o['seconds']:.0f} s, quiet strip {o['quiet']:.1e}, X at the wall - 1 = {o['Xw0']-1:.10e}, K {o['K0']:.10e}",flush=True);np.savez(f"second_{st}_{M}_{arm}.npz",T=o["T"],small=o["small"])
    json.dump(res,open(f"second_{st}_{M}.json","w"),indent=1)
    for k in res["moving"]:print(f"{k:26s} {res['moving'][k]:15.9f} {res['held'][k]:15.9f} {res['moving'][k]-res['held'][k]:+.5e}")
