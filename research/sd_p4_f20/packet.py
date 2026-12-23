"""Packets in the second code: thin shells of particles beside the S and D fields, geometry in integral form, so every jump is carried exactly. Reference only; nothing shared with the engine. Its own checks against the exact laws: F20-packet-reference-bigL-r2.zip (5dc0b6c3).
A packet: count w, radial momentum p (covariant), L^2 per particle, fixed rest mass m, at r_a. It meets the fields only through the geometry (recipe ef6bb1e9: constant medium, no scalar force)."""
import numpy as np,second as Q
K8=8*np.pi
class NoAnswer(RuntimeError):pass                    # a slice or a meeting that does not settle ends the run: nothing is carried on
def lag(x,lo,hi):                                     # weights that integrate the polynomial through nodes x from lo to hi (all in cells, near 0)
    n=len(x);V=np.vander(x,n,increasing=True).T;j=np.arange(1,n+1);return np.linalg.solve(V,(hi**j-lo**j)/j)
def val(x,at):n=len(x);return np.linalg.solve(np.vander(x,n,increasing=True).T,at**np.arange(n))
class Cuts:
    """Running integrals of a function known at (i + 1/2) h that is smooth between the cuts and may jump at them. Stencils never reach across a cut."""
    def __init__(s,g,cuts,k=6):
        s.g=g;s.cuts=np.asarray(cuts,float);h,M=g.h,g.M;c=s.cuts/h;pos=np.arange(M)+.5;seg=np.searchsorted(c,pos);s.seg=seg;s.fix=[];s.at=[];near=np.zeros(M,bool)
        for a in c:near|=np.abs(pos-a)<k
        def nodes(i,sg):                              # up to k points of segment sg, closest to position i
            m=np.nonzero(seg==sg)[0]
            if len(m)==0:return None
            m=m[np.argsort(np.abs(m+.5-i),kind="stable")[:k]];return np.sort(m)
        def part(lo,hi):                              # integral over [lo, hi] in cells, no cut inside
            mid=(lo+hi)/2;sg=int(np.searchsorted(c,mid));m=nodes(mid,sg)
            if m is None:                             # two cuts with no point between them: mean of the two sides
                out=[]
                for q in(nodes(mid,sg-1),nodes(mid,sg+1)):out.append((q,.5*lag(q+.5-mid,lo-mid,hi-mid)))
                return out
            return [(m,lag(m+.5-mid,lo-mid,hi-mid))]
        def span(lo,hi):
            b=[lo,*[x for x in c if lo<x<hi],hi];o=[]
            for u,v in zip(b[:-1],b[1:]):
                if v>u:o+=part(u,v)
            return o
        for i in np.nonzero(near)[0]:s.fix.append((int(i),span(float(i),i+.5),span(i+.5,i+1.)))
        for a in c:i=int(a);s.at.append((i,span(float(i),float(a))))
    def cum(s,y,par):
        """integral from 0 to each point, to the wall, and to each cut"""
        g=s.g;a,b=g.L[par]@y,g.Rt[par]@y;S=lambda o:sum(w@y[m] for m,w in o)
        for i,l,r in s.fix:a[i],b[i]=S(l)/1.*g.h,S(r)*g.h
        t=np.cumsum(a+b);return t-b,t[-1],np.array([(t[i-1] if i else 0.)+S(o)*g.h for i,o in s.at])
def slice_(g,k,ph,P,Xw,X,N,sh,C=None):
    """sh: array of rows (r, p, w, m, L2), innermost first. The order is taken as given: at a crossing two radii agree and only the order says who is inside"""
    r=g.r;C=C or Cuts(g,np.sort(sh[:,0]));ra,pa,w,m,L2=sh.T;H=(r[:,None]>ra[None,:]).astype(float);half=np.tri(len(ra),k=-1)+.5*np.eye(len(ra));rank=np.argsort(np.argsort(ra,kind="stable"),kind="stable");s,d=ph;ds,dd=g.d1@s,g.d1@d;u=Q.U(s,d);yw=Xw**-.5;Xa=np.interp(ra,r,X);Na=np.interp(ra,r,N)
    # Every jump is split off and integrated by itself, so nothing depends on how many grid points happen to lie between two packets.
    n=len(ra);outer=np.maximum.outer(np.arange(n),np.arange(n));far=r>max(ra.min()-12*g.h,0.);one=lambda y:np.where(far,y,0.)
    def beyond(y):                                    # Int from max(r, r_a) to the wall of y, at the points (rows) and at the packets (rows), for every packet a (columns)
        c,cw,ca=C.cum(one(y),1.);ca=ca[rank];return cw-np.where(H>0,c[:,None],ca[None,:]),cw-ca[outer]
    invr,inva=1/np.maximum(r[:,None],ra[None,:])-1/Q.R,1/ra[outer]-1/Q.R
    for it in range(60):
        Ea=np.sqrt(m*m+Xa**2*(pa**2+L2/ra**2));X3=X**3;a2=X3*X3*(P[0]**2+P[1]**2);j=-k*X3*(P[0]*ds+P[1]*dd);rho=k*(a2/2+X*X*(ds*ds+dd*dd)/2+u);Jm=2*w*pa*ra                       # kappa w p r / 4 pi
        I,Iw,Ia=C.cum(j*r**3/X3,1.);Ia=Ia[rank];A=(I+H@Jm)*X3/r**3;Aw=(Iw+Jm.sum())*Xw**3/Q.R**3;Aa=(Ia+half@Jm)*Xa**3/ra**3
        t6=X3*X3/r**6;S_=np.cumsum(Jm);sq=np.diff(np.r_[0.,S_*S_])                  # (sum J step)^2 = sum of steps of size sq; with the smooth part I it adds 2 I J step
        def steps(g_):                                  # Int_0^ of g A^2, the part that starts at each packet, at the points, at the wall and at the packets
            Pc,Ac=beyond(g_*t6);Pi,Ai=beyond(g_*t6*2*I);D0c,D0i=np.diag(Ac),np.diag(Ai);return (D0c-Pc)@sq+(D0i-Pi)@Jm,D0c@sq+D0i@Jm,(D0c-Ac)@sq+(D0i-Ai)@Jm
        y=X**-.5;ya=Xa**-.5;y5=y**5;qs=2*rho+1.5*I*I*t6;Jy=w*Ea/(2*ya);sp,sw,sa=steps(1.5*y5*r*r);_,a,_=C.cum(y5*qs*r*r,1.);_,b,_=C.cum(y5*r*r,1.);K=-np.sqrt(1.5*(a+sw+8*Jy.sum())/b);c,_,ca=C.cum(-(y5*(qs-2*K*K/3)*r*r)/8,1.);c=c-sp/8;ca=ca[rank]-sa/8;yp=(c-H@Jy)/r**2;ypa=(ca-half@Jy)/ra**2
        c,cw,ca=C.cum(c/r**2,-1.);ca=ca[rank];yn=yw-(cw-c)+invr@Jy;Xn=yn**-2;Xan=(yw-(cw-ca)+inva@Jy)**-2
        q=K*K/3+1.5*I*I*t6+k*(a2-u);v=r*r/X3;sp,sw,sa=steps(1.5*N*v);Jn=Na*w*(Ea+Xa**2*(pa**2+L2/ra**2)/Ea);_,a,_=C.cum(N*q*v,1.);_,b,_=C.cum(v,1.);Kd=(a+sw+Jn.sum())/b;c,_,ca=C.cum(v*(N*q-Kd),1.);c=c+sp;ca=ca[rank]+sa;Np=X*(c+H@Jn)/r**2;Npa=Xa*(ca+half@Jn)/ra**2
        Dp,Da=beyond(X/r**2);c,cw,ca=C.cum(X*c/r**2,-1.);ca=ca[rank];Nn=1-(cw-c)-Dp@Jn;Nan=1-(cw-ca)-Da@Jn
        e=max(np.abs(Xn-X).max(),np.abs(Nn-N).max(),np.abs(Xan-Xa).max(),np.abs(Nan-Na).max());X,N,Xa,Na=Xn,Nn,Xan,Nan
        if e<4e-16 or (it>7 and e<4e-15):break
    if not e<1e-13:raise NoAnswer(f"the slice does not settle: {e:.1e}")
    Dp,Da=beyond(1.5*N*X**3/r**4);c,cw,ca=C.cum(1.5*N*I*X**3/r**4,-1.);ca=ca[rank];f=-(cw-c)-Dp@Jm;fa=-(cw-ca)-Da@Jm;Xpa=-2*Xa**1.5*ypa
    G=dict(X=X,N=N,A=A,Aw=Aw,K=K,Kd=Kd,f=f,Xp=-2*yn**-3*yp,Np=Np,its=it+1)
    dr=Na*Xa**2*pa/Ea-ra*fa;dp=-Npa*Ea-Na*(Xa*Xpa*(pa**2+L2/ra**2)-Xa**2*L2/ra**3)/Ea+(fa+1.5*Na*Aa)*pa
    G["shells"]=dict(X=Xa,N=Na,E=Ea,Xp=Xpa,A=Aa,dr=dr,dp=dp,areal=ra/Xa,clock=Na*m/Ea,U=-(ra/Xa)*(K/3-Aa/2),Gam=1-ra*Xpa/Xa);return G
def run(M,per,pulse,k,tau,packets,first_row=6/128,every=1,watch=None):
    """field pulse (or None) plus packets, geometry moving. Returns per step: t, X_w, wall mass, K, and for every packet r, p, areal radius, own clock, dR/d(own clock). Then S at the centre, N there less 1, and whatever watch(g, G, ph, P) returns"""
    g=Q.Grid(M);r=g.r;ph=np.array([np.zeros(M),np.full(M,np.sqrt(2))]);P=np.zeros((2,M))
    if pulse:z=(r-pulse["centre"])/pulse["half"];b=np.maximum(0,1-z*z)**4;ph+=np.array([pulse["q"][0]*b,pulse["q"][1]*b]);P=np.array([pulse["p"][0]*b,pulse["p"][1]*b])
    sh=np.array(packets,float);Xw=1.;X,N=np.ones(M),np.ones(M);x2=(np.arange(4)+.5)**2*g.h**2;t2=(first_row or 0.)**2;w1=np.array([np.prod([(t2-x2[b_])/(x2[a]-x2[b_]) for b_ in range(4) if b_!=a]) for a in range(4)])
    order=np.argsort(sh[:,0],kind="stable");crossings=[]
    def geo(ph,P,Xw,sh,G):
        o=order;G=slice_(g,k,ph,P,Xw,G["X"],G["N"],sh[o]);back=np.argsort(o);G["shells"]={a:b[back] for a,b in G["shells"].items()};return G
    G=dict(X=X,N=N)
    for _ in range(25 if first_row else 0):               # first_row None: X = 1 at the wall instead, as the engine's own made-up starts have it
        G=geo(ph,P,Xw,sh,G);m=float(w1@(G["X"][:4]-1));Xw-=m
        if abs(m)<1e-16:break
    G=geo(ph,P,Xw,sh,G);dt=1/per;T=[];clock=np.zeros(len(sh));zero=pulse is None
    def rate(G,ph,P,Xw,sh):
        a,b=(np.zeros_like(ph),np.zeros_like(P)) if zero else Q.rates(g,G,ph,P);s=np.zeros_like(sh);s[:,0],s[:,1]=G["shells"]["dr"],G["shells"]["dp"];return a,b,Xw*(G["K"]/3-G["Aw"]/2),s,G["shells"]["clock"]
    def rec(i,G,Xw,sh):
        S=G["shells"];U=-(Q.R/Xw)*(G["K"]/3-G["Aw"]/2);T.append(np.r_[i*dt,Xw,Q.R/Xw*U*U/2,G["K"],np.c_[sh[:,0],sh[:,1],S["areal"],clock,(S["U"]*S["E"]+S["Gam"]*S["X"]*sh[:,1])/sh[:,3]].ravel(),g.zero(ph[0]),g.zero(G["N"])-1,*(watch(g,G,ph,P) if watch else ())])
    rec(0,G,Xw,sh)
    y=(ph,P,Xw,sh);ad=lambda y,k_,h:tuple(a+h*b for a,b in zip(y,k_[:4]))
    def step(y,G,h):
        k1=rate(G,*y);y2=ad(y,k1,h/2);G2=geo(*y2,G);k2=rate(G2,*y2);y3=ad(y,k2,h/2);G3=geo(*y3,G2);k3=rate(G3,*y3);y4=ad(y,k3,h);G4=geo(*y4,G3);k4=rate(G4,*y4)
        return tuple(a+h/6*(b+2*c+2*d+e) for a,b,c,d,e in zip(y,k1[:4],k2[:4],k3[:4],k4[:4])),h/6*(k1[4]+2*k2[4]+2*k3[4]+k4[4]),G4
    for i in range(round(tau*per)):
        left=dt
        while left>0:
            z,cl,G4=step(y,G,left);gap=np.diff(z[3][order,0])
            if len(gap)==0 or gap.min()>=0:y,clock,left=z,clock+cl,0.;G=geo(*y,G4);break
            # somebody overtakes inside this step: stop exactly there, swap who is inside, go on. The force on a packet jumps at that moment, and a step across it would only be first order
            a=int(np.argmin(gap));sep=lambda z:float(z[3][order[a+1],0]-z[3][order[a],0]);lo,hi,flo,fhi=0.,left,sep(y),sep(z);u=left
            for _ in range(40):
                u=lo-flo*(hi-lo)/(fhi-flo);z,cl,G4=step(y,G,u);f_=sep(z)
                if abs(f_)<1e-14:break
                if f_>0:lo,flo=u,f_
                else:hi,fhi=u,f_
            if not abs(f_)<1e-13:raise NoAnswer(f"the meeting is not located: {f_:.1e}")
            y,clock,left=z,clock+cl,left-u;was=geo(*y,G4);i1,i2=order[a],order[a+1];order[[a,a+1]]=order[[a+1,a]];G=geo(*y,G4);V=lambda G:[(G["shells"]["U"][b]*G["shells"]["E"][b]+G["shells"]["Gam"][b]*G["shells"]["X"][b]*y[3][b,1])/y[3][b,3] for b in(i1,i2)];crossings.append(dict(t=i*dt+(dt-left),R=y[3][i1,0]/was["shells"]["X"][i1],R2=y[3][i2,0]/G["shells"]["X"][i2],mu=[y[3][b,2]*y[3][b,3] for b in(i1,i2)],before=V(was),after=V(G)))
        ph,P,Xw,sh=y
        if (i+1)%every==0:rec(i+1,G,Xw,sh)
    run.crossings=crossings;run.last=(r,ph)
    return np.array(T)
def israel(R0,V0,ms,M,own):
    """The outside law: a shell of rest mass ms between flat space and mass M, by its own clock. (dR/ds)^2 = (M/ms + ms/2R)^2 - 1"""
    from scipy.integrate import solve_ivp
    acc=lambda R:-(M/ms+ms/(2*R))*ms/(2*R*R);o=solve_ivp(lambda s,y:[y[1],acc(y[0])],(0,own[-1]),[R0,V0],t_eval=own,rtol=1e-13,atol=1e-14,method="DOP853");return o.y
if __name__=="__main__":
    print("one packet, no field: against the exact thin-shell law (Israel). w = 1/128, m = sqrt 2, L = 0")
    for p0 in(1.,-.75):
        for M in(300,600,1200):
            T=run(M,M//6,None,K8*.001,2.,[[3-2**-12,p0,1/128,2**.5,0.]]);t,Xw,mw,K,r_,p_,Rs,own,V=T[:,:9].T;ms=2**.5/128;M0=ms*np.sqrt(1+V[0]**2)-ms**2/(2*Rs[0]);R,Vx=israel(Rs[0],V[0],ms,M0,own)
            print(f"  p {p0:+.2f}, {M:4d} points: mass seen at the wall {mw[0]:.9f} against {M0:.9f} from the shell ({mw[0]/M0-1:+.1e}), drifts {abs(mw/mw[0]-1).max():.1e} | the shell goes {Rs[0]:.4f} -> {Rs[-1]:.4f}, farthest from the exact path {abs(Rs-R).max():.1e}, speed {abs(V-Vx).max():.1e}",flush=True)
