# B7 dressed-state closure: full time-sampled harmonic balance (Lumen, 2026-11-22).
# Flat toy (RingKit v5): s_tt=Lap s - V_s, d_tt=Lap d - V_d,
# V = s^2/2 - d^2/2 + (s^4+6 s^2 d^2 + d^4)/8 + 1/2, sea d=sqrt2.
# Ansatz: s = sum_{n odd} Re(S_n e^{-i n w t}), d = sqrt2 + delta0 + sum_{n even>0} Re(D_n e^{-i n w t}).
# ALL couplings come from sampling V' over one period (no hand-picked terms).
# BCs per harmonic: chi=r X, ghost chi_N = chi_{N-1} e^{i k dr}, k = sqrt(n^2 w^2 - m^2) (Im k>0 -> decaying,
# real k>0 -> outgoing for e^{-i n w t}); m^2 = 4 (S), 2 (D). Centre: chi odd.
# Slow decay gamma on S1 only (d/dt -> -iw - gamma, first order) closes the energy balance; gauge Im S1(0)=0.
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
U_PAR=1.0  # u: D's mass term -u D^2/2 (toy u = 1); set via set_u()
S2=np.sqrt(2.0)
def set_u(u):
    global U_PAR,S2
    U_PAR=u;S2=np.sqrt(2.0*u)
class HB:
    def __init__(s,w,sh=(1,3),dh=(0,2),dr=0.05,R=70.0,M=48):
        s.w=w;s.sh=sh;s.dh=dh;s.dr=dr;s.r=(np.arange(int(round(R/dr)))+0.5)*dr;s.N=len(s.r);s.M=M
        s.th=2*np.pi*np.arange(M)/M
        # local unknown list: (field, n, part)
        s.U=[]
        for n in sh: s.U+=[('s',n,0),('s',n,1)]
        for n in dh: s.U+=[('d',n,0)]+([('d',n,1)] if n>0 else [])
        s.nu=len(s.U)
    def k(s,f,n):
        m2=(1+3*U_PAR) if f=='s' else 2*U_PAR;return np.sqrt(complex((n*s.w)**2-m2))
    def lapop(s,k):
        N,dr,r=s.N,s.dr,s.r
        A=sp.diags([np.ones(N-1),-2*np.ones(N),np.ones(N-1)],[-1,0,1],format='lil',dtype=complex)
        A[0,0]=-3;A[N-1,N-1]=-2+np.exp(1j*k*dr)
        return (sp.diags(1/r)@A.tocsr()@sp.diags(r))/dr**2
    def fields(s,x):
        N=s.N;S=np.zeros((N,s.M));D=np.full((N,s.M),S2)
        for j,(f,n,p) in enumerate(s.U):
            ph=np.cos(n*s.th) if p==0 else np.sin(n*s.th)
            (S if f=='s' else D)[:]+=np.outer(x[j*N:(j+1)*N],ph)
        return S,D
    def proj(s,g,n,p):
        if n==0:return g.mean(1)
        return 2*(g*(np.cos(n*s.th) if p==0 else np.sin(n*s.th))).mean(1)
    def amp(s,x,f,n):
        N=s.N;a=np.zeros(N,complex)
        for j,(ff,nn,p) in enumerate(s.U):
            if ff==f and nn==n:a+=x[j*N:(j+1)*N]*(1 if p==0 else 1j)
        return a
    def linblocks(s):
        # complex operator per (field,n): Lap_k + (n w)^2 ; returned as real 2x2 blocks
        B={}
        for f in ('s','d'):
            for n in (s.sh if f=='s' else s.dh):
                L=s.lapop(s.k(f,n))+sp.identity(s.N)*(n*s.w)**2
                B[(f,n)]=L
        return B
    def residual(s,x,g):
        N=s.N;S,D=s.fields(x);Vs=S+0.5*S**3+1.5*S*D*D;Vd=-U_PAR*D+1.5*S*S*D+0.5*D**3
        B=s.linblocks();F=np.zeros(s.nu*N+1)
        for f in ('s','d'):
            for n in (s.sh if f=='s' else s.dh):
                a=s.amp(x,f,n);la=B[(f,n)]@a
                if f=='s' and n==1: la=la-2j*s.w*g*a
                Vp=(Vs if f=='s' else Vd)
                for j,(ff,nn,p) in enumerate(s.U):
                    if ff==f and nn==n: F[j*N:(j+1)*N]=(la.real if p==0 else la.imag)-s.proj(Vp,n,p)
        j1=s.U.index(('s',1,1));F[-1]=x[j1*N]   # gauge
        return F
    def jac(s,x,g):
        N=s.N;S,D=s.fields(x)
        H={('s','s'):1+1.5*S*S+1.5*D*D,('s','d'):3*S*D,('d','s'):3*S*D,('d','d'):-U_PAR+1.5*S*S+1.5*D*D}
        phi=[np.cos(n*s.th) if p==0 else np.sin(n*s.th) for (f,n,p) in s.U]
        psi=[(np.ones(s.M)/s.M) if n==0 else 2*(np.cos(n*s.th) if p==0 else np.sin(n*s.th))/s.M for (f,n,p) in s.U]
        rows=[];cols=[];vals=[];idx=np.arange(N)
        for i,(fi,ni,pi) in enumerate(s.U):
            for j,(fj,nj,pj) in enumerate(s.U):
                v=-(H[(fi,fj)]*(phi[j]*psi[i])).sum(1)
                rows.append(i*N+idx);cols.append(j*N+idx);vals.append(v)
        J=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(s.nu*N+1,s.nu*N+1))
        B=s.linblocks();Lb=sp.lil_matrix((s.nu*N+1,s.nu*N+1))
        blocks=[[None]*(s.nu+1) for _ in range(s.nu+1)]
        for i,(fi,ni,pi) in enumerate(s.U):
            L=B[(fi,ni)]
            for j,(fj,nj,pj) in enumerate(s.U):
                if (fj,nj)!=(fi,ni):continue
                # d(Re/Im of L a)/d(Re/Im a): a=ar+i ai
                c=L if pj==0 else 1j*L
                if fi=='s' and ni==1: c=c-2j*s.w*g*(sp.identity(N) if pj==0 else 1j*sp.identity(N))
                blocks[i][j]=(c.real if pi==0 else c.imag)
        # gamma column
        a1=s.amp(x,'s',1);col=-2j*s.w*a1
        i0=s.U.index(('s',1,0));i1=s.U.index(('s',1,1))
        G=np.zeros((s.nu*N,1));G[i0*N:(i0+1)*N,0]=col.real;G[i1*N:(i1+1)*N,0]=col.imag
        for i in range(s.nu):
            for j in range(s.nu):
                if blocks[i][j] is None:blocks[i][j]=sp.csr_matrix((N,N))
        top=sp.hstack([sp.bmat([blocks[i][:s.nu] for i in range(s.nu)]),sp.csr_matrix(G)])
        gr=sp.csr_matrix(([1.0],([0],[i1*N])),shape=(1,s.nu*N+1))
        return (sp.vstack([top,gr])+J).tocsc()
    def solve(s,x,g=0.0,tol=1e-10,maxit=50,verbose=False):
        for it in range(maxit):
            F=s.residual(x,g);nF=np.abs(F).max()
            if verbose:print(it,nF,g)
            if nF<tol:return x,g,True,it
            du=spl.spsolve(s.jac(x,g),-F);a=1.0
            while a>1e-4:
                xn=x+a*du[:-1];gn=g+a*du[-1]
                if np.abs(s.residual(xn,gn)).max()<nF*(1-0.1*a):break
                a/=2
            x,g=xn,gn
        return x,g,False,maxit
    def init_from(s,b_r,b,d0,old=None):
        x=np.zeros(s.nu*s.N);N=s.N
        x[s.U.index(('s',1,0))*N:][:N]=np.interp(s.r,b_r,b,right=0.0)
        x[s.U.index(('d',0,0))*N:][:N]=np.interp(s.r,b_r,d0-S2,right=0.0)
        if old is not None:   # copy matching harmonics from another HB (interpolated)
            hb2,x2=old
            for j,u in enumerate(s.U):
                if u in hb2.U:
                    jj=hb2.U.index(u);x[j*N:(j+1)*N]=np.interp(s.r,hb2.r,x2[jj*hb2.N:(jj+1)*hb2.N],right=0.0)
        return x
    # ---------- diagnostics ----------
    def snapshot(s,x,theta):
        # fields and momenta at phase theta=w t
        N=s.N;sv=np.zeros(N);ps=np.zeros(N);dv=np.full(N,S2);pd=np.zeros(N)
        for f in ('s','d'):
            for n in (s.sh if f=='s' else s.dh):
                a=s.amp(x,f,n);e=np.exp(-1j*n*theta)
                if f=='s':sv+=(a*e).real;ps+=(-1j*n*s.w*a*e).real
                else:dv+=(a*e).real;pd+=(-1j*n*s.w*a*e).real
        return sv,ps,dv,pd
    def energy(s,x,R=25.0,nt=32):
        r,dr=s.r,s.dr;vol=4*np.pi*r**2*dr;m=r<R;Es=[]
        for th in 2*np.pi*np.arange(nt)/nt:
            sv,ps,dv,pd=s.snapshot(x,th);gs=np.gradient(sv,dr);gd=np.gradient(dv,dr)
            V=0.5*sv*sv-0.5*U_PAR*dv*dv+(sv**4+6*sv*sv*dv*dv+dv**4)/8+0.5*U_PAR**2
            Es.append(np.sum((0.5*ps**2+0.5*pd**2+0.5*gs**2+0.5*gd**2+V)[m]*vol[m]))
        return np.mean(Es),np.ptp(Es)
    def flux(s,x,R):
        # period-averaged outward energy flux through r=R, split S / D
        i=np.searchsorted(s.r,R);out=[]
        for f in ('s','d'):
            tot=0.0
            for n in (s.sh if f=='s' else s.dh):
                if n==0:continue
                a=s.amp(x,f,n);da=(a[i+1]-a[i-1])/(2*s.dr)
                # <-X_t X_r> = 0.5 Re[(i n w a) conj(da)]  for X=Re(a e^{-inwt})
                tot+=0.5*(1j*n*s.w*a[i]*np.conj(da)).real
            out.append(tot*4*np.pi*s.r[i]**2)
        return out
