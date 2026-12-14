"""Held-stone family by continuation in w at u = 1, and at u = 0.98, 1.02 for dw^2/du at fixed N. Static HB solves only."""
import numpy as np, time, hbu
from fam import solve_at, describe
def stats(H,x):
    r=H.r;dr=H.dr;vol=4*np.pi*r**2*dr
    a1=H.amp(x,'s',1);a3=H.amp(x,'s',3)
    s2=0.5*(abs(a1)**2+abs(a3)**2)                 # cycle-mean S^2
    x_w=2*np.sum(s2*s2*vol)/np.sum(s2*vol)         # S^2-weighted x
    e=s2*vol;c=np.cumsum(e);Rh=r[np.searchsorted(c,0.5*c[-1])]   # half-S radius
    return x_w,Rh
def scan(u,ws,start):
    out=[];old=start
    for w in ws:
        H,x,g,ok,it=solve_at(w,u,old=old)
        if not ok: out.append((w,None));continue
        d=describe(H,x,g);xw,Rh=stats(H,x);old=(H,x)
        out.append((w,dict(d,N=d['E']/w,xw=xw,Rh=Rh)))
    return out
if __name__=="__main__":
    import hbu as h
    H0,x0,_,_,_=solve_at(1.8995,1.0)
    res={}
    up=np.round(np.arange(1.8995,1.9851,0.01),4); dn=np.round(np.arange(1.8895,1.7999,-0.01),4)
    for u in (1.0,0.98,1.02):
        t=time.time();a=scan(u,up,(H0,x0));b=scan(u,dn,(H0,x0))
        res[u]=sorted([q for q in a+b if q[1]],key=lambda q:q[0]);print(f"u={u}: {len(res[u])} solved ({time.time()-t:.0f}s)")
    print("\nu=1 family:  w     E<25      N=E/w    gamma(amp)   P_D(40)    P_D/E      x_w    R_half  x_w*R_half")
    for w,d in res[1.0]:
        print(f"  {w:.4f} {d['E']:9.3f} {d['N']:9.3f}  {d['g']:+.3e}  {d['fD']:.3e}  {d['fD']/d['E']:.3e}  {d['xw']:.3f}  {d['Rh']:5.2f}  {d['xw']*d['Rh']:.3f}")
    # dw^2/du at fixed N: interpolate w(N) on each u branch
    print("\nfixed-N response of w^2 to u (beta_st = beta_D * u * dw2/du / w^2):")
    for Nq in (80,90,95,100):
        ww={}
        for u in (0.98,1.0,1.02):
            Ns=np.array([d['N'] for w,d in res[u]]);Ws=np.array([w for w,d in res[u]])
            o=np.argsort(Ns)
            if Ns.min()<=Nq<=Ns.max(): ww[u]=np.interp(Nq,Ns[o],Ws[o])
        if len(ww)==3:
            w2=lambda u:ww[u]**2  # noqa: E731
            dw2=(w2(1.02)-w2(0.98))/0.04
            print(f"  N={Nq}: w(u=1) {ww[1.0]:.4f}  dw^2/du {dw2:.3f}  factor u*dw2/du/w^2 = {dw2/ww[1.0]**2:.4f}  (sea limit 3u/(1+3u) = 0.75)")
    np.save('family.npy',{u:res[u] for u in res},allow_pickle=True)
