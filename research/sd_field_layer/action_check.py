"""Finch r1 review, fix 1 and the u-law of the held rate. Static HB solves only.
True action of the periodic solution: J = (1/w) * integral <S_t^2 + D_t^2> dV, with <X_t^2> = sum_n (n w)^2 |a_n|^2 / 2.
Checks: (i) dE/dJ = w along the family (dE = w dJ for periodic orbits), E = full field energy relative to the sea within R_E;
(ii) beta_st/beta_D = 2u (dE/du)_J / E with the full E (pocket counted once, inside V); (iii) held P_D/E at fixed J for u = 0.98, 1, 1.02."""
from pathlib import Path
import numpy as np, hbu
z=np.load(Path(__file__).resolve().with_name('dressedstart_w18995_dr005.npz'))
RE=60.0
def solve(w,u,old):
    hbu.set_u(u);H=hbu.HB(w,(1,3),(0,2,4),dr=0.05,R=120.0);x=H.init_from(z['r'],z['t0_s'],z['t0_d']*np.sqrt(u),old=old)
    x,g,ok,it=H.solve(x);assert ok
    vol=4*np.pi*H.r**2*H.dr;m=H.r<RE;J=0.0
    for f,ns in (('s',H.sh),('d',H.dh)):
        for n in ns:
            if n==0:continue
            a=H.amp(x,f,n);J+=np.sum(((n*w)**2*abs(a)**2/2)[m]*vol[m])
    J/=w;E,_=H.energy(x,R=RE);fS,fD=H.flux(x,40.0)
    return (H,x),dict(w=w,J=J,E=E,P=fD)
fam={}
for u in (0.98,1.0,1.02):
    out=[];hb0=None
    for w in np.round(np.arange(1.8495,1.9496,0.005),4):
        hb0,d=solve(w,u,hb0);out.append(d)
    fam[u]=out
f=fam[1.0];w=np.array([d['w'] for d in f]);J=np.array([d['J'] for d in f]);E=np.array([d['E'] for d in f])
dEdJ=np.gradient(E,J)
print("(i) dE/dJ vs w along u=1 family:")
for k in range(0,len(w),4):print(f"   w {w[k]:.4f}  J {J[k]:8.3f}  E {E[k]:8.3f}  dE/dJ {dEdJ[k]:.4f}  ratio {dEdJ[k]/w[k]:.4f}  | E/(J w) {E[k]/(J[k]*w[k]):.4f}")
def at(u,Jq,key):
    J_=np.array([d['J'] for d in fam[u]]);V=np.array([d[key] for d in fam[u]]);o=np.argsort(J_);return np.interp(Jq,J_[o],V[o])
print("(ii)/(iii) at fixed action J:")
for Jq in np.linspace(J.min()*1.05,J.max()*0.95,5):
    E0=at(1.0,Jq,'E');dEdu=(at(1.02,Jq,'E')-at(0.98,Jq,'E'))/0.04
    w0=at(1.0,Jq,'w');dw2=(at(1.02,Jq,'w')**2-at(0.98,Jq,'w')**2)/0.04
    r0=at(1.0,Jq,'P')/E0;rp=at(1.02,Jq,'P')/at(1.02,Jq,'E');rm=at(0.98,Jq,'P')/at(0.98,Jq,'E')
    print(f"   J {Jq:8.3f} w {w0:.4f}: beta_st/beta_D  full-E 2u(dE/du)/E = {2*dEdu/E0:.4f}   proxy u dw2/du/w2 = {dw2/w0**2:.4f} | held P/E  u .98 {rm:.3e}  1 {r0:.3e}  1.02 {rp:.3e}  dln(P/E)/dln u {(np.log(rp)-np.log(rm))/(np.log(1.02)-np.log(0.98)):+.1f}")
