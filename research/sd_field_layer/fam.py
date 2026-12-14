"""Held-stone family from the kit's harmonic-balance solver (hbu = hbfull + u). Static solves only, no evolution.
Control first: u=1, w=1.8995, R=120, harmonics S(1,3) D(0,2,4) must reproduce the stored dressed start (f3675f71...)."""
from pathlib import Path
import numpy as np, time, hbu
z=np.load(Path(__file__).resolve().with_name('dressedstart_w18995_dr005.npz'))
def solve_at(w,u,old=None,R=120.0,verbose=False):
    hbu.set_u(u);H=hbu.HB(w,(1,3),(0,2,4),dr=0.05,R=R)
    x=H.init_from(z['r'],z['t0_s'],z['t0_d']*np.sqrt(u),old=old)
    x,g,ok,it=H.solve(x,verbose=verbose);return H,x,g,ok,it
def describe(H,x,g):
    sv,ps,dv,pd=H.snapshot(x,0.0);E,_=H.energy(x,R=25.0)
    fS,fD=H.flux(x,40.0)
    # N = E/w (adiabatic number) using S-dominated energy within 25
    return dict(E=E,g=g,fD=fD,fS=fS,s0=sv[0],d0=dv[0])
if __name__=="__main__":
    t0=time.time();H,x,g,ok,it=solve_at(1.8995,1.0)
    d=describe(H,x,g);sv,ps,dv,pd=H.snapshot(x,0.0)
    print(f"control u=1 w=1.8995: ok {ok} it {it} ({time.time()-t0:.0f}s) E<25 {d['E']:.4f} gamma {g:.4e} fluxD40 {d['fD']:.4e} fluxS40 {d['fS']:.2e}")
    print(f"  max|s - stored t0_s| {np.abs(sv-z['t0_s']).max():.2e}  max|d - stored t0_d| {np.abs(dv-z['t0_d']).max():.2e}  max|ps-t0_ps| {np.abs(ps-z['t0_ps']).max():.2e}")
    print(f"  check: 2*gamma*E(S1-ish) vs D power: 2 g E = {2*g*d['E']:.4e}")
    np.save('x_ctrl.npy',x)
