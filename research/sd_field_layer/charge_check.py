"""0* pass on r2, chokes (b) and (c). Static HB solves only.
(c) Independent charge row (Finch T-A row 3): Hellmann-Feynman at fixed action, (dE/du)_J = integral <dV/du> dV with
    dV/du = u - D^2/2 (toy: -u D^2/2 + u^2/2), cycle-averaged <D^2> (fluctuations included), sea-subtracted at the same u
    (zero at D^2 = 2u). Compare 2u(dE/du)_J/E with the finite-difference value 0.7364-0.7402 (two grids, Dot).
(b) Ruler on the energy support R_E: 40 / 60 / 80 (E_excess and the integral on the same support)."""
from pathlib import Path
import numpy as np, hbu
z=np.load(Path(__file__).resolve().with_name('dressedstart_w18995_dr005.npz'))
for w in (1.8995,1.9095,1.8879):
    hbu.set_u(1.0);H=hbu.HB(w,(1,3),(0,2,4),dr=0.05,R=120.0);x=H.init_from(z['r'],z['t0_s'],z['t0_d']);x,g,ok,_=H.solve(x);assert ok
    r=H.r;vol=4*np.pi*r**2*H.dr
    D2=np.zeros_like(r);nt=64
    for th in 2*np.pi*np.arange(nt)/nt:
        sv,ps,dv,pd=H.snapshot(x,th);D2+=dv*dv/nt
    for RE in (40.0,60.0,80.0):
        m=r<RE;E,_=H.energy(x,R=RE)
        dEdu=np.sum((1.0-0.5*D2)[m]*vol[m])
        print(f"w {w:.4f} R_E {RE:4.0f}: E_excess {E:9.4f}  (dE/du)_J by Hellmann-Feynman {dEdu:9.4f}  beta_st/beta_D = 2u dE/du / E = {2*dEdu/E:.4f}")
