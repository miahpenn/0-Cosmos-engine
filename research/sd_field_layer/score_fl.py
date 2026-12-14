import numpy as np
for g,f in ((0,'fl_g0.npz'),(1e-3,'fl_g1e-3.npz'),(1e-2,'fl_g1e-2.npz')):
    a=np.load(f)['rec'];t,Ein,Etot,sp,ed,fl,rc,c0,s0=a.T
    m=(t>=100)&(t<=400);P=-np.polyfit(t[m],Ein[m],1)[0]
    m2=(t>=40)&(t<=60);burst=fl[m2].mean()/fl[m].mean()
    led=Etot+sp+ed;drift=np.ptp(led)/abs(led[0])
    print(f"g {g:g}: ring-out P {P:.4e} (vs 6.20e-4: {P/6.20e-4-1:+.2%})  start flux/steady {burst:.3f}  ledger drift {drift:.2e}  "
          f"steady flux@40 {fl[m].mean():.4e}  E_in(0) {Ein[0]:.3f}")
    if g>0:
        print(f"      r*chi@60 mean {rc[m].mean():.5f} vs {10.589*g:.5f} ({rc[m].mean()/(10.589*g)-1:+.2%}), t0 {rc[0]:.5f}, ptp {np.ptp(rc[m]):.2e}; chi(0) {c0[0]:.4e} -> {c0[m].mean():.4e}")
