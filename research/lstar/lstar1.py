"""PREDECLARATION λ*-1 (Drive 1uSZugstTu6XVPPQynBPY4eoA8qfjjS5lyW-7oEn5Z1E), Stage 1: homogeneous toy, exactly as filed."""
import json, math, sys, numpy as np
from scipy.integrate import solve_ivp
RTOL = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-11
def V(s, d): return 0.5*s*s - 0.5*d*d + (s**4 + 6*s*s*d*d + d**4)/8 + 0.5
def Vs(s, d): return s + 0.5*s**3 + 1.5*s*d*d
def Vd(s, d): return -d + 0.5*d**3 + 1.5*s*s*d
def H_of(y, g):
    s, ps, d, pd, N = y; rho = 0.5*ps*ps + 0.5*pd*pd + V(s, d); return math.sqrt(max(g*rho/3, 0.0))
def run(g, x0):
    def f(t, y):
        s, ps, d, pd, N = y; H = H_of(y, g)
        return [ps, -3*H*ps - Vs(s, d), pd, -3*H*pd - Vd(s, d), H]
    ej1 = lambda t, y: y[2] - 1.0; ej1.terminal = True
    ej2 = lambda t, y: y[2] + 1.0; ej2.terminal = True
    zs = lambda t, y: y[0]
    ef = lambda t, y: y[4] - 400.0; ef.terminal = True
    y0 = [math.sqrt(x0), 0.0, 1e-6, 0.0, 0.0]
    sol = solve_ivp(f, (0, 1e5), y0, method="DOP853", rtol=RTOL, atol=1e-14, events=[ej1, ej2, zs, ef], dense_output=False)
    ejected = len(sol.t_events[0]) + len(sol.t_events[1]) > 0
    tz = sol.t_events[2]; yend = sol.y[:, -1]; t_end = sol.t[-1]
    nz = int(np.sum(tz < t_end)) if ejected else len(tz)
    s, ps = yend[0], yend[1]; Es = 0.5*ps*ps + 0.5*s*s + s**4/8
    x_ej = -2 + 2*math.sqrt(1 + Es)            # amplitude^2 from E_s = A^2/2 + A^4/8
    return dict(g=g, x0=x0, ejected=ejected, t_ej=t_end, efolds=float(yend[4]), H_ej=H_of(yend, g),
                zero_crossings=nz, ringing=bool(ejected and nz >= 1), x_ej=x_ej, status=sol.status)
def rho0(x0): return x0/2 + x0*x0/8 + 0.5
out = dict(rtol=RTOL, sweeps={}, boundary={})
for x0 in (1.5, 2.0, 2.5):
    rows = [run(g, x0) for g in np.logspace(-3, math.log10(30), 48)]
    out["sweeps"][str(x0)] = rows
    flags = [r["ringing"] for r in rows]
    changes = [i for i in range(len(flags)-1) if flags[i] != flags[i+1]]
    lo, hi = rows[changes[0]]["g"], rows[changes[0]+1]["g"]
    while hi/lo - 1 > 1e-3:
        mid = math.sqrt(lo*hi)
        if run(mid, x0)["ringing"] == flags[changes[0]]: lo = mid
        else: hi = mid
    gc = math.sqrt(lo*hi); Hsad = math.sqrt(gc*rho0(x0)/3)
    out["boundary"][str(x0)] = dict(g_c=gc, H_sad=Hsad, transitions=len(changes),
        ringing_below=flags[changes[0]], ej_all=all(r["ejected"] for r in rows))
    print(f"x0={x0}: g_c={gc:.5f}  H_sad={Hsad:.5f}  transitions on grid {len(changes)}  ringing below: {flags[changes[0]]}  all ejected: {all(r['ejected'] for r in rows)}")
json.dump(out, open(f"lstar1_rtol{RTOL:g}.json", "w"), indent=1)
