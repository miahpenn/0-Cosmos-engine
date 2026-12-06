"""λ*-1 with AMENDMENT 1 (Drive 1OdffGkTGco7_QKujVO_CsbVhYzuY8ELGovqdZBT0um0): onset definitions."""
import json, math, sys, numpy as np
from scipy.integrate import solve_ivp
RTOL = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-11
def V(s, d): return 0.5*s*s - 0.5*d*d + (s**4 + 6*s*s*d*d + d**4)/8 + 0.5
def Vs(s, d): return s + 0.5*s**3 + 1.5*s*d*d
def Vd(s, d): return -d + 0.5*d**3 + 1.5*s*s*d
def H_of(y, g):
    rho = 0.5*y[1]**2 + 0.5*y[3]**2 + V(y[0], y[2]); return np.sqrt(np.maximum(g*rho/3, 0.0))
def xamp(s, ps):
    Es = 0.5*ps*ps + 0.5*s*s + s**4/8; return -2 + 2*np.sqrt(1 + 2*Es)   # A^4/8 + A^2/2 = E_s
def run(g, x0):
    def f(t, y):
        s, ps, d, pd, N = y; H = H_of(y, g)
        return [ps, -3*H*ps - Vs(s, d), pd, -3*H*pd - Vd(s, d), H]
    ej1 = lambda t, y: y[2] - 1.0; ej1.terminal = True
    ej2 = lambda t, y: y[2] + 1.0; ej2.terminal = True
    zs = lambda t, y: y[0]
    ef = lambda t, y: y[4] - 400.0; ef.terminal = True
    sol = solve_ivp(f, (0, 1e5), [math.sqrt(x0), 0.0, 1e-6, 0.0, 0.0], method="DOP853", rtol=RTOL, atol=1e-14,
                    events=[ej1, ej2, zs, ef], dense_output=True)
    t_end = sol.t[-1]; ejected = len(sol.t_events[0]) + len(sol.t_events[1]) > 0
    tt = np.linspace(0, t_end, 20000); Y = sol.sol(tt)
    Ad = np.sqrt(Y[2]**2 + Y[3]**2); i = int(np.argmin(Ad)); t_on = tt[i]; yon = Y[:, i]
    tz = np.asarray(sol.t_events[2])
    yend = sol.y[:, -1]
    return dict(g=g, x0=x0, ejected=ejected, t_on=float(t_on), x_on=float(xamp(yon[0], yon[1])), H_on=float(H_of(yon, g)),
                efolds_on=float(yon[4]), crossings_on=int(np.sum(tz < t_on)), ringing=bool(np.sum(tz < t_on) >= 2),
                t_end=float(t_end), H_end=float(H_of(yend, g)), crossings_end=int(np.sum(tz < t_end)), efolds_end=float(yend[4]))
def rho0(x0): return x0/2 + x0*x0/8 + 0.5
if __name__ == "__main__":
    out = dict(rtol=RTOL, sweeps={}, boundary={})
    for x0 in (1.5, 2.0, 2.5):
        rows = [run(g, x0) for g in np.logspace(-3, math.log10(30), 48)]
        out["sweeps"][str(x0)] = rows
        flags = [r["ringing"] for r in rows]
        ch = [i for i in range(len(flags)-1) if flags[i] != flags[i+1]]
        rec = dict(transitions=len(ch), all_ejected=all(r["ejected"] for r in rows))
        if len(ch) == 1:
            lo, hi = rows[ch[0]]["g"], rows[ch[0]+1]["g"]
            while hi/lo - 1 > 1e-3:
                mid = math.sqrt(lo*hi)
                if run(mid, x0)["ringing"] == flags[ch[0]]: lo = mid
                else: hi = mid
            gc = math.sqrt(lo*hi); rec.update(g_c=gc, H_sad=math.sqrt(gc*rho0(x0)/3), ringing_below=flags[ch[0]])
        out["boundary"][str(x0)] = rec
        print(x0, rec, "transitions at", [round(rows[i]['g'],4) for i in ch])
    json.dump(out, open(f"lstar1a_rtol{RTOL:g}.json", "w"), indent=1)
