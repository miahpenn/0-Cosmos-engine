"""λ*-1 with AMENDMENT 2 (Drive 17P1BbNsFK9KjubGX4ih3tsakWTJyW4VE-kDzv3-q2hc): onset = first S half-cycle with <m_D^2> < 0."""
import json, math, sys, numpy as np
from scipy.integrate import solve_ivp
from lstar1a import V, Vs, Vd, H_of, xamp
RTOL = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-11
mD2 = lambda s, d: -1 + 1.5*s*s + 1.5*d*d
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
    tz = [t for t in sol.t_events[2] if t < t_end]
    t_on = None; flag = "cycle"
    for a, b in zip(tz[:-1], tz[1:]):
        tt = np.linspace(a, b, 200); Y = sol.sol(tt)
        if np.mean(mD2(Y[0], Y[2])) < 0: t_on = a; break
    if t_on is None:
        flag = "frozen-onset" if len(tz) < 2 else "no-negative-cycle"
        tt = np.linspace(0, t_end, 40000); Y = sol.sol(tt); neg = np.where(mD2(Y[0], Y[2]) < 0)[0]
        t_on = float(tt[neg[0]]) if len(neg) else float(t_end)
    yon = sol.sol(t_on)
    return dict(g=g, x0=x0, ejected=ejected, flag=flag, t_on=float(t_on), x_on=float(xamp(yon[0], yon[1])), H_on=float(H_of(yon, g)),
                efolds_on=float(yon[4]), crossings_on=int(sum(t < t_on for t in tz)), ringing=bool(sum(t < t_on for t in tz) >= 2),
                t_end=float(t_end), efolds_end=float(sol.y[4, -1]), crossings_end=len(tz))
def rho0(x0): return x0/2 + x0*x0/8 + 0.5
if __name__ == "__main__":
    out = dict(rtol=RTOL, sweeps={}, boundary={})
    for x0 in (1.5, 2.0, 2.5):
        rows = [run(g, x0) for g in np.logspace(-3, math.log10(30), 48)]
        out["sweeps"][str(x0)] = rows
        flags = [r["ringing"] for r in rows]
        ch = [i for i in range(len(flags)-1) if flags[i] != flags[i+1]]
        rec = dict(transitions=len(ch), all_ejected=all(r["ejected"] for r in rows), flags=sorted(set(r["flag"] for r in rows)))
        if len(ch) == 1:
            lo, hi = rows[ch[0]]["g"], rows[ch[0]+1]["g"]
            while hi/lo - 1 > 1e-3:
                mid = math.sqrt(lo*hi)
                if run(mid, x0)["ringing"] == flags[ch[0]]: lo = mid
                else: hi = mid
            gc = math.sqrt(lo*hi); rec.update(g_c=gc, H_sad=math.sqrt(gc*rho0(x0)/3), ringing_below=flags[ch[0]])
        out["boundary"][str(x0)] = rec
        print(x0, rec, "transitions at", [round(rows[i]['g'], 4) for i in ch])
    json.dump(out, open(f"lstar1b_rtol{RTOL:g}.json", "w"), indent=1)
