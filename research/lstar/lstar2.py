"""PREDECLARATION λ*-2 (Drive 1aUEgcS1OIj2aa3LnZg2FK8rOwvL5t8KpqtY7eu72rdk)."""
import json, math, sys, numpy as np
from scipy.integrate import solve_ivp
from lstar1a import V, Vs, Vd, H_of
RTOL = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-11

# ---------------- Test A: D held at the saddle
def crosses_A(g, x0, T):
    """Polar form, exact: z = (s, p) = n (u, w) with |(u, w)| = 1; integrate (u, w, ln n). No underflow, no rescaling."""
    def f(t, y):
        u, w, ln = y; n = math.exp(ln); s, p = n*u, n*w
        H = math.sqrt(g*(0.5*p*p + 0.5*s*s + s**4/8 + 0.5)/3)
        fu, fw = w, -3*H*w - u - 0.5*n*n*u**3          # f(z)/n
        r = (u*fu + w*fw) / (u*u + w*w)                  # d ln n / dt; keeps u^2 + w^2 exactly conserved
        return [fu - r*u, fw - r*w, r]
    ev = lambda t, y: y[0]; ev.terminal = True
    sol = solve_ivp(f, (0, T), [1.0, 0.0, 0.5*math.log(x0)], method="DOP853", rtol=RTOL, atol=1e-14, events=ev)
    return len(sol.t_events[0]) > 0 and sol.t_events[0][0] > 0

def boundary_A(x0, T):
    lo, hi = 1.0, 3.5
    assert crosses_A(lo, x0, T) and not crosses_A(hi, x0, T)
    while hi/lo - 1 > 1e-4:
        mid = math.sqrt(lo*hi)
        if crosses_A(mid, x0, T): lo = mid
        else: hi = mid
    return math.sqrt(lo*hi)

# ---------------- Test B: D free, marker m
def run_B(g, x0, m):
    def f(t, y):
        s, ps, d, pd, N = y; H = H_of(y, g)
        return [ps, -3*H*ps - Vs(s, d), pd, -3*H*pd - Vd(s, d), H]
    e1 = lambda t, y: y[2] - m; e1.terminal = True
    e2 = lambda t, y: y[2] + m; e2.terminal = True
    zs = lambda t, y: y[0]
    ef = lambda t, y: y[4] - 400.0; ef.terminal = True
    sol = solve_ivp(f, (0, 1e5), [math.sqrt(x0), 0.0, 1e-6, 0.0, 0.0], method="DOP853", rtol=RTOL, atol=1e-14,
                    events=[e1, e2, zs, ef])
    return len(sol.t_events[2]) >= 1, (len(sol.t_events[0]) + len(sol.t_events[1])) > 0
def boundary_B(x0, m):
    gs = np.logspace(-3, math.log10(30), 48); fl = [run_B(g, x0, m)[0] for g in gs]
    ch = [i for i in range(47) if fl[i] != fl[i+1]]
    if not ch:
        return dict(g_c=None, transitions=0, crossing_everywhere=all(fl), note="no transition on the 1e-3..30 grid")
    lo, hi = gs[ch[0]], gs[ch[0]+1]
    while hi/lo - 1 > 1e-3:
        mid = math.sqrt(lo*hi)
        if run_B(mid, x0, m)[0] == fl[ch[0]]: lo = mid
        else: hi = mid
    return dict(g_c=math.sqrt(lo*hi), transitions=len(ch), crossing_below=fl[ch[0]])

out = dict(rtol=RTOL, A={}, B={})
for x0 in (1.5, 2.0, 2.5):
    out["A"][str(x0)] = {str(T): boundary_A(x0, T) for T in (50, 200, 1000, 5000)}
    print("A x0", x0, {T: round(v, 5) for T, v in out["A"][str(x0)].items()}, " ratio@5000", round(out["A"][str(x0)]["5000"]/(8/3), 5))
for m in (0.5, 1.0, 1.3):
    out["B"][str(m)] = boundary_B(2.0, m); print("B m", m, out["B"][str(m)])
json.dump(out, open(f"lstar2_rtol{RTOL:g}.json", "w"), indent=1)
