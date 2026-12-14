"""F reading on today's main (research only; no repo write). Lumen, Dec 13 2026. See DESIGN-F-on-today's-main (Drive 16jb1hiQ...).
Usage (cwd = repo at origin/main): python fread.py MODE DIVISOR STEPS OUT.json [MUSTFAIL]
MODE: off (pure main) | reg (register u, never substitute: must equal off bit for bit) | F (feed u to every alpha derivative)
MUSTFAIL: none | mf1 (row-0 diagonal x(1+1e-6)) | mf2 (row-0 rhs + 1e-10), applied to the lapse rows in every mode.
B arm of W1: initial_structure none, dr 0.05, r_max 60, open edge, eight-node areal, dt = 0.03*dr/divisor."""
import sys, json, time, inspect, traceback, collections, hashlib
sys.path.insert(0, '.')
import numpy as np
from engine import cmc_gauge, production_kernel as pk, v55_pirk_adapter as ad
from engine.adaptive_step import advance_with_radiation_admissibility_retries
from engine.production_kernel import V55ProductionKernel, NativeSphericalCellGrid
from engine.stress_energy import assemble_total_stress_energy

MODE, DIV, STEPS, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
MF = sys.argv[5] if len(sys.argv) > 5 else 'none'
src = inspect.getsource(cmc_gauge.solve_cmc_lapse)
SOLVE = "    alpha = solve_banded((1, 1), band, bvec, check_finite=False)\n"
assert src.count(SOLVE) == 1 and src.count("        bvec[i] = rhs[i]\n") == 1 and src.count("    bvec[n - 1] = 1.0\n") == 1
mfline = {'none': '', 'mf1': "    band[1, 0] *= 1.0 + 1e-6\n", 'mf2': "    bvec[0] += 1e-10\n", 'mf3': ''}[MF]
REG = collections.OrderedDict(); WINDOW = 12; LOG = collections.Counter(); HOLDS = collections.Counter(); IDENT = []
if MODE == 'off':
    s2 = src.replace(SOLVE, mfline + SOLVE + ("    alpha[0] += 1e-12\n" if MF == 'mf3' else ''))
elif MODE == 'reg':   # main's own solve; register alpha with u := alpha - 1, never substitute (transparency check)
    s2 = src.replace(SOLVE, mfline + SOLVE + "    _REGISTER(alpha, alpha - 1.0)\n")
elif MODE == 'F':   # u-solve: same band, bvec = rhs + m (rows 0..n-2), 0 at the normalisation cell; alpha = 1 + u
    s2 = (src.replace("        bvec[i] = rhs[i]\n", "        bvec[i] = rhs[i] + m[i]\n")
             .replace("    bvec[0] = rhs[0]\n", "    bvec[0] = rhs[0] + m[0]\n")
             .replace("    bvec[n - 1] = 1.0\n", "    bvec[n - 1] = 0.0\n")
             .replace(SOLVE, mfline + "    u = solve_banded((1, 1), band, bvec, check_finite=False); alpha = 1.0 + u; _REGISTER(alpha, u)\n"))
    if MF == 'mf3': s2 = s2.replace("alpha = 1.0 + u; _REGISTER", "u[0] += 1e-12; alpha = 1.0 + u; _REGISTER")
    assert "rhs[0] + m[0]" in s2 and "_REGISTER" in s2
ns = dict(cmc_gauge.__dict__)
def _register(alpha, u):
    REG[alpha.tobytes()] = u.copy()
    while len(REG) > WINDOW: REG.popitem(last=False)
ns['_REGISTER'] = _register
exec(compile(s2, '<fread solve_cmc_lapse>', 'exec'), ns)
solve = ns['solve_cmc_lapse']
if MODE != 'off' or MF != 'none':
    cmc_gauge.solve_cmc_lapse = solve; pk.solve_cmc_lapse = solve

def caller():
    fr = traceback.extract_stack(limit=6)[:-3]
    return ' <- '.join(f"{f.filename.split('/')[-1]}:{f.lineno}" for f in reversed(fr[-3:]))
def alpha_like(x):
    x = np.asarray(x)
    return x.ndim == 1 and x.size > 8 and x[-1] == 1.0 and np.all(np.abs(x - 1) < 1e-6) and not np.all(x == 1.0)
go, vac, _ = ad.vendor_modules()
if MODE != 'off':
    for cls in {go.SphericalCellGrid, NativeSphericalCellGrid}:
        for meth in ('cell_derivative_fourth', 'cell_second_derivative_fourth', 'cell_derivative', 'cell_second_derivative', 'd1', 'd2'):
            if not hasattr(cls, meth): continue
            orig = getattr(cls, meth)
            def wrap(self, x, *a, _o=orig, _m=meth, **k):
                xa = np.asarray(x)
                if xa.dtype == float:
                    key = xa.tobytes()
                    if key in REG:
                        LOG[(_m, caller())] += 1
                        if MODE == 'F' and _m in ('cell_derivative_fourth', 'cell_second_derivative_fourth'):
                            return _o(self, REG[key], *a, **k)   # d(1 + u) -> d(u)
                        if MODE == 'F': HOLDS[('unfed-method', _m, caller())] += 1
                    elif alpha_like(xa):
                        dmin = min((float(np.max(np.abs(xa - (1.0 + uu)))) for uu in REG.values() if uu.shape == xa.shape), default=np.inf)
                        if dmin < 1e-8: HOLDS[('UNFED-near-alpha', _m, caller(), f'{dmin:.1e}')] += 1
                        else: LOG[('other-field-alpha-like', caller())] += 1
                return _o(self, x, *a, **k)
            setattr(cls, meth, wrap)

dr = 0.05; n = round(60 / dr)
kernel = V55ProductionKernel()
state = kernel.initialize(resolution=n, r_max=60., outer_edge="open_edge", eight_node_areal=True, initial_structure="none")
# N4 identity at t = 0: u from the u-solve vs alpha - 1 from main's own solve on the same stage
g0 = state.geometry
a_main = ns['solve_cmc_lapse'] if False else None
base_src = src
nb = dict(cmc_gauge.__dict__); exec(compile(src, '<main solve>', 'exec'), nb)
am, _ = nb['solve_cmc_lapse'](state.grid, g0, state.scalars, state.matter)
if MODE != 'off':
    au, _ = solve(state.grid, g0, state.scalars, state.matter); uu = list(REG.values())[-1]
    IDENT = [float(np.max(np.abs(uu - (am - 1.0)))), float(np.max(np.abs(au - am)))]
dt = 0.03 * dr / DIV; rows = []; t0 = time.time()
def rec():
    K = np.asarray(state.geometry.K, float); al = np.asarray(state.geometry.alpha, float)
    Hc = np.nan
    if len(rows) % 10 == 0:
        st = assemble_total_stress_energy(state.grid, state.geometry, state.scalars, state.matter)
        H = np.asarray(vac.constraints(state.grid, state.geometry)['hamiltonian']) - 16 * np.pi * np.asarray(st.rho)
        Hc = float(np.max(np.abs(H[:6])))
    rows.append([state.t, K[0] - K[1:6].mean(), K[0], float(np.max(np.abs(K[:6] - K[0]))), al[0], float(np.sum(K * K)), Hc])
rec()
for k in range(STEPS):
    adv = advance_with_radiation_admissibility_retries(kernel, state, dt)
    if adv.retry_count: raise RuntimeError('retry')
    state = adv.state; rec()
    if k == 9: t10 = time.time() - t0
fin = state.geometry
h = hashlib.sha256(np.concatenate([np.asarray(fin.K, float), np.asarray(fin.alpha, float), np.asarray(state.scalars.S, float)]).tobytes()).hexdigest()
json.dump(dict(mode=MODE, div=DIV, steps=STEPS, mf=MF, dt=dt, wall=time.time() - t0, t10=t10 if STEPS >= 10 else None,
               identity_u_vs_alpha_minus_1=IDENT, final_sha=h, rows=rows,
               fed_sites={f"{m} | {c}": v for (m, c), v in LOG.items()},
               holds={' | '.join(k): v for k, v in HOLDS.items()}), open(OUT, 'w'))
print('done', MODE, DIV, STEPS, MF, 'wall', round(time.time() - t0, 1), 'holds', sum(HOLDS.values()), 'ident', IDENT)
