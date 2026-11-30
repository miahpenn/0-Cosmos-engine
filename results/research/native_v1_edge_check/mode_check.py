"""Follow-up to edge_check.py: shape of the least-damped R2 mode, and an N32 point. Zero-step, dense, no engine change.

Asked by Lumen² (shrinking R2 margin, -0.108 at N8 to -0.0061 at N16): is the least-damped R2 mode a grid-scale
mode (harmless) or a smooth low mode (edge may be near neutral, derive next)?

Predeclared here, committed before any eigenvector was looked at:

Q1 N32 admissibility. engine/native_v1/moments.json holds exact moment tables for N8 and N16 only. N32 is built with the
   engine's own quadrature branch (Candidate(n, exact=False)), switched on from this script only. N32 counts only if that
   branch reproduces the exact branch at N8 and N16 for every closure: first-order max Re within 1e-6 relative
   (absolute 1e-12 when |value| < 1e-9). Otherwise N32 is UNDETERMINED and not reported as a trend point.
Q2 Mode shape. Closure R2, least-damped eigenvalue (largest real part, the Im >= 0 member of a pair). Eigenvector (f, P)
   in node values; phase set so Re f carries the most M-norm; shape read from f.
   S  = sign changes of the node values of f, ignoring |f_i| < 1e-6 max|f|.
   G  = share of f's M-energy in the upper half (index >= n/2) of the generalized (K_alpha, M) eigenbasis, sorted by
        eigenvalue ascending.
   Ed = share of f's M-energy in r >= 0.75 R (quadrature of wr y J f^2).
   Classification: GRID if G >= 0.5 and S >= n/2; SMOOTH if G <= 0.1 and S <= 2; MIXED otherwise.
   Localisation: EDGE if Ed > 0.5, INTERIOR otherwise (r >= 0.75 R holds about 58% of a flat-ball volume, so a uniform
   profile reads EDGE; Ed is reported as a number beside a uniform reference).
Q3 Trend. Report max Re for matched, R1, R2 at N8, N16 and (if Q1 passes) N32, on both states, with R2 ratios.
"""
import sys, json, pathlib, contextlib
import numpy as np, scipy.linalg as la
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2])); sys.path.insert(0, str(HERE))
from engine.native_v1 import candidate as CAND
import edge_check as E

TOL_REL, TOL_ABS = 1e-6, 1e-12


@contextlib.contextmanager
def quadrature_branch():
    orig = CAND.Candidate.__init__
    def init(self, n, exact=False): orig(self, n, False)
    CAND.Candidate.__init__ = init
    try: yield
    finally: CAND.Candidate.__init__ = orig


def build(n, fixture, quad):
    if quad:
        with quadrature_branch(): return E.matrices(n, fixture)
    return E.matrices(n, fixture)


def spectra(m):
    return {cl: E.first_order(m, cl) for cl in ('matched', 'R1', 'R2')}


def close(a, b):
    return abs(a - b) <= (TOL_ABS if abs(b) < 1e-9 else TOL_REL * abs(b))


def shape(m, A_fixture_n):
    n = m['M'].shape[0]; M, K = m['M'], m['K']
    Mi = np.linalg.inv(M)
    Pf = -K - (m['factor'] / (m['sR'] * m['Rad'])) * np.outer(m['e'], m['e'])
    PP = -(m['factor'] / m['sR']) * np.outer(m['e'], m['e'])
    G_ = np.block([[np.zeros((n, n)), Mi @ m['Aal']], [Mi @ Pf, Mi @ PP]])
    ev, V = la.eig(G_)
    order = np.lexsort((-ev.imag, -ev.real)); i = order[0]
    lam, v = ev[i], V[:, i]
    f = v[:n]
    # phase: maximise ||Re(e^{i th} f)||_M
    a, b = f.real, f.imag
    th = -0.5 * np.arctan2(2 * a @ M @ b, a @ M @ a - b @ M @ b)  # sign corrected (Aster review); was +0.5, results of c7e1fd9/b178b80 used +0.5
    fr = (np.exp(1j * th) * f).real; fr = fr / np.sqrt(fr @ M @ fr)
    if fr[np.argmax(np.abs(fr))] < 0: fr = -fr
    keep = np.abs(fr) >= 1e-6 * np.max(np.abs(fr)); s = np.sign(fr[keep]); S = int(np.sum(s[1:] != s[:-1]))
    mu, W = la.eigh(K, M); c = W.T @ M @ fr; G = float(np.sum(c[n // 2:] ** 2) / np.sum(c ** 2))
    A = m['A']; reg_geom = m['geom']
    r, wr, y, J = reg_geom; fy = m['Bq'] @ fr; R = m['Rad']
    wgt = wr * y * J; Ed = float(np.sum((wgt * fy ** 2)[r >= 0.75 * R]) / np.sum(wgt * fy ** 2))
    Ed_uniform = float(np.sum(wgt[r >= 0.75 * R]) / np.sum(wgt))
    cls = 'GRID' if (G >= 0.5 and S >= n / 2) else ('SMOOTH' if (G <= 0.1 and S <= 2) else 'MIXED')
    return dict(eigenvalue=[float(lam.real), float(lam.imag)], sign_changes=S, n=n, upper_half_energy=G,
                edge_energy=Ed, edge_energy_uniform=Ed_uniform, cls=cls, loc='EDGE' if Ed > 0.5 else 'INTERIOR',
                f_nodes=fr.tolist(), stiffness_mode_share=(c ** 2 / np.sum(c ** 2)).tolist())


def run():
    out = dict(Q1={}, states={})
    for fixture in ('audits_a12_compatible', 'v1_homogeneous_witness'):
        st = out['states'][fixture] = {}
        for n in (8, 16):
            ex, qd = spectra(build(n, fixture, False)), spectra(build(n, fixture, True))
            rows = {cl: (float(np.max(ex[cl].real)), float(np.max(qd[cl].real))) for cl in ex}
            out['Q1'][f'{fixture}/N{n}'] = {cl: dict(exact=a, quadrature=b, ok=close(b, a)) for cl, (a, b) in rows.items()}
        q1 = all(v['ok'] for g in out['Q1'] if g.startswith(fixture) for v in out['Q1'][g].values())
        st['Q1_pass'] = q1
        for n in (8, 16, 32):
            if n == 32 and not q1:
                st['N32'] = 'UNDETERMINED (Q1 failed)'; continue
            m = build(n, fixture, n == 32)
            sp = spectra(m)
            st[f'N{n}'] = dict(max_real={cl: float(np.max(sp[cl].real)) for cl in sp},
                               n_positive_above_tau={cl: int(np.sum(sp[cl].real > E.TAU)) for cl in sp},
                               R2_mode=shape(m, n), source='quadrature branch' if n == 32 else 'exact tables',
                               crosscheck={k: float(v) for k, v in m['chk'].items()})
            if n == 32 and fixture == 'audits_a12_compatible':
                lam = la.eigvals(np.linalg.inv(m['M']) @ m['Aal'] @ np.linalg.inv(m['M']) @ (-m['K'] + np.outer(m['e'], m['factor'] * m['d'])))
                st['N32']['matched_second_order_max_real'] = float(np.max(lam.real))
    return out


if __name__ == '__main__':
    import platform, scipy
    res = run()
    res['environment'] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    (HERE / 'mode_check_results.json').write_text(json.dumps(res, indent=1))
    print('Q1', json.dumps({k: {c: (round(v['exact'], 12), round(v['quadrature'], 12), v['ok']) for c, v in d.items()} for k, d in res['Q1'].items()}, indent=0))
    for fx, st in res['states'].items():
        print(fx, 'Q1', st['Q1_pass'])
        for g in ('N8', 'N16', 'N32'):
            r = st.get(g)
            if isinstance(r, str) or r is None: print(' ', g, r); continue
            md = r['R2_mode']
            print(' ', g, r['max_real'], 'R2 mode', md['eigenvalue'], md['cls'], md['loc'], 'S', md['sign_changes'], 'G %.3f Ed %.3f (uniform %.3f)' % (md['upper_half_energy'], md['edge_energy'], md['edge_energy_uniform']))
