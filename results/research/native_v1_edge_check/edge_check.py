"""V1 outer scalar boundary edge check: frozen principal spectrum, zero-step, dense matrices only.

Derivation: Drive DERIVATION-V1-outer-scalar-incoming-characteristic-Nov28-2026 (1gsGt3pX6NqgDk1FaP5G6oh9uhRj0v2bC3CkzA6_rq5I).
Recipe: Audits, Slack #0-cosmos-engine-current-work, 2026-11-26 22:00 CST: M=L L^T, a=L^-1 A_alpha L^-T,
k=L^-1 K_alpha L^-T, b=L^-1 (e_R C_R d_R^T) L^-T; matched trace second-derivative matrix a(-k+b).
Matrices come from engine/native_v1/rate.scalar_matrices (same quadrature and structural basis) on the
homogeneous V1 initial state with its solved CMC lapse. No time stepping, no engine file changed.

Closures for the outer weak load e_R F (perturbation about background, P_bg and f_bg drop out):
  matched: F = C_R d_R.f                       (f_r from the interior's own trace)
  R1:      s f_r = -P            -> F = -(C_R/s_R) e_R.P
  R2:      s f_r = -P - f/R      -> F = -(C_R/s_R) (e_R.P + e_R.f / R)
with C_R = alpha_R Y J_R s_R^2 (rate.scalar_matrices 'factor'), s_R = sqrt(s2_R).
First-order system: M f' = A_alpha P, M P' = -K_alpha f + e_R F.

Predeclared (before any R1/R2 number was seen):
  E1 input: matched max real eigenvalue of M^-1 A M^-1 (-K + e C d^T) equals Audits' 6.05926216 (N8) /
     6.20939385 (N16) to 1e-6 relative, and first-order growth 2.46155686 / 2.49186554 to 1e-6.
     Fail case: a wrong factor, derivative row or lapse changes the leading digits.
  E2 prediction (Lumen²): max Re of the first-order spectrum <= 1e-9 for R1 and for R2, each grid.
     Matched baseline (2.46) is the synthetic fail case; Audits' homogeneous-incoming control (~1e-13) the pass case.
"""
import sys, json, pathlib
import numpy as np, scipy.linalg as la
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3]))
from engine.native_v1 import witness as D, rate as R, composed as C
from engine.native_v1 import scalar as I
from engine.native_v1.moments import initial

AUDITS = {8: (6.05926216, 2.46155686), 16: (6.20939385, 2.49186554)}
TAU = 1e-9


def matrices(n, fixture):
    if fixture == 'audits_a12_compatible':
        # Audits' fixture, identified by exact reproduction of 6.05926216 / 6.20939385 (input check E1):
        # inhomogeneous A12 research state 'compatible' with moments.initial matter/scalars and solved CMC lapse.
        A = C.Integrated(n); S, _ = C.state(A, 'compatible'); mg = C.MomentGrid(A); raw, sc = initial(A, S, mg)
        reg = I.StructuralRegistry(A, S, raw, sc, mg)
        al, _, _ = A.cmc(*(S[k] for k in ('k', 'ell', 'L0', 'p', 'K', 'incoming')), reg)
    else:  # frozen homogeneous V1 witness state (dry_initial), extra row, no Audits reference
        A, x, z, b = D.initial(n)
        zr, al, reg = D.refresh(A, x, z)
    V = reg.space
    edges = np.sqrt(np.unique(np.r_[A.ends, A.cent])); t, w = I.leggauss(24)
    r = ((edges[1:] + edges[:-1])[:, None] / 2 + np.diff(edges)[:, None] * t / 2).ravel()
    wr = (np.diff(edges)[:, None] * w / 2).ravel(); y = r * r
    J, s2, *_ = reg.at(y); B = V.B(y)
    Aal = B.T @ ((wr * y * J * al(y))[:, None] * B)
    M, e, info = R.scalar_matrices(A, reg, al)
    # rebuild the pieces scalar_matrices keeps local (same expressions)
    H = 2 * r[:, None] * V.H(y, 1) @ V.E
    K = H.T @ ((wr * y * J * al(y) * s2)[:, None] * H)
    d = 2 * np.sqrt(A.Y) * V.H(A.Y, 1) @ V.E
    JR, sR2, *_ = C.geom(A, reg.S, np.array([A.Y]))
    factor = float(al(A.Y) * A.Y * JR[0] * sR2[0])
    # cross-check against scalar_matrices' own norms
    T = np.linalg.solve(np.linalg.cholesky(M), np.eye(A.n))
    chk = dict(port=abs(np.linalg.norm(T @ np.outer(e, factor * d) @ T.T, 2) - info['boundary_mass_norm']),
               stiff=abs(np.linalg.norm(T @ K @ T.T, 2) - info['stiffness_mass_norm']))
    return dict(A=A, M=M, Aal=Aal, K=K, e=e, d=d, factor=factor, sR=float(np.sqrt(sR2[0])), Rad=float(np.sqrt(A.Y)), chk=chk,
                geom=(r, wr, y, J), Bq=B, space=V,
                Hq=H, s2q=s2, alq=al(y), alR=float(al(A.Y)), JR=float(JR[0]), s2R=float(sR2[0]))


def first_order(m, closure):
    n = m['M'].shape[0]; M, Aal, K, e, d, c, s, Rad = (m[k] for k in ('M', 'Aal', 'K', 'e', 'd', 'factor', 'sR', 'Rad'))
    Pf = -K.copy(); PP = np.zeros((n, n))
    if closure == 'matched':
        Pf += np.outer(e, c * d)
    elif closure == 'R1':
        PP -= (c / s) * np.outer(e, e)
    elif closure == 'R2':
        PP -= (c / s) * np.outer(e, e); Pf -= (c / (s * Rad)) * np.outer(e, e)
    Mi = np.linalg.inv(M)
    G = np.block([[np.zeros((n, n)), Mi @ Aal], [Mi @ Pf, Mi @ PP]])
    ev = la.eigvals(G)
    return ev


def run():
    out = {}
    for fixture in ('audits_a12_compatible', 'v1_homogeneous_witness'):
        out[fixture] = {}
        for n in (8, 16):
            m = matrices(n, fixture)
            Mi = np.linalg.inv(m['M'])
            lam = la.eigvals(Mi @ m['Aal'] @ Mi @ (-m['K'] + np.outer(m['e'], m['factor'] * m['d'])))
            lmax = float(np.max(lam.real))
            row = dict(matched_second_order_max_real=lmax, crosscheck=m['chk'])
            for cl in ('matched', 'R1', 'R2'):
                ev = first_order(m, cl)
                i = int(np.argmax(ev.real))
                row[cl] = dict(max_real=float(ev.real[i]), at=[float(ev.real[i]), float(ev.imag[i])],
                               n_positive_above_tau=int(np.sum(ev.real > TAU)),
                               spectrum_sorted_by_real=[[float(v.real), float(v.imag)] for v in sorted(ev, key=lambda v: -v.real)])
            if fixture == 'audits_a12_compatible':
                a8, g8 = AUDITS[n]
                row['E1'] = dict(second_order_rel=abs(lmax - a8) / a8, growth_rel=abs(row['matched']['max_real'] - g8) / g8)
                row['E1']['pass'] = row['E1']['second_order_rel'] <= 1e-6 and row['E1']['growth_rel'] <= 1e-6
            for cl in ('R1', 'R2'):
                row[cl]['E2_pass'] = row[cl]['max_real'] <= TAU
            out[fixture][f'N{n}'] = row
    return out


if __name__ == '__main__':
    import platform, scipy
    res = run()
    res['environment'] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    p = pathlib.Path(__file__).with_name('edge_check_results.json')
    p.write_text(json.dumps(res, indent=1))
    for fx in ('audits_a12_compatible', 'v1_homogeneous_witness'):
      for g in ('N8', 'N16'):
        r = res[fx][g]
        print(fx, g, 'E1', r.get('E1'), 'matched2', r['matched_second_order_max_real'], 'chk', r['crosscheck'])
        for cl in ('matched', 'R1', 'R2'):
            print('    ', cl, 'maxRe', r[cl]['max_real'], 'at', r[cl]['at'], 'n>tau', r[cl]['n_positive_above_tau'])
