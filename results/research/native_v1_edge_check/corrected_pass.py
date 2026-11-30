"""Corrected zero-step pass on the V1 outer scalar edge (draft PR #615). Dense frozen principal matrices only:
no time stepping, no integrator, no engine file changed. N8/N16 exact tables, N32 quadrature branch (admitted by Q1).

Sources: Lumen² AMENDMENT-1 (discrete energy identity) 1TyyO3unakt9MqwtA6W8zBl-dgcE-ooKRuWnJW0sTeyA,
AMENDMENT-2 (port in V1 code) 1KYtEnaElXmY016UZJFFVJSWtZAdhZ9LvozijjtW-2z4, AMENDMENT-3 (area weight)
1aNko3YtHeeZGtt_gW94l5kRHBqTmqlBqzBrZ9Zb82GE; Aster's review of #615 (Slack, 2026-11-28 10:36 CST).

Closures, perturbation about the background (P_bg, f_bg drop out). First-order system M f' = Aa P, M P' = -K f + e F.
  naive R2 (as in #615):  F = -alpha_R A (e.P) - alpha_R A (e.f) / R           (R = sqrt(Y), coordinate radius)
  corrected R2 (Am. 2/3): F = -A (e.ft) - alpha_R A (e.f) / R_areal,  ft = M^-1 Aa P,  R_areal = R e^(L_R)
  with A = R^2 J_R sqrt(s2_R) (proper area), L_R = log(J_R^2 s2_R)/4 (from geom: J = e^(3L - yk/2), s2 = e^(-2L + yk)).
  Corrected R1 is the same without the 1/R_areal term.

Predeclared, committed before this script was run:
C1 Phase-invariant shape (both R2 forms): slowest root (largest Re, Im >= 0). Report sign changes of Re(e^{i th} f) with the
   corrected th = -1/2 atan2(2a'Mb, a'Ma - b'Mb); G = share of |c|^2 in the upper half of the (K, M) eigenbasis; and the old
   lumped proxy, now phase-invariant: sum over nodes i < n/4 of m_i |f_i|^2 / sum (m_i = row sum of M). Old A3 test kept as
   written: ANOMALOUS if that share exceeds 2x the top (K, M) mode's share.
C2 True modal energy: on the quadrature, eps_q = 1/2 wr y J alpha (|P(y)|^2 + s2 |f_r(y)|^2), plus the boundary potential
   1/2 c2 |e.f|^2 (c2 = R2 stiffness coefficient). Consistency: sum eps + boundary = 1/2 (f*K_R f + P*Aa P) to 1e-10 relative.
   Report inner share (y < y_node[n//4], the old inner-quarter region), outer share (r >= 0.75 R), boundary share, and the edge
   trace power A |e.ft|^2 / E beside -2 Re(lambda). True-energy anomaly: inner share > 2x the top (K, M) mode's inner share.
C3 Energy identity (Lumen² Am. 1/2): with S = diag(K_R, Aa) and generator G, Q = (S G + G^T S)/2.
   Prediction: for corrected R1 and R2, Q equals -A u u^T in the P block (u = Aa M^-1 e) to 1e-10 relative, and its largest
   eigenvalue is <= 1e-10 * ||S G||. For each corrected-R2 eigenmode, -2 Re(lambda) E = A |e.ft|^2 to 1e-8 relative.
   Naive forms: report the largest eigenvalue of Q (sign not predicted).
C4 Naive vs corrected spectra side by side (max Re, slowest root). Prediction: on the homogeneous state they coincide to
   rounding (sorted spectra differ by <= 1e-9 * max|lambda|), since alpha is constant there and L_R = k_R = 0.
C5 Mass-zeroed check: the frozen principal subsystem carries no scalar mass term (K is the gradient stiffness only), so the
   "mass-zeroed" spectrum is the R2 spectrum itself; this is recorded by asserting K annihilates constants to 1e-10 relative
   (no zeroth-order term). For where the two settled A12 roots come from, the same low roots are also reported with the R2
   edge terms switched off (natural edge, F = 0), as a reference only.
C6 Branch tracking: the 5 roots with smallest |lambda| (Im >= 0) at N8, each followed to N16 and N32 by nearest |d lambda|,
   for naive and corrected R2. Earlier B2/B2' verdicts stay as recorded; tracked branches are reported beside them.
"""
import sys, json, pathlib
import numpy as np, scipy.linalg as la
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2])); sys.path.insert(0, str(HERE))
import mode_check as MC

TOL = 1e-10


def parts(m):
    alR, JR, s2R, Y = m['alR'], m['JR'], m['s2R'], m['Rad'] ** 2
    A = Y * JR * np.sqrt(s2R); LR = np.log(JR ** 2 * s2R) / 4; kR = (np.log(s2R) + 2 * LR) / Y
    return dict(A=A, LR=LR, kR=kR, Rareal=m['Rad'] * np.exp(LR), alR=alR)


def generator(m, form, closure):
    n = m['M'].shape[0]; M, Aa, K, e = m['M'], m['Aal'], m['K'], m['e']; p = parts(m); Mi = np.linalg.inv(M)
    PP = np.zeros((n, n)); c2 = 0.
    if form == 'naive':
        PP -= p['alR'] * p['A'] * np.outer(e, e); R = m['Rad']
    elif form == 'corrected':
        PP -= p['A'] * np.outer(e, e @ Mi @ Aa); R = p['Rareal']
    if form != 'off' and closure == 'R2':
        c2 = p['alR'] * p['A'] / R
    KR = K + c2 * np.outer(e, e)
    G = np.block([[np.zeros((n, n)), Mi @ Aa], [Mi @ (-KR), Mi @ PP]])
    return G, KR, c2


def energy_check(m, form, closure):
    G, KR, c2 = generator(m, form, closure); n = KR.shape[0]
    S = la.block_diag(KR, m['Aal']); SG = S @ G; Q = (SG + SG.T) / 2
    out = dict(Q_max_eig=float(np.max(la.eigvalsh(Q))), SG_norm=float(np.linalg.norm(SG, 2)))
    if form == 'corrected':
        u = m['Aal'] @ np.linalg.solve(m['M'], m['e']); T = np.zeros_like(Q); T[n:, n:] = -parts(m)['A'] * np.outer(u, u)
        out['identity_rel_residual'] = float(np.linalg.norm(Q - T, 2) / out['SG_norm'])
        out['pass'] = bool(out['identity_rel_residual'] <= TOL and out['Q_max_eig'] <= TOL * out['SG_norm'])
    return out


def modal(m, form, closure, v, lam, c2):
    n = m['M'].shape[0]; f, P = v[:n], v[n:]; M, Aa, K = m['M'], m['Aal'], m['K']
    r, wr, y, J = m['geom']; al, s2 = m['alq'], m['s2q']; p = parts(m)
    E = 0.5 * np.real(np.conj(f) @ (K + c2 * np.outer(m['e'], m['e'])) @ f + np.conj(P) @ Aa @ P)
    eps = 0.5 * wr * y * J * al * (np.abs(m['Bq'] @ P) ** 2 + s2 * np.abs(m['Hq'] @ f) ** 2)
    bnd = 0.5 * c2 * abs(m['e'] @ f) ** 2
    ft = np.linalg.solve(M, Aa @ P); trace_power = p['A'] * abs(m['e'] @ ft) ** 2
    ynode = np.asarray(m['space'].y, float); q = n // 4; inner = y < ynode[q]; outer = r >= 0.75 * m['Rad']
    return dict(E=float(E), consistency_rel=float(abs(eps.sum() + bnd - E) / E), inner=float(eps[inner].sum() / E),
                outer=float(eps[outer].sum() / E), boundary=float(bnd / E), trace_power_over_E=float(trace_power / E),
                minus_2Re=float(-2 * lam.real), _inner_mask=inner)


def shape(m, form, closure):
    G, KR, c2 = generator(m, form, closure); n = KR.shape[0]; M, K = m['M'], m['K']
    ev, V = la.eig(G); i = np.lexsort((-ev.imag, -ev.real))[0]; lam, v = ev[i], V[:, i]
    f = v[:n]; a, b = f.real, f.imag
    th = -0.5 * np.arctan2(2 * a @ M @ b, a @ M @ a - b @ M @ b); fr = (np.exp(1j * th) * f).real
    keep = np.abs(fr) >= 1e-6 * np.max(np.abs(fr)); sg = np.sign(fr[keep]); S = int(np.sum(sg[1:] != sg[:-1]))
    mu, W = la.eigh(K, M); c = W.T @ M @ f; Gs = float(np.sum(np.abs(c[n // 2:]) ** 2) / np.sum(np.abs(c) ** 2))
    lm = M.sum(axis=1); q = n // 4
    proxy = float(np.sum(lm[:q] * np.abs(f[:q]) ** 2) / np.sum(lm * np.abs(f) ** 2))
    ref = W[:, -1]; proxy_ref = float(np.sum(lm[:q] * ref[:q] ** 2) / np.sum(lm * ref ** 2))
    md = modal(m, form, closure, v, lam, c2)
    # reference top stiffness mode, true energy (P = 0): gradient energy only
    r, wr, y, J = m['geom']; epsr = 0.5 * wr * y * J * m['alq'] * m['s2q'] * (m['Hq'] @ ref) ** 2
    ref_inner = float(epsr[md['_inner_mask']].sum() / epsr.sum()); md.pop('_inner_mask')
    return dict(eigenvalue=[float(lam.real), float(lam.imag)], sign_changes=S, upper_half=Gs,
                proxy_inner=proxy, proxy_inner_ref=proxy_ref, A3_proxy='ANOMALOUS' if proxy > 2 * proxy_ref else 'NOT ANOMALOUS',
                energy=md, energy_inner_ref=ref_inner,
                A3_energy='ANOMALOUS' if md['inner'] > 2 * ref_inner else 'NOT ANOMALOUS')


def eig_identity(m):
    G, KR, c2 = generator(m, 'corrected', 'R2'); ev, V = la.eig(G); worst = 0.
    for lam, v in zip(ev, V.T):
        md = modal(m, 'corrected', 'R2', v, lam, c2)
        if md['E'] > 0: worst = max(worst, abs(md['minus_2Re'] - md['trace_power_over_E']) / max(md['trace_power_over_E'], abs(md['minus_2Re']), 1e-300))
    return float(worst)


def low(ev, k=5):
    z = [x for x in ev if x.imag >= -1e-12]; return sorted(z, key=abs)[:k]


def run():
    out = {}
    for fx in ('audits_a12_compatible', 'v1_homogeneous_witness'):
        out[fx] = {}; spec = {}
        for n in (8, 16, 32):
            m = MC.build(n, fx, n == 32); p = parts(m); g = out[fx][f'N{n}'] = dict(edge=dict(A=p['A'], L_R=p['LR'], k_R=p['kR'], R_areal=p['Rareal'], alpha_R=p['alR'], R=m['Rad']))
            alq = m['alq']; g['lapse_spread_rel'] = float((alq.max() - alq.min()) / abs(alq.mean()))
            ones = np.ones(n); g['C5_K_annihilates_constants_rel'] = float(np.linalg.norm(m['K'] @ ones) / (np.linalg.norm(m['K'], 2) * np.sqrt(n)))
            for form in ('naive', 'corrected'):
                for cl in ('R1', 'R2'):
                    G, _, _ = generator(m, form, cl); ev = la.eigvals(G); spec[(form, cl, n)] = ev
                    g[f'{form}_{cl}'] = dict(max_real=float(np.max(ev.real)), n_above_1e9=int(np.sum(ev.real > 1e-9)),
                                            energy=energy_check(m, form, cl), spectrum=[[float(z.real), float(z.imag)] for z in sorted(ev, key=lambda z: -z.real)])
                g[f'{form}_R2_shape'] = shape(m, form, 'R2')
            g['corrected_R2_eigen_identity_worst_rel'] = eig_identity(m)
            off = la.eigvals(generator(m, 'off', 'R2')[0]); spec[('off', 'R2', n)] = off
            g['edge_off_low_roots'] = [[float(z.real), float(z.imag)] for z in low(off)]
            a = np.sort_complex(spec[('naive', 'R2', n)]); b = np.sort_complex(spec[('corrected', 'R2', n)])
            sc = max(np.max(np.abs(a)), 1.)
            # match by nearest neighbour (sorting complex arrays can pair differently on near ties)
            dif = max(np.min(np.abs(b - z)) for z in a) / sc
            g['C4_naive_vs_corrected_R2_max_rel_diff'] = float(dif)
        for form in ('naive', 'corrected'):
            br = []
            for z in low(spec[(form, 'R2', 8)]):
                path = [z]
                for n in (16, 32):
                    cand = low(spec[(form, 'R2', n)], 12); path.append(min(cand, key=lambda w: abs(w - path[-1])))
                br.append([[float(w.real), float(w.imag)] for w in path])
            out[fx][f'C6_branches_{form}_R2'] = br
        out[fx]['C4_pass_if_homogeneous'] = bool(max(out[fx][f'N{n}']['C4_naive_vs_corrected_R2_max_rel_diff'] for n in (8, 16, 32)) <= 1e-9)
    return out


if __name__ == '__main__':
    import platform, scipy
    res = run(); res['environment'] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    (HERE / 'corrected_pass_results.json').write_text(json.dumps(res, indent=1))
    for fx in ('audits_a12_compatible', 'v1_homogeneous_witness'):
        print('==', fx, 'C4 coincide', res[fx]['C4_pass_if_homogeneous'])
        for n in (8, 16, 32):
            g = res[fx][f'N{n}']
            print(' N%d edge' % n, {k: round(v, 6) for k, v in g['edge'].items()}, 'lapse spread %.2e' % g['lapse_spread_rel'], 'K1 %.1e' % g['C5_K_annihilates_constants_rel'], 'C4 diff %.2e' % g['C4_naive_vs_corrected_R2_max_rel_diff'], 'eigid %.1e' % g['corrected_R2_eigen_identity_worst_rel'])
            for form in ('naive', 'corrected'):
                for cl in ('R1', 'R2'):
                    h = g[f'{form}_{cl}']; print('   ', form, cl, 'maxRe %.4e' % h['max_real'], 'n>1e-9', h['n_above_1e9'], {k: (round(v, 3) if k == 'pass' or isinstance(v, bool) else '%.2e' % v) for k, v in h['energy'].items()})
                s = g[f'{form}_R2_shape']; e = s['energy']
                print('    shape', form, 'lam', np.round(s['eigenvalue'], 6).tolist(), 'S', s['sign_changes'], 'G %.3f' % s['upper_half'], 'proxy %.3f ref %.3f %s' % (s['proxy_inner'], s['proxy_inner_ref'], s['A3_proxy']),
                      'E inner %.3f outer %.3f bnd %.2e ref %.3f %s' % (e['inner'], e['outer'], e['boundary'], s['energy_inner_ref'], s['A3_energy']), 'trace/E %.3e -2Re %.3e cons %.1e' % (e['trace_power_over_E'], e['minus_2Re'], e['consistency_rel']))
            print('    edge-off low', np.round(g['edge_off_low_roots'], 4).tolist())
        for form in ('naive', 'corrected'):
            print('  branches', form, [[(round(a, 4), round(b, 4)) for a, b in p] for p in res[fx][f'C6_branches_{form}_R2']])
