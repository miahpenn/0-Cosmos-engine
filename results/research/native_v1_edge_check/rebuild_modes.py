"""Rebuild (zero-step, dense, no engine change): per-node energy of the R2 slowest mode at N8/N16/N32, and the N32 smooth
low modes. Stores node positions, node weights and full spectra this time.

Predeclared before this script was run (criteria for the low modes are B1 to B3 in readback_low_modes.py, f6ad7f9):
A1 Node energy of the slowest R2 mode (same mode as mode_check.py). Two readings per node i:
   w_i = sqrt(y_i) |f_i| (Lumen²'s weight), normalised to max 1; and e_i = m_i f_i^2 / sum, with m_i the lumped mass
   (row sum of M), the norm the mode is normalised in.
A2 Reference "normal grid mode": the highest eigenvector of the generalized (K_alpha, M) problem on the same grid, same readings.
A3 ANOMALOUS centre concentration if the slowest mode's share of e in the innermost quarter of nodes (index < n/4) exceeds
   2x the reference's share; NOT ANOMALOUS otherwise. A uniform share (lumped mass only) is reported beside both.
B2' N32 extends B2 with the same 20% test from N16 to N32; CONVERGING needs both steps within 20%.
"""
import sys, json, pathlib
import numpy as np, scipy.linalg as la
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2])); sys.path.insert(0, str(HERE))
import edge_check as E, mode_check as MC


def node_readings(f, M, y):
    m = M.sum(axis=1); e = m * f ** 2; e = e / e.sum(); w = np.sqrt(y) * np.abs(f); w = w / w.max()
    q = len(f) // 4
    return dict(w=w.tolist(), e=e.tolist(), inner_quarter_share=float(e[:q].sum()))


def run():
    out = {}
    for fx in ('audits_a12_compatible', 'v1_homogeneous_witness'):
        out[fx] = {}
        for n in (8, 16, 32):
            m = MC.build(n, fx, n == 32); M, K = m['M'], m['K']
            V = m['space']; y = np.asarray(V.y, float)
            md = MC.shape(m, n); f = np.array(md['f_nodes'])
            mu, W = la.eigh(K, M); ref = W[:, -1] / np.sqrt(W[:, -1] @ M @ W[:, -1])
            lm = M.sum(axis=1); q = n // 4
            sp = E.first_order(m, 'R2')
            low = sorted([z for z in sp if z.imag >= 0], key=lambda z: abs(z.imag))[:3]
            mode = node_readings(f, M, y); refr = node_readings(ref, M, y)
            out[fx][f'N{n}'] = dict(
                source='quadrature branch' if n == 32 else 'exact tables', node_y=y.tolist(), lumped_mass=lm.tolist(),
                slowest_R2_eigenvalue=md['eigenvalue'], slowest_mode=mode, reference_top_stiffness_mode=refr,
                uniform_inner_quarter_share=float(lm[:q].sum() / lm.sum()),
                A3='ANOMALOUS' if mode['inner_quarter_share'] > 2 * refr['inner_quarter_share'] else 'NOT ANOMALOUS',
                R2_low_modes=[[float(z.real), float(z.imag)] for z in low],
                R2_spectrum=[[float(z.real), float(z.imag)] for z in sorted(sp, key=lambda v: -v.real)])
        r = [out[fx][g]['R2_low_modes'][0][0] for g in ('N8', 'N16', 'N32')]
        steps = [float(x) for x in (abs(r[1] - r[0]) / abs(r[0]), abs(r[2] - r[1]) / abs(r[1]))]
        out[fx]['B2prime'] = dict(steps=steps, verdict='CONVERGING' if max(steps) <= 0.2 else
                                  ('SHRINKING' if abs(r[2]) <= abs(r[1]) / 2 else 'DRIFTING'),
                                  B3_in_band=[bool(-1 <= v <= -0.1) for v in r])
    return out


if __name__ == '__main__':
    import platform, scipy
    res = run(); res['environment'] = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    (HERE / 'rebuild_modes_results.json').write_text(json.dumps(res, indent=1))
    for fx in ('audits_a12_compatible', 'v1_homogeneous_witness'):
        for g in ('N8', 'N16', 'N32'):
            o = res[fx][g]
            print(fx, g, o['A3'], 'inner q share mode %.3f ref %.3f uniform %.3f' % (o['slowest_mode']['inner_quarter_share'], o['reference_top_stiffness_mode']['inner_quarter_share'], o['uniform_inner_quarter_share']),
                  'w', np.round(o['slowest_mode']['w'], 2).tolist(), 'low', np.round(o['R2_low_modes'], 4).tolist())
        print(fx, res[fx]['B2prime'])
