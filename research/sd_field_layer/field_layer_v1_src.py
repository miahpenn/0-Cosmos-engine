"""Field layer v1 (research only): S, D, chi = beta_D (phi - phi0) live, fed start from the HB stone.
Usage: python field_layer_v1.py g OUT.npz      See PREDECLARATION_field_layer_v1.md"""
from pathlib import Path
import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, hbu
g = float(sys.argv[1]); out = sys.argv[2]; RR = float(sys.argv[3])
dr, dt, R, T, w = 0.05, 0.025, RR, 400.0, 1.8995
hbu.set_u(1.0); H = hbu.HB(w, (1, 3), (0, 2, 4), dr=dr, R=R)
z = np.load(Path(__file__).resolve().with_name('dressedstart_w18995_dr005.npz'))
x = H.init_from(z['r'], z['t0_s'], z['t0_d']); x, _, ok, _ = H.solve(x); assert ok
r = H.r; N = len(r); vol = 4 * np.pi * r**2 * dr
sig = 0.3 * np.clip((r - (R - 30)) / 30, 0, 1)**2
s, ps, d, pd = H.snapshot(x, 0.0)
D2 = np.mean([H.snapshot(x, th)[2]**2 for th in 2 * np.pi * np.arange(64) / 64], axis=0)
# chi start: discrete Poisson on q = r chi, q_-1 = -q_0, q_N = q_{N-1} (static outgoing edge)
A = sp.diags([np.ones(N - 1), -2 * np.ones(N), np.ones(N - 1)], [-1, 0, 1], format='lil'); A[0, 0] = -3; A[N - 1, N - 1] = -1
q = spl.spsolve(A.tocsc() / dr**2, -r * 2 * g * (1 - 0.5 * D2)); chi = q / r; pchi = np.zeros(N)
u = np.exp(-2 * chi); d = d + (np.sqrt(2 * u) - np.sqrt(2))   # sea at sqrt(2u)

def lap(f, ghost):
    qq = r * f; e = np.concatenate(([-qq[0]], qq, [ghost])); return (e[2:] - 2 * e[1:-1] + e[:-2]) / dr**2 / r
def forces(s, d, chi, pchi):
    u = np.exp(-2 * chi)
    fs = lap(s, 0.0) - (s + 0.5 * s**3 + 1.5 * s * d * d)
    fd = lap(d, (r[-1] + dr) * np.sqrt(2)) - (-u * d + 1.5 * s * s * d + 0.5 * d**3)
    qN = r[-1] * chi[-1] - dr * r[-1] * pchi[-1]           # Sommerfeld: (r chi)_t + (r chi)_r = 0
    fc = lap(chi, qN) + 2 * g * u * (u - 0.5 * d * d)
    return fs, fd, fc
def energy(s, ps, d, pd, chi, pchi, m=slice(None)):
    u = np.exp(-2 * chi)
    gr = lambda f, b: -0.5 * f * lap(f, b)                   # discrete-consistent gradient energy (interior)
    e = 0.5 * ps**2 + 0.5 * pd**2 + 0.5 * np.gradient(s, dr)**2 + 0.5 * np.gradient(d, dr)**2 \
        + 0.5 * s * s - 0.5 * u * d * d + (s**4 + 6 * s * s * d * d + d**4) / 8 + 0.5 * u * u
    if g > 0: e = e + (0.5 * pchi**2 + 0.5 * np.gradient(chi, dr)**2) / g
    return np.sum((e * vol)[m])
i40 = np.searchsorted(r, 40.0); i60 = np.searchsorted(r, 60.0); inner = r < 40
fs, fd, fc = forces(s, d, chi, pchi); n = int(round(T / dt)); rec = []; sponge = 0.0; edge = 0.0; acc = np.zeros(N); na = 0
for k in range(n + 1):
    if k % 4 == 0:
        flux = -4 * np.pi * r[i40]**2 * (ps[i40] * (s[i40 + 1] - s[i40 - 1]) + pd[i40] * (d[i40 + 1] - d[i40 - 1])) / (2 * dr)
        rec.append((k * dt, energy(s, ps, d, pd, chi, pchi, inner), energy(s, ps, d, pd, chi, pchi), sponge, edge,
                    flux, r[i60] * chi[i60], chi[0], s[0]))
    if k * dt >= 300: acc += 2 * g * np.exp(-2 * chi) * (np.exp(-2 * chi) - 0.5 * d * d); na += 1
    if k == n: break
    ps += 0.5 * dt * (fs - sig * ps); pd += 0.5 * dt * (fd - sig * pd); pchi += 0.5 * dt * fc
    s += dt * ps; d += dt * pd; chi += dt * pchi
    fs, fd, fc = forces(s, d, chi, pchi)
    ps += 0.5 * dt * (fs - sig * ps); pd += 0.5 * dt * (fd - sig * pd); pchi += 0.5 * dt * fc
    sponge += dt * np.sum(sig * (ps**2 + pd**2) * vol)
    if g > 0: edge += dt * 4 * np.pi * r[-1]**2 * pchi[-1]**2 / g   # outgoing chi flux at the edge
np.savez(out, rec=np.array(rec), chi=chi, r=r, src=acc / na, src0=2 * g * (1 - 0.5 * D2))
print('done', g, out)
