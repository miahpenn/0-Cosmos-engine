"""T-B simple (research only): does feeding the stone its own D line, phase-locked, keep it ringing?
Usage: python tb_simple.py MODE OUT.npz      MODE = base | mirror | inverted | injcheck
Field layer v3 (S, D, chi live, g=1e-3, D edge fed sqrt(2u_edge)), R 200, T 1200, fed start from the HB stone.
Return: incoming wave q_inc = A cos(Psi(t) + k_d (r - r_f)), q = r(D - D_sea), injected by a total-field /
scattered-field split at r_f = 165. Psi = 2 theta_stone(t) - arg a2(r_f) (+ pi for inverted): the stone's own
outgoing 2w line at r_f, sent back in step (mirror) or half a cycle off (inverted). theta_stone from S(0)
upward zero crossings. A = eps * A0 * (a/a0)^2, eps = 0.5, ramped on over t 50-70. injcheck: empty sea, fixed W."""
from pathlib import Path
import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, hbu
MODE, out = sys.argv[1], sys.argv[2]
g = 0.0 if MODE == 'injcheck' else 1e-3
dr, dt, R, T, w = 0.05, 0.025, 200.0, (400.0 if MODE == 'injcheck' else 1200.0), 1.8995
eps, rf, W = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5, 165.0, 2 * 1.8995
hbu.set_u(1.0); H = hbu.HB(w, (1, 3), (0, 2, 4), dr=dr, R=R); x = np.load(Path(__file__).resolve().with_name('hb200.npz'))['x']
r = H.r; N = len(r); vol = 4 * np.pi * r**2 * dr; sig = 0.3 * np.clip((r - (R - 30)) / 30, 0, 1)**2
j = np.searchsorted(r, rf) - 1                                  # last total-field cell
a2 = H.amp(x, 'd', 2); A0 = r[j] * abs(a2[j]); ph2 = np.angle(a2[j])
wd2 = (2 - 2 * np.cos(W * dt)) / dt**2; kd = np.arccos(1 - (wd2 - 2.0) * dr**2 / 2) / dr   # discrete dispersion, m^2 = 2u, u ~ 1 at r_f
if MODE == 'injcheck':
    s = np.zeros(N); ps = np.zeros(N); d = np.full(N, np.sqrt(2)); pd = np.zeros(N); D2 = np.full(N, 2.0)
else:
    s, ps, d, pd = H.snapshot(x, 0.0)
    D2 = np.mean([H.snapshot(x, th)[2]**2 for th in 2 * np.pi * np.arange(64) / 64], axis=0)
A = sp.diags([np.ones(N - 1), -2 * np.ones(N), np.ones(N - 1)], [-1, 0, 1], format='lil'); A[0, 0] = -3; A[N - 1, N - 1] = -1
q = spl.spsolve(A.tocsc() / dr**2, -r * 2 * g * (1 - 0.5 * D2)); chi = q / r; pchi = np.zeros(N)
d = d + (np.sqrt(2 * np.exp(-2 * chi)) - np.sqrt(2))
a0 = abs(s[0]) if MODE != 'injcheck' else 1.0
def lap(f, ghost):
    qq = r * f; e = np.concatenate(([-qq[0]], qq, [ghost])); return (e[2:] - 2 * e[1:-1] + e[:-2]) / dr**2 / r
# stone clock from S(0) upward zero crossings; theta = w t until two crossings are seen (start is at theta = 0)
cross = []; prev = s[0]
def theta(t):
    if MODE == 'injcheck' or len(cross) < 2: return w * t
    Tl = cross[-1] - cross[-2]; return 1.5 * np.pi + 2 * np.pi * (t - cross[-1]) / Tl
amp_s = a0
def incident(t, i0, i1):
    ramp = np.clip((t - 50) / 20, 0, 1); ramp = ramp * ramp * (3 - 2 * ramp)
    if MODE == 'base' or ramp == 0: return 0.0, 0.0, 0.0
    Am = eps * A0 * (amp_s / a0)**2 * ramp
    Psi = W * t if MODE == 'injcheck' else 2 * theta(t) - ph2 + (np.pi if MODE == 'inverted' else 0.0)
    return Am * np.cos(Psi + kd * (r[i0] - r[j])), Am * np.cos(Psi + kd * (r[i1] - r[j])), Am
def forces(s, d, chi, pchi, t):
    u = np.exp(-2 * chi)
    fs = lap(s, 0.0) - (s + 0.5 * s**3 + 1.5 * s * d * d)
    fd = lap(d, (r[-1] + dr) * np.sqrt(2 * u[-1])) - (-u * d + 1.5 * s * s * d + 0.5 * d**3)
    qj, qj1, _ = incident(t, j, j + 1)
    corr = np.zeros(N); corr[j] = qj1 / dr**2 / r[j]; corr[j + 1] = -qj / dr**2 / r[j + 1]
    fd = fd + corr
    qN = r[-1] * chi[-1] - dr * r[-1] * pchi[-1]
    fc = lap(chi, qN) + 2 * g * u * (u - 0.5 * d * d)
    return fs, fd, fc, corr
def energy(m=slice(None)):
    u = np.exp(-2 * chi)
    e = 0.5 * ps**2 + 0.5 * pd**2 + 0.5 * np.gradient(s, dr)**2 + 0.5 * np.gradient(d, dr)**2 \
        + 0.5 * s * s - 0.5 * u * d * d + (s**4 + 6 * s * s * d * d + d**4) / 8 + 0.5 * u * u
    if g > 0: e = e + (0.5 * pchi**2 + 0.5 * np.gradient(chi, dr)**2) / g
    return np.sum((e * vol)[m])
inner = r < 30; i60 = np.searchsorted(r, 60.0); ileak = slice(j + 2, np.searchsorted(r, 169.0))
t = 0.0; fs, fd, fc, corr = forces(s, d, chi, pchi, t); n = int(round(T / dt)); rec = []; sponge = edge = winj = 0.0
for k in range(n + 1):
    t = k * dt
    if k % 4 == 0:
        rec.append((t, energy(inner), energy(), sponge, edge, winj, amp_s, (cross[-1] - cross[-2]) if len(cross) > 1 else np.nan,
                    r[i60] * (d[i60] - np.sqrt(2)), np.max(np.abs(r[ileak] * (d[ileak] - np.sqrt(2)))), s[0], d[0]))
    if k == n: break
    pw = np.sum(vol * pd * corr)
    ps += 0.5 * dt * (fs - sig * ps); pd += 0.5 * dt * (fd - sig * pd); pchi += 0.5 * dt * fc
    s0old = s[0]; s += dt * ps; d += dt * pd; chi += dt * pchi
    if MODE != 'injcheck' and s0old < 0 <= s[0]: cross.append(t + dt * (-s0old) / (s[0] - s0old))
    if MODE != 'injcheck': amp_s = np.hypot(s[0], ps[0] / w)
    fs, fd, fc, corr = forces(s, d, chi, pchi, t + dt)
    ps += 0.5 * dt * (fs - sig * ps); pd += 0.5 * dt * (fd - sig * pd); pchi += 0.5 * dt * fc
    winj += 0.5 * dt * (pw + np.sum(vol * pd * corr))
    sponge += dt * np.sum(sig * (ps**2 + pd**2) * vol)
    if g > 0: edge += dt * 4 * np.pi * r[-1]**2 * pchi[-1]**2 / g
np.savez(out, rec=np.array(rec), A0=A0, kd=kd, ph2=ph2)
print('done', MODE, 'A0', A0, 'kd', kd)
