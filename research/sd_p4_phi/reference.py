"""phi in the second code: S, D and phi with thin shells of particles, every one of them meeting phi. Reference only. It shares nothing with the engine; its grid, stencils and
running integrals are ../sd_p4_f20/second.py's and packet.py's.

As there: geometry in integral form on every stage, sixth-order stencils, classical RK4, a step stopped where two packets meet. New here:
  phi    weight 1 beside k = 8 pi x 0.001 for S and D (units with 8 pi G = 1), no potential of its own, u = exp(-2 b phi)
  U      S^2/2 + (S^4 + 6 S^2 D^2 + (D^2 - 2u)^2)/8,  so phi is pushed by  -k b u (D^2 - 2u)
  m^2    bare + pull u for a packet's particles, so phi is pushed by  c N b pull u / E  at r_a  and the packet by  N b pull u phi' / E.   c = 2 w
The push at r_a is spread over the twelve points round it by a smooth kernel that keeps the first three moments, and the packet reads phi and phi' with the same one. The engine's step
does it on its shells, which are wider, so phi's kink at a packet is blurred differently in the two, and both blurs shrink with their grids. A start gets each packet's own phi, with
the jumps in phi'' and in the slope of its momentum too. Those are worked out here (`bends`) from this code's own rates, shift and all, not from the engine's formula."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sd_p4_f20"))
import packet as K
import second as Q

R = Q.R


def spline(x, n):                                           # the cardinal B-spline of degree n, centred
    from math import comb, factorial
    return sum((-1)**j * comb(n + 1, j) * np.maximum(x + (n + 1) / 2 - j, 0.)**n for j in range(n + 2)) / factorial(n)


def kernel(x):
    return spline(x, 5) - .25 * (spline(x + 1, 3) - 2 * spline(x, 3) + spline(x - 1, 3))


def near(g, a):
    """The twelve points round each packet and the kernel's weight on each: two points to its unit."""
    j = np.floor(a / g.h - .5).astype(int)[:, None] + np.arange(-5, 7)
    return j, kernel((j + .5 - a[:, None] / g.h) / 2) / 2


def firsts(b, ra, p, w, bare, pull, L2, u, X):
    """The jumps at a packet in phi' and in P = X^-3 x its flow."""
    m2 = bare + pull * u + X * X * L2 / ra**2
    E = np.sqrt(m2 + (X * p)**2)
    J = -2 * w * b * pull * u * X * E / m2 / ra**2
    return np.array([J, -J * p / (E * X)])


def bends(g, b, G, sh, ph, P):
    """The jumps in phi'' and in P', which `rates` on the two sides and the packet's way leave no choice about: with v the packet's speed and B = r f,
        d/dt [phi'] = [(N X^3 P + B phi')'] + v [phi'']        d/dt [P] = [P_t] + v [P']."""
    ra, p, w, bare, pull, L2 = sh.T
    X, N, E, Xp, Np, A, f, v, force, u, slope = (G["shells"][k] for k in ("X", "N", "E", "Xp", "Np", "A", "f", "dr", "dp", "u", "slope"))
    j_, W = near(g, ra)
    B, p_, (J, Q) = ra * f, (W * P[2][j_]).sum(1), firsts(b, *sh.T, u, X)                             # p_ and slope: means of the two sides
    dX, dN, dA = w * E * X * X / ra**2, N * w * X * (E + X * X * (p * p + L2 / ra**2) / E) / ra**2, 2 * w * p * X**3 / ra**2
    t = 1e-4
    way = (v, force, -2 * b * u * (N * X**3 * p_ + (B + v) * slope), X * (N * G["K"] / 3 - N * A / 2 - f) + (B + v) * Xp)
    after, before = (firsts(b, ra + e * way[0], p + e * way[1], w, bare, pull, L2, u + e * way[2], X + e * way[3]) for e in (t, -t))
    J_t, Q_t = (after - before) / (2 * t)
    one = J_t - (Np * X**3 + 3 * N * X * X * Xp) * Q - (dN * X**3 + 3 * N * X * X * dX) * p_ - (f + 1.5 * N * A) * J - 1.5 * N * dA * slope
    two = Q_t - (3 * f + 1.5 * N * A) * Q - 1.5 * N * dA * p_ - 2 * N / (X * ra) * J - (Np / X - N * Xp / X**2) * J - (dN / X - N * dX / X**2) * slope
    a, c, d = N * X**3, B + v, N / X                                                                   # a [P'] + c [phi''] = one,   c [P'] + d [phi''] = two
    return (a * two - c * one) / (a * d - c * c), (d * one - c * two) / (a * d - c * c)


def around(g, b, sh, u, X, more):
    """phi's own start round each packet, and X^-3 x its flow: kink C (Theta/r^2 - r^2/R^4) in the flow, Theta the kernel's running integral, moving with the packet. phi' = 0 at the
    wall. `more`: the jumps in phi'' and P', of which the first part brings its own share."""
    r, (ra, p, w, bare, pull, L2) = g.r, sh.T
    J, Q = firsts(b, *sh.T, u, X)
    C, D = J * ra**2, Q * ra**2
    bend, tilt, wall = more[0] + 2 * J / ra, more[1] + 2 * Q / ra, (R - ra) * ra**3 / R**3
    fine = np.linspace(-3, 3, 6001)                         # Simpson on a thousandth of a point, then the point's own place in between
    v, h = kernel(fine), 2 * g.h
    phi, flow = np.zeros(g.M), np.zeros(g.M)
    for i in range(len(ra)):
        run_ = lambda y: K.Q.CubicHermiteSpline(fine, np.r_[0., np.cumsum((y[1:] + y[:-1]) / 2) * .001] - np.gradient(y, .001) * .001**2 / 12 + np.gradient(y, .001)[0] * .001**2 / 12, y)
        x = np.clip((r - ra[i]) / h, -3, 3)
        one, over = run_(v)(x), run_(v / (ra[i] + h * fine))(x)
        out, a = r > ra[i], ra[i]
        phi += C[i] * (over - one / r - r * r / (2 * R**3)) + bend[i] * (out * a**3 * (1 / (2 * a) - 1 / r + a / (2 * r * r)) - wall[i] * r * r / (2 * R))
        flow += D[i] * (one / r**2 - r * r / R**4) + tilt[i] * (out * (r - a) * a**3 / r**3 - wall[i] * r * r / R**2)
    return phi, flow


def slice_(g, k, b, ph, P, Xw, X, N, sh):
    """packet.slice_ with phi. `sh`: rows of r, p, w, bare, pull, L2, innermost first, in the order they're taken to stand in."""
    r = g.r
    C = K.Cuts(g, np.sort(sh[:, 0]))
    ra, pa, w, bare, pull, L2 = sh.T
    n = len(ra)
    H, half, rank = (r[:, None] > ra[None, :]).astype(float), np.tri(n, k=-1) + .5 * np.eye(n), np.argsort(np.argsort(ra, kind="stable"), kind="stable")
    d = np.array([g.d1 @ v for v in ph])
    j_, W = near(g, ra)
    ua, slope = np.exp(-2 * b * (W * ph[2][j_]).sum(1)), (W * d[2][j_]).sum(1)
    m2 = bare + pull * ua
    pot = k * (ph[0]**2 / 2 + (ph[0]**4 + 6 * ph[0]**2 * ph[1]**2 + (ph[1]**2 - 2 * np.exp(-2 * b * ph[2]))**2) / 8)
    kk = np.array([k, k, 1.])[:, None]
    yw, Xa, Na = Xw**-.5, np.interp(ra, r, X), np.interp(ra, r, N)
    outer, far = np.maximum.outer(np.arange(n), np.arange(n)), r > max(ra.min() - 12 * g.h, 0.)
    one = lambda y: np.where(far, y, 0.)

    def beyond(y):                                          # from max(r, r_a) to the wall, at the points and at the packets, for every packet a
        c, cw, ca = C.cum(one(y), 1.)
        ca = ca[rank]
        return cw - np.where(H > 0, c[:, None], ca[None, :]), cw - ca[outer]
    invr, inva = 1 / np.maximum(r[:, None], ra[None, :]) - 1 / R, 1 / ra[outer] - 1 / R
    for it in range(60):
        Ea, X3 = np.sqrt(m2 + Xa**2 * (pa**2 + L2 / ra**2)), X**3
        a2, e2, j = (kk * (X3 * P)**2).sum(0), (kk * (X * d)**2).sum(0), -X3 * (kk * P * d).sum(0)
        rho, Jm = a2 / 2 + e2 / 2 + pot, 2 * w * pa * ra
        I, Iw, Ia = C.cum(j * r**3 / X3, 1.)
        Ia = Ia[rank]
        A, Aw, Aa = (I + H @ Jm) * X3 / r**3, (Iw + Jm.sum()) * Xw**3 / R**3, (Ia + half @ Jm) * Xa**3 / ra**3
        t6, S_ = X3 * X3 / r**6, np.cumsum(Jm)
        sq = np.diff(np.r_[0., S_ * S_])

        def steps(v):
            (Pc, Ac), (Pi, Ai) = beyond(v * t6), beyond(v * t6 * 2 * I)
            D0c, D0i = np.diag(Ac), np.diag(Ai)
            return (D0c - Pc) @ sq + (D0i - Pi) @ Jm, D0c @ sq + D0i @ Jm, (D0c - Ac) @ sq + (D0i - Ai) @ Jm
        y, ya = X**-.5, Xa**-.5
        y5, qs, Jy = y**5, 2 * rho + 1.5 * I * I * t6, w * Ea / (2 * ya)
        (sp, sw, sa), a, v = steps(1.5 * y5 * r * r), C.cum(y5 * qs * r * r, 1.)[1], C.cum(y5 * r * r, 1.)[1]
        Kx = -np.sqrt(1.5 * (a + sw + 8 * Jy.sum()) / v)
        c, _, ca = C.cum(-(y5 * (qs - 2 * Kx * Kx / 3) * r * r) / 8, 1.)
        c, ca = c - sp / 8, ca[rank] - sa / 8
        yp, ypa = (c - H @ Jy) / r**2, (ca - half @ Jy) / ra**2
        c, cw, ca = C.cum(c / r**2, -1.)
        ca = ca[rank]
        yn = yw - (cw - c) + invr @ Jy
        Xn, Xan = yn**-2, (yw - (cw - ca) + inva @ Jy)**-2
        q, v = Kx * Kx / 3 + 1.5 * I * I * t6 + a2 - pot, r * r / X3                                        # (rho + p_r + 2 p_t) / 2 of the fields is their flow squared less U
        sp, sw, sa = steps(1.5 * N * v)
        Jn = Na * w * (Ea + Xa**2 * (pa**2 + L2 / ra**2) / Ea)
        Kd = (C.cum(N * q * v, 1.)[1] + sw + Jn.sum()) / C.cum(v, 1.)[1]
        c, _, ca = C.cum(v * (N * q - Kd), 1.)
        c, ca = c + sp, ca[rank] + sa
        Np, Npa = X * (c + H @ Jn) / r**2, Xa * (ca + half @ Jn) / ra**2
        Dp, Da = beyond(X / r**2)
        c, cw, ca = C.cum(X * c / r**2, -1.)
        ca = ca[rank]
        Nn, Nan = 1 - (cw - c) - Dp @ Jn, 1 - (cw - ca) - Da @ Jn
        e = max(np.abs(Xn - X).max(), np.abs(Nn - N).max(), np.abs(Xan - Xa).max(), np.abs(Nan - Na).max())
        X, N, Xa, Na = Xn, Nn, Xan, Nan
        if e < 4e-16 or it > 7 and e < 4e-15:
            break
    if not e < 1e-13:
        raise K.NoAnswer(f"the slice does not settle: {e:.1e}")
    Dp, Da = beyond(1.5 * N * X**3 / r**4)
    c, cw, ca = C.cum(1.5 * N * I * X**3 / r**4, -1.)
    f, fa, Xpa = -(cw - c) - Dp @ Jm, -(cw - ca[rank]) - Da @ Jm, -2 * Xa**1.5 * ypa
    dr = Na * Xa**2 * pa / Ea - ra * fa
    dp = -Npa * Ea - Na * (Xa * Xpa * (pa**2 + L2 / ra**2) - Xa**2 * L2 / ra**3) / Ea + (fa + 1.5 * Na * Aa) * pa + Na * b * pull * ua * slope / Ea
    push = np.zeros(g.M)
    np.add.at(push, j_, W * (2 * w * Na * b * pull * ua / Ea)[:, None] / g.h)
    return dict(X=X, N=N, A=A, Aw=Aw, K=Kx, Kd=Kd, f=f, Xp=-2 * yn**-3 * yp, Np=Np, push=push / r**2, d=d,
                shells=dict(X=Xa, N=Na, E=Ea, Xp=Xpa, Np=Npa, A=Aa, f=fa, dr=dr, dp=dp, areal=ra / Xa, clock=Na * np.sqrt(m2) / Ea, u=ua, slope=slope, U=-(ra / Xa) * (Kx / 3 - Aa / 2), Gam=1 - ra * Xpa / Xa))


def rates(g, k, b, G, ph, P):
    """phi_t = N X^3 P + r f phi',  P_t = r^-2 (r^2 (r f P + (N/X) phi'))' - N X^-3 (its own push), for S, D and phi."""
    r, X, N, B, (s, d, h) = g.r, G["X"], G["N"], g.r * G["f"], ph
    u = np.exp(-2 * b * h)
    force = np.array([s * (1 + .5 * s * s + 1.5 * d * d), d * (-u + .5 * d * d + 1.5 * s * s), k * b * u * (d * d - 2 * u)])
    second, first = np.array([g.d2 @ v for v in ph]), G["d"]
    a = N * X**3 * P + B * first
    c = B * np.array([g.d1 @ v for v in P]) + P * (3 * G["f"] + 1.5 * N * G["A"]) + N / X * (second + 2 * first / r) + (G["Np"] / X - N * G["Xp"] / X**2) * first - N / X**3 * force
    c[2] += G["push"]
    return a, c


def run(M, per, k, b, tau, ph, P, packets, every=1):
    """`ph`, `P`: functions of r for (S, D, the smooth part of phi) and their momentum densities X^-3 x flow. `packets`: rows of r, p, w, bare, pull, L2. X = 1 at the wall at first.
    every=None: only the start, with its jumps in phi'' and P'.
    Returns a row per step: t, X_w, wall mass, K, S, D - sqrt 2, phi and N - 1 at the centre, then r, p, own clock, areal radius and u for every packet; and the meetings."""
    g = Q.Grid(M)
    ph, P, sh, Xw, clock = np.array(ph(g.r)), np.array(P(g.r)), np.array(packets, float), 1., np.zeros(len(packets))
    order, meetings, T, dt = np.argsort(sh[:, 0], kind="stable"), [], [], 1 / per

    def geo(y, G):
        o = order
        G = slice_(g, k, b, *y[:3], G["X"], G["N"], np.column_stack([y[3], sh[:, 2:]])[o])
        G["shells"] = {a: v[np.argsort(o)] for a, v in G["shells"].items()}
        return G

    def rate(G, y):
        a, c = rates(g, k, b, G, y[0], y[1])
        return a, c, y[2] * (G["K"] / 3 - G["Aw"] / 2), np.column_stack([G["shells"]["dr"], G["shells"]["dp"]]), G["shells"]["clock"]

    def note(i, G, y):
        S = G["shells"]
        T.append(np.r_[i * dt, y[2], (R / y[2])**3 * (G["K"] / 3 - G["Aw"] / 2)**2 / 2, G["K"], g.zero(y[0][0]), g.zero(y[0][1] - np.sqrt(2)), g.zero(y[0][2]), g.zero(G["N"] - 1),
                       np.column_stack([y[3], clock, S["areal"], S["u"]]).ravel()])

    def step(y, G, h):
        add = lambda v, h: tuple(a + h * c for a, c in zip(y, v[:4]))
        k1 = rate(G, y)
        y2 = add(k1, h / 2); G2 = geo(y2, G); k2 = rate(G2, y2)
        y3 = add(k2, h / 2); G3 = geo(y3, G2); k3 = rate(G3, y3)
        y4 = add(k3, h); G4 = geo(y4, G3); k4 = rate(G4, y4)
        s = [h / 6 * (a + 2 * c + 2 * d + e) for a, c, d, e in zip(k1, k2, k3, k4)]
        return tuple(a + c for a, c in zip(y, s[:4])), s[4], G4
    G, u, Xa, more = dict(X=np.ones(M), N=np.ones(M)), np.exp(-2 * b * np.interp(sh[:, 0], g.r, ph[2])), np.ones(len(sh)), np.zeros((2, len(sh)))
    for _ in range(40):                                     # the start's slice and the packets' own phi, until they agree
        own, flow = around(g, b, sh, u, Xa, more)
        y = (ph + [0 * own, 0 * own, own], P + [0 * own, 0 * own, flow], Xw, sh[:, :2])
        G, last = geo(y, G), (u, Xa, more)
        u, Xa, more = G["shells"]["u"], G["shells"]["X"], np.array(bends(g, b, G, sh, y[0], y[1]))
        if max(np.abs(a - c).max() for a, c in zip((u, Xa, more), last)) < 1e-13:
            break
    else:
        raise K.NoAnswer("the start does not settle")
    if every is None:
        return more, (g.r, y, G)
    note(0, G, y)
    for i in range(round(tau * per)):
        left = dt
        while left > 0:
            z, cl, G4 = step(y, G, left)
            gap = np.diff(z[3][order, 0])
            if len(gap) == 0 or gap.min() >= 0:
                y, clock, left = z, clock + cl, 0.
                G = geo(y, G4)
                break
            n = int(np.argmin(gap))
            sep = lambda z: float(z[3][order[n + 1], 0] - z[3][order[n], 0])
            lo, hi, at_lo, at_hi = 0., left, sep(y), sep(z)
            for _ in range(40):
                h = lo - at_lo * (hi - lo) / (at_hi - at_lo)
                z, cl, G4 = step(y, G, h)
                miss = sep(z)
                if abs(miss) < 1e-14:
                    break
                lo, at_lo, hi, at_hi = (h, miss, hi, at_hi) if miss > 0 else (lo, at_lo, h, miss)
            if not abs(miss) < 1e-13:
                raise K.NoAnswer(f"the meeting is not located: {miss:.1e}")
            y, clock, left = z, clock + cl, left - h
            order[[n, n + 1]] = order[[n + 1, n]]
            G = geo(y, G4)
            meetings.append([i * dt + dt - left, float(G["shells"]["areal"][order[n]])])
        if (i + 1) % every == 0:
            note(i + 1, G, y)
    return np.array(T), np.array(meetings).reshape(-1, 2), (g.r, y, G)
