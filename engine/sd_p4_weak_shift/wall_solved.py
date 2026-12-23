"""The "solved wall": the field equations hold on the reflecting wall itself, instead of being left to ghosts that only know the slope is zero. Off by default.

Three things change together, and only together (Finch and Big L, Dec 23 2026; research/sd_p4_f23/CONTRACT.md, section 10):

1. X and N next to the wall are one polynomial 1, z^2 .. z^6 through the wall value and the last five rows, z = (r - 12) / h. H = 0 and the lapse equation
   are asked for at r = 12 with its second derivative. They fix K and Kdot, in place of the two face rows.
2. r^3 A / X^3 = integral of r^3 j / X^3, by the stage action's own quadrature and its own a = M(X)^-1 p. No difference of A and no fit of it at the wall.
3. The matter's basis keeps q' = 0 and q''' + 2 q''/R = 0 at the wall. That is what the round wave equation asks of a field at rest there. The old basis took its last
   slope from one side, which left the rate of the momentum only first order at the wall. Its slopes at the other centres are of five points instead of three.

The shift keeps the operator's own basis. The files CB2 judged are used where they fit and changed nowhere.
"""
from fractions import Fraction as F

import numpy as np
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import splu

from .action import Action, fields, shift_basis
from .geometry_solver import split
from .scaling_proposal import scaled_candidate
from .wall_ops import R, closed
from .wall_ops5 import closed5

NODES = (F(0), *(F(-i, 2) for i in (1, 3, 5, 7, 9)))        # the wall itself, then the last five rows
POWERS = (0, 2, 3, 4, 5, 6)


# ---------- X and N at the wall
def weights(wanted):
    """Weights on NODES that give a linear reading of anything in the span, from what that reading makes of each power."""
    a = [[t**k for t in NODES] + [F(v)] for k, v in zip(POWERS, wanted)]
    for i in range(6):
        j = next(j for j in range(i, 6) if a[j][i])
        a[i], a[j] = a[j], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(6):
            if j != i:
                a[j] = [u - a[j][i] * v for u, v in zip(a[j], a[i])]
    return tuple(row[-1] for row in a)


def ghost(z):
    return weights([F(z)**k for k in POWERS])


def bend():
    """h^2 times the second derivative on the wall."""
    return weights([2 * (k == 2) for k in POWERS])


def _row(m, i, stencil):
    """One row of a five-point difference, on values less the wall's."""
    out = [F(0)] * m
    for j, w in zip(range(i - 2, i + 3), stencil):
        if j < m:
            out[j] += F(w, 12)
        else:
            v = ghost(F(2 * (j - m) + 1, 2))
            for k in range(5):
                out[m - 1 - k] += F(w, 12) * v[k + 1]
    return np.array([float(x) for x in out])


def closure(m):
    """D1, D2 and the second derivative on the wall, and wall_ops5's DA and face, which the equations don't use.

    All of them are for a value less the wall's own: x - x_w, and n as it is. No row sees a constant, so the wall value needs no weight, and it leaves no rounding of x_w / h^2."""
    if type(m) is not int or m < 8:
        raise ValueError("eight rows or more")
    h = R / m
    D1, D2 = closed(m)[:2]
    bent = np.zeros(m)
    for i in (m - 2, m - 1):
        D1[i] = _row(m, i, (1, -8, 0, 8, -1)) / h
        D2[i] = _row(m, i, (-1, 16, -30, 16, -1)) / h**2
    bent[-1:-6:-1] = [float(v) / h**2 for v in bend()[1:]]
    _, _, DA, face = closed5(m)
    return dict(D1=D1, D2=D2, bent=bent, DA=DA, face=face)


# ---------- the matter
def basis(n, R, r):
    """Values and slopes at r of the field held at n shell centres: cubics in t = r^2 between centres, and beyond the last one alpha + beta (z^2 - 5 z^3 / (6 R^2)), z = t - R^2."""
    r = np.asarray(r)
    if n < 5 or R <= 0 or np.any((r < 0) | (r > R)):
        raise ValueError("mesh")
    t, i = ((np.arange(n) + .5) * R / n)**2, np.arange(n)
    j = (i - 2).clip(0, n - 5)[:, None] + np.arange(5)
    at, slope = t[j], np.zeros((n, 5))
    for a in range(5):                                      # the slope at each centre of the quartic through five
        rest = [b for b in range(5) if b != a]
        slope[:, a] = sum(np.prod([t - at[:, b] for b in rest if b != c], 0) for c in rest) / np.prod([at[:, a] - at[:, b] for b in rest], 0)
    tail, dtail = lambda z: z * z - 5 * z**3 / (6 * R * R), lambda z: 2 * z - 5 * z * z / (2 * R * R)
    z1, z2 = t[-1] - R * R, t[-2] - R * R
    D = csr_matrix((slope.ravel(), (i.repeat(5), j.ravel())), shape=(n, n)).tolil()
    D[n - 1, :] = 0
    D[n - 1, n - 1] = dtail(z1) / (tail(z1) - tail(z2))
    D[n - 1, n - 2] = -D[n - 1, n - 1]
    D = D.tocsr()
    k = (np.searchsorted(t, r * r) - 1).clip(0, n - 2)
    d = t[k + 1] - t[k]
    z, y, out, I = (r * r - t[k]) / d, r * r - R * R, r * r > t[-1], eye(n, format="csr")
    blocks = I[k], I[k + 1], D[k], D[k + 1]
    mat = lambda inside, end: sum(diags(np.where(out, u, v)) @ A for v, u, A in zip(inside, end, blocks)).tocsr()
    P = mat([(1 + 2 * z) * (1 - z)**2, z * z * (3 - 2 * z), d * z * (1 - z)**2, d * z * z * (z - 1)], [0, 1, 0, (tail(y) - tail(z1)) / dtail(z1)])
    G = diags(2 * r) @ mat([6 * z * (z - 1) / d, 6 * z * (1 - z) / d, (1 - z) * (1 - 3 * z), z * (3 * z - 2)], [0, 0, 0, dtail(y) / dtail(z1)])
    return P, G


_nodes = {}


def _at_nodes(n, m, order):
    """What the quadrature needs and no stage changes."""
    if (n, m, order) not in _nodes:
        z, w = np.polynomial.legendre.leggauss(order)
        r = ((np.arange(2 * n)[:, None] + (1 + z) / 2) * R / (2 * n)).ravel()
        shift, shift_df = shift_basis(m, R, r)
        _nodes[n, m, order] = r, np.tile(w, 2 * n) * R / (4 * n), *basis(n, R, r), diags(r) @ shift, shift_df
    return _nodes[n, m, order]


class WallAction(Action):
    """The judged action with the matter basis above. Everything it does is inherited: only where P and G come from is new."""

    def __init__(self, R_, N, L, T, u, b, beta, order=16):
        n = self.n = len(N)
        if R_ != R or n % len(b) or order < 14:
            raise ValueError("nested grids and order >=14 required")
        if any(v.shape != (n,) or np.any(v.real <= 0) for v in (N, L, T, u)):
            raise ValueError("positive shell data required")
        if not all(np.isfinite(v).all() for v in (N, L, T, u, b, beta)):
            raise ValueError("nonfinite")
        self.R, self.beta = R_, beta
        self.r, w, self.P, self.G, self.S, self.shift_df = _at_nodes(n, len(b), order)
        self.i = np.arange(n).repeat(2 * order)
        self.N, self.L, self.u = (v[self.i] for v in (N, L, u))
        self.w = w * 4 * np.pi * self.r * self.r * self.L * T[self.i]**2
        self.B = self.S @ b
        self.M = self.P.T @ diags(self.w) @ self.P
        self.W = self.P.T @ diags(self.w * self.N) @ self.P
        self.lu = splu(self.M.tocsc())

    def point(self, q, p, r, L, u):
        P, G = basis(self.n, self.R, r)
        return fields(P @ q, P @ self.solve(p), G @ q, L, u, self.beta)[0]

    def moment(self, q, p, m):
        """The integral of r^3 j / X^3 up to each of the m row centres, and to the wall. They all fall on ends of the half-shell panels."""
        f = -self.w * self.r * ((self.P @ self.solve(p)) * (self.G @ q)).sum(1) / (4 * np.pi)
        c = np.r_[0., np.cumsum(f.reshape(2 * self.n, -1).sum(1))]
        return np.r_[c[(2 * np.arange(m) + 1) * (self.n // m)], c[-1]]


def candidate(q, v, N, X, u, beta, m, unit):
    """shift_proposal.candidate with this action: the shift from the wanted velocity, by the complete system, and how far the velocity then is from the wanted one."""
    t = WallAction(R, N, 1 / X, 1 / X, u, np.zeros(m), beta)
    H = (t.shift_df.T @ t.shift_df.multiply(((2 / 3) * t.w * t.r**2 / t.N)[:, None])).toarray()
    lu, grad, rhs = splu(t.W.tocsc()), t.G @ q, np.zeros(m)
    for c in range(2):
        C = (t.P.T @ t.S.multiply((t.w * grad[:, c])[:, None])).toarray()
        H += unit * C.T @ lu.solve(C)
        rhs += unit * C.T @ lu.solve(t.M @ v[:, c])
    b, _ = scaled_candidate(H, rhs)
    a = WallAction(R, N, 1 / X, 1 / X, u, b, beta)
    return b, a.evaluate(q, a.lift(q, v))["dq"] - v


# ---------- the solve: the same unknowns as geometry_solver, x, A, K, n, Kdot
def first(warm, c, x_w):
    """Where to start from: the last solve, with its X moved to the new wall value. A wall value that doesn't fit its rows reads as a second derivative of 1 / h^2, and Newton can
    then leave the branch."""
    z = np.array(warm)
    m = (len(z) - 2) // 3
    z[:m] += x_w - float(c["face"] @ z[:m])
    return z


def equations(z, src, at, load, c, x_w):
    """H on the rows, A against its integral, H on the wall, the lapse equation on the rows, and on the wall. `at`: the sources on the wall. `load`: the integral."""
    x, A, K, n1, Kd = split(z)
    m = len(x)
    r = (np.arange(m) + .5) * R / m
    X, X_w, A_w = 1 + x, 1 + x_w, (1 + x_w)**3 * load[-1] / R**3
    y = x - x_w
    dx, dn = c["D1"] @ y, c["D1"] @ n1
    rho, _, pr, pt = src[:4]
    H = 4 * X * (c["D2"] @ y + 2 * dx / r) - 6 * dx**2 + 2 * K * K / 3 - 1.5 * A * A - 2 * rho
    C = X**2 * (c["D2"] @ n1 + (2 / r - dx / X) * dn) - (1 + n1) * (K * K / 3 + 1.5 * A * A + .5 * (rho + pr + 2 * pt)) + Kd
    H_w = 4 * X_w * (c["bent"] @ y) + 2 * K * K / 3 - 1.5 * A_w**2 - 2 * at[0]
    C_w = X_w**2 * (c["bent"] @ n1) - (K * K / 3 + 1.5 * A_w**2 + .5 * (at[0] + at[2] + 2 * at[3])) + Kd
    return np.r_[H, A - (X / r)**3 * load[:-1], H_w, C, C_w]


def jacobian(z, src, load, c, x_w):
    """Exact derivative of equations() at fixed sources."""
    x, A, K, n1, _ = split(z)
    m = len(x)
    r = (np.arange(m) + .5) * R / m
    X, y, dn = 1 + x, x - x_w, c["D1"] @ n1
    dx = c["D1"] @ y
    lx, rho, pr, pt, D1, D2 = dx / X, src[0], src[2], src[3], c["D1"], c["D2"]
    Q, G = K * K / 3 + 1.5 * A * A + .5 * (rho + pr + 2 * pt), D2 @ n1 + (2 / r - lx) * dn
    by = lambda a, B: a[:, None] * B
    J = np.zeros((3 * m + 2, 3 * m + 2))
    h, a, k, n, d = slice(0, m), slice(m, 2 * m), 2 * m, slice(2 * m + 1, 3 * m + 1), 3 * m + 1
    J[h, h] = np.diag(4 * (D2 @ y + 2 * dx / r)) + by(4 * X, D2) + by(8 * X / r - 12 * dx, D1)
    J[h, a], J[h, k] = np.diag(-3 * A), 4 * K / 3
    J[a, h], J[a, a] = np.diag(-3 * X**2 / r**3 * load[:-1]), np.eye(m)
    J[k, h], J[k, k] = 4 * (1 + x_w) * c["bent"], 4 * K / 3
    J[n, h] = np.diag(2 * X * G + dn * dx) - by(X * dn, D1)
    J[n, a], J[n, k] = np.diag(-3 * (1 + n1) * A), -(1 + n1) * 2 * K / 3
    J[n, n], J[n, d] = by(X**2, D2 + by(2 / r - lx, D1)) - np.diag(Q), 1.
    J[d, n], J[d, k], J[d, d] = (1 + x_w)**2 * c["bent"], -2 * K / 3, 1.
    return J


def blocks(res):
    m = (len(res) - 2) // 3
    top = lambda a: float(np.max(np.abs(a)))
    return dict(H=top(res[:m]), Aintegral=top(res[m:2 * m]), Hwall=abs(float(res[2 * m])), cmc=top(res[2 * m + 1:3 * m + 1]), Cwall=abs(float(res[3 * m + 1])))


def raw(z, src, at, load, c, x_w):
    """Two witnesses the solve doesn't use: H on the wall by a fit through the wall value and six rows that assumes no slope, and M by differences of A on the rows."""
    x, A, K, _, _ = split(z)
    m = len(x)
    r, h, X_w = (np.arange(m) + .5) * R / m, R / m, 1 + x_w
    fit = np.linalg.solve(np.vander(np.r_[0., -(np.arange(6) + .5)], 7, increasing=True), np.r_[0., x[-1:-7:-1] - x_w])
    d1, d2 = fit[1] / h, 2 * fit[2] / h**2
    H = 4 * X_w * (d2 + 2 * d1 / R) - 6 * d1**2 + 2 * K * K / 3 - 1.5 * (X_w**3 * load[-1] / R**3)**2 - 2 * at[0]
    M = c["DA"] @ A + 3 * A * (1 / r - c["D1"] @ (x - x_w) / (1 + x)) - src[1]
    return dict(H_raw=float(H), M_raw=float(np.abs(M).max()), M_raw_last=float(M[-1]))
