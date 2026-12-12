"""Part 2: Dot's single-cell D oracle and Aster's r3 flux oracle, on the reader's own estar/phi.

BUILD ONLY. Not executed at build time.

Spec: Slack C0CN4KZ32SC thread 1797089557.581119, Dot ts 1797102885.106549 (D table, symmetric and
odd potential coefficients), Aster ts 1797102958.411379 (flux identity and matrices).

All values in units of K = pi dr / 4096 (pinned binary64 pi and dr). a = 1/32 is the impulse
size; it is not the time step.

D oracle: start S = 0, D = c, zero momenta. Raise or lower raw D at one cell k by a. For each
named part, the one-sided change E(+-) - E(0) must equal
- spatial parts (links, half_link, face_g): Dot's table, the same for both signs;
- U: (sym +- odd) / 2 with sym = 4 d^2 z^2 [(3/2)c^2 - 1 + a^2/4] K and
  odd = 128 d^2 z^2 c [(c^2 - 2) + a^2] K, z = 2k + 1, for k < J; 0 for k >= J;
- kinetic and face_S: 0.
Cases k = 0, L, J at each face. Dot's table is also checked against the own derivation.

Flux oracle: rows f_L, f_J (field impulse a), columns P_L, P_J (momentum impulse a), same field:
the reader's phi must equal Aster's matrices; cross-field pairs and off-face impulses give 0.
Identity: DG[P] + (4 pi / d) sum_{i<J} u_i (z_{i+1} - 2 z_i + z_{i-1}) = Phi, z_{-1} = -z_0,
with G = links + half_link + face_S + face_g from the reader's estar and DG[P] the exact
central difference (G(q + P) - G(q - P)) / 2 (G is quadratic), on fixed dyadic states.
"""
from fractions import Fraction as Q

import base

A_IMP = Q(1, 32)

# Dot ts 1797102885.106549, one-sided spatial change for raw D +- 1/32, in K units.
DOT_D_TABLE = {
    (300, "centre"): {"links": 6, "half_link": 0, "face_g": 0, "sum": 6},
    (300, "L"): {"links": 715206, "half_link": 359999, "face_g": 1198, "sum": 1076403},
    (300, "J"): {"links": 0, "half_link": 359999, "face_g": 1202, "sum": 361201},
    (800, "centre"): {"links": 6, "half_link": 0, "face_g": 0, "sum": 6},
    (800, "L"): {"links": 5107206, "half_link": 2559999, "face_g": 3198, "sum": 7670403},
    (800, "J"): {"links": 0, "half_link": 2559999, "face_g": 3202, "sum": 2563201},
}
# Aster ts 1797102958.411379, rows f_L, f_J; columns P_L, P_J; K units.
ASTER_FLUX = {
    300: [[-717602, -719998], [719998, 722402]],
    800: [[-5113602, -5119998], [5119998, 5126402]],
}


def zero_state():
    n = base.JMAX + 2          # cells 0..801: one spare cell so the J800 off-face probe at J+1 fits
    return [Q(0)] * n, [Q(0)] * n, [Q(0)] * n, [Q(0)] * n


def with_(st, field, cell, val):
    out = [list(x) for x in st]
    out[field][cell] = out[field][cell] + val
    return tuple(out)


# ---------------------------------------------------------------- own derivation
def own_spatial_D(J, k):
    """One-sided spatial change for g_k = a, own formulas, in K units."""
    L = J - 1
    a2 = A_IMP ** 2
    links = Q(0)
    for i in range(J - 1):
        if k in (i, i + 1):
            links += base.link_w(i) * a2
    half = base.half_w(J) * a2 if k in (L, J) else Q(0)
    face = base.consts()[3] * base.rk(k) * a2 if k in (L, J) else Q(0)
    Kv = base.K()
    return {"links": links / Kv, "half_link": half / Kv, "face_g": face / Kv}


def own_U_D(J, k, sign):
    """One-sided U change V_k [U(0, +-a) - U(0, 0)] from the own expansion, in K units."""
    if k >= J:
        return Q(0)
    _, _, c, _ = base.consts()
    v = c * c - 2
    g = sign * A_IMP
    dU = (g ** 4 / 8 + c * g ** 3 / 2 + (3 * c * c - 2) / 4 * g ** 2 + c * v / 2 * g)
    return base.Vk(k) * dU / base.K()


def dot_sym(k, J):
    if k >= J:
        return Q(0)
    d, _, c, _ = base.consts()
    z = 2 * k + 1
    return 4 * d * d * z * z * (Q(3, 2) * c * c - 1 + A_IMP ** 2 / 4)


def dot_odd(k, J):
    if k >= J:
        return Q(0)
    d, _, c, _ = base.consts()
    z = 2 * k + 1
    return 128 * d * d * z * z * c * ((c * c - 2) + A_IMP ** 2)


def run():
    checks = []
    team_vs_own = []

    def chk(name, ok, **detail):
        checks.append({"name": name, "pass": bool(ok), **detail})

    estar, phi = base.extract()
    Kv = base.K()
    chk("K_equals_posted", Kv == base.K_POSTED, K=base.fs(Kv))
    base0 = zero_state()
    base0 = (base0[0], base0[1], base0[2], base0[3])
    E0 = {J: estar(J, base0) for J in base.FACES}

    # ------------------------------------------------ D oracle
    for J in base.FACES:
        L = J - 1
        for label, k in (("centre", 0), ("L", L), ("J", J)):
            dot = DOT_D_TABLE[(J, label)]
            own_sp = own_spatial_D(J, k)
            for part in ("links", "half_link", "face_g"):
                if own_sp[part] != dot[part]:
                    team_vs_own.append({"what": "Dot D table J%d %s %s" % (J, label, part),
                                        "dot": dot[part], "own": base.fs(own_sp[part])})
            if sum(own_sp.values()) != dot["sum"]:
                team_vs_own.append({"what": "Dot D sum J%d %s" % (J, label), "dot": dot["sum"],
                                    "own": base.fs(sum(own_sp.values()))})
            ups = {}
            for sgn in (1, -1):
                st = with_(base0, 1, k, sgn * A_IMP)
                Es = estar(J, st)
                dE = {p: (Es[p] - E0[J][p]) / Kv for p in base.PARTS}
                ups[sgn] = dE
                exp_U = (dot_sym(k, J) + sgn * dot_odd(k, J)) / 2
                ok = (dE["links"] == dot["links"] and dE["half_link"] == dot["half_link"]
                      and dE["face_g"] == dot["face_g"] and dE["kinetic"] == 0
                      and dE["face_S"] == 0 and dE["U"] == exp_U
                      and dE["U"] == own_U_D(J, k, sgn))
                chk("D_J%d_%s_%s" % (J, label, "plus" if sgn > 0 else "minus"), ok,
                    reader={p: base.fs(v) for p, v in dE.items()},
                    dot_spatial=dot, dot_U=base.fs(exp_U), own_U=base.fs(own_U_D(J, k, sgn)))
            sym = {p: ups[1][p] + ups[-1][p] for p in base.PARTS}
            odd = {p: ups[1][p] - ups[-1][p] for p in base.PARTS}
            ok = (sym["U"] == dot_sym(k, J) and odd["U"] == dot_odd(k, J)
                  and sym["links"] + sym["half_link"] + sym["face_g"] == 2 * dot["sum"]
                  and odd["links"] == 0 and odd["half_link"] == 0 and odd["face_g"] == 0)
            if k >= J:
                ok = ok and sym["U"] == 0 and odd["U"] == 0
            chk("D_sym_odd_J%d_%s" % (J, label), ok, sym_U=base.fs(sym["U"]),
                odd_U=base.fs(odd["U"]), dot_sym=base.fs(dot_sym(k, J)),
                dot_odd=base.fs(dot_odd(k, J)))
            if own_U_D(J, k, 1) + own_U_D(J, k, -1) != dot_sym(k, J) or \
                    own_U_D(J, k, 1) - own_U_D(J, k, -1) != dot_odd(k, J):
                team_vs_own.append({"what": "Dot potential coefficients J%d %s" % (J, label)})

    # ------------------------------------------------ flux matrices
    for J in base.FACES:
        L = J - 1
        mat = [[None, None], [None, None]]
        own = [[None, None], [None, None]]
        for f in (0, 1):                       # S with P_S, g with P_D
            for ri, fc in enumerate((L, J)):
                for ci, pc in enumerate((L, J)):
                    st = with_(with_(base0, f, fc, A_IMP), f + 2, pc, A_IMP)
                    val = phi(J, st) / Kv
                    sgn = -1 if fc == L else 1
                    ow = sgn * 2 * (2 * fc + 1) * (2 * pc + 1)
                    if f == 0:
                        mat[ri][ci] = val
                        own[ri][ci] = ow
                    chk("flux_J%d_f%d_r%s_c%s" % (J, f, ri, ci),
                        val == ASTER_FLUX[J][ri][ci] and val == ow, reader=base.fs(val),
                        aster=ASTER_FLUX[J][ri][ci], own=ow)
        if own != ASTER_FLUX[J]:
            team_vs_own.append({"what": "Aster flux matrix J%d" % J, "aster": ASTER_FLUX[J],
                                "own": own})
        zeros = []
        for f in (0, 1):
            for fc in (L, J):
                for pc in (L, J):
                    zeros.append(("cross", f, fc, 3 - f, pc))      # S with P_D, g with P_S
            for fc, pc in ((L - 1, L), (J + 1, J), (L, L - 1), (J, J + 1), (0, 0)):
                zeros.append(("offface", f, fc, f + 2, pc))
        bad = []
        for kind, f, fc, P, pc in zeros:
            st = with_(with_(base0, f, fc, A_IMP), P, pc, A_IMP)
            if phi(J, st) != 0:
                bad.append([kind, f, fc, P, pc])
        chk("flux_zeros_J%d" % J, not bad, n_cases=len(zeros), nonzero=bad)

    # ------------------------------------------------ identity DG[P] + B = Phi
    d, _, _, p = base.consts()

    def G_of(J, S, g):
        n = base.JMAX + 1
        E = estar(J, (S, g, [Q(0)] * n, [Q(0)] * n))
        return sum(E[k] for k in base.G_PARTS)

    for J in base.FACES:
        for seed in (1, 2, 3):
            n = base.JMAX + 1
            vals = [[Q(((seed * 7919 + f * 104729 + i * 1299709) % 61) - 30, 1024)
                     for i in range(n)] for f in range(4)]
            S, g, PS, PD = vals
            DG = (G_of(J, [S[i] + PS[i] for i in range(n)], [g[i] + PD[i] for i in range(n)])
                  - G_of(J, [S[i] - PS[i] for i in range(n)],
                         [g[i] - PD[i] for i in range(n)])) / 2
            B = Q(0)
            for f, P in ((S, PS), (g, PD)):
                z = [base.rk(i) * f[i] for i in range(n)]
                u = [base.rk(i) * P[i] for i in range(n)]
                for i in range(J):
                    zm = -z[0] if i == 0 else z[i - 1]
                    B += u[i] * (z[i + 1] - 2 * z[i] + zm)
            B *= 4 * p / d
            ph = phi(J, (S, g, PS, PD))
            chk("identity_J%d_seed%d" % (J, seed), DG + B == ph,
                lhs_minus_phi=base.fs(DG + B - ph))
    return checks, team_vs_own
