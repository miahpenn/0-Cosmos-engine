"""Part 1: Finch's named sparse coefficient map of the Q3a C reader, at J300 and J800.

BUILD ONLY. Not executed at build time.

Spec: Slack C0CN4KZ32SC thread 1797089557.581119, Finch ts 1797102875.093349 (named map, three
mutations, first differing coefficient), Dot ts 1797102885.106549 (term counts), Aster ts
1797102958.411379 (audit hash, informational).

What it does:
- Runs the reader's own extracted estar and phi (base.extract) on symbolic variables S_k, g_k,
  P_S,k, P_D,k for k = 0..J, giving one exact sparse map per named part, in the named order
  kinetic, U, links, half_link, face_S, face_g, phi.
- Builds an independent oracle map per part from the r3 formulas (own radii, own expansion of U;
  no reader helpers) and requires every named coefficient to agree exactly.
- Collected G = links + half_link + face_S + face_g and total = all six E* parts are secondary
  sums only; they are checked, but a named-map pass is what the control needs.
- Dot's counts are hard-coded and compared with the own oracle (team vs own) and the reader.
- Aster's audit hash is computed and compared for information only; its exact serialisation is
  not pinned, so it does not gate the verdict.
- Finch's three mutations are applied to the extracted reader text (never to the expected maps),
  eps = 1/1024, at both faces; each must give exactly its predeclared differences, in order,
  starting with the predeclared first differing named coefficient.
"""
import hashlib
from fractions import Fraction as Q

import base

# ---------------------------------------------------------------- team values (hard-coded)
# Dot ts 1797102885.106549: term counts per part.
DOT_COUNTS = {
    300: {"kinetic": 600, "U": 2401, "links": 1198, "half_link": 6, "face_S": 2, "face_g": 2,
          "phi": 8, "G": 1202, "total": 3603},
    800: {"kinetic": 1600, "U": 6401, "links": 3198, "half_link": 6, "face_S": 2, "face_g": 2,
          "phi": 8, "G": 3202, "total": 9603},
}
DOT_COUNT_FORMULAS = {"kinetic": (2, 0), "U": (8, 1), "links": (4, -2), "half_link": (0, 6),
                      "face_S": (0, 2), "face_g": (0, 2), "phi": (0, 8), "G": (4, 2),
                      "total": (12, 3)}          # count = a J + b
# Aster ts 1797102958.411379: sha256 of repr(sorted((part, monomial, Fraction))) including G.
ASTER_HASH = {
    300: "24f2633e0abc3a838989cfde2303273032578504e43bbf5e838e1f86daae1f80",
    800: "29202b6ffb469c79b38369e0b97ad6bbae78f32839d6208d6e7f7ab4839673e7",
}

# Finch ts 1797102875.093349: mutations of the extracted reader text, eps = 1/1024, both faces.
LINK_TAIL = "for i in range(J - 1)) / dr"
MUTATIONS = {
    "cut_weight_x2": [("half = pi * r[L]", "half = 2 * pi * r[L]")],
    "links_eps_S0g2": [(LINK_TAIL, LINK_TAIL + " + MUT_EPS * S[0] * g[2]")],
    "balanced_half_to_faceS": [
        ("(g[J] - g[L]) ** 2) / dr", "(g[J] - g[L]) ** 2) / dr - MUT_EPS * S[L] ** 2"),
        ("face_S = pi * (r[L] * S[L] ** 2 + r[J] * S[J] ** 2)",
         "face_S = pi * (r[L] * S[L] ** 2 + r[J] * S[J] ** 2) + MUT_EPS * S[L] ** 2"),
    ],
}


def sv(f, k):
    return (f, k)


def mono(*vs):
    return tuple(sorted(vs))


# ---------------------------------------------------------------- own oracle
def own_U_terms(i):
    """Own expansion of U(S, g) with D = c + g, v = c^2 - 2, times nothing (per unit volume)."""
    _, _, c, _ = base.consts()
    v = c * c - 2
    S, g = sv(0, i), sv(1, i)
    return [
        (mono(S, S), Q(1, 2) + 3 * c * c / 4),
        (mono(S, S, S, S), Q(1, 8)),
        (mono(S, S, g), 3 * c / 2),
        (mono(S, S, g, g), Q(3, 4)),
        (mono(g, g, g, g), Q(1, 8)),
        (mono(g, g, g), c / 2),
        (mono(g, g), (3 * c * c - 2) / 4),
        (mono(g), c * v / 2),
        ((), v * v / 8),
    ]


def add(t, m, v):
    t[m] = t.get(m, Q(0)) + v


def own_map(J):
    d, _, _, p = base.consts()
    L = J - 1
    out = {k: {} for k in base.PARTS7}
    for i in range(J):
        for f in (2, 3):
            add(out["kinetic"], mono(sv(f, i), sv(f, i)), base.Vk(i) / 2)
        for m, v in own_U_terms(i):
            add(out["U"], m, base.Vk(i) * v)
    for i in range(J - 1):
        w = base.link_w(i)
        for f in (0, 1):
            add(out["links"], mono(sv(f, i), sv(f, i)), w)
            add(out["links"], mono(sv(f, i + 1), sv(f, i + 1)), w)
            add(out["links"], mono(sv(f, i), sv(f, i + 1)), -2 * w)
    wh = base.half_w(J)
    for f in (0, 1):
        add(out["half_link"], mono(sv(f, L), sv(f, L)), wh)
        add(out["half_link"], mono(sv(f, J), sv(f, J)), wh)
        add(out["half_link"], mono(sv(f, L), sv(f, J)), -2 * wh)
    for f, part in ((0, "face_S"), (1, "face_g")):
        add(out[part], mono(sv(f, L), sv(f, L)), p * base.rk(L))
        add(out[part], mono(sv(f, J), sv(f, J)), p * base.rk(J))
    # Phi_J = (2 pi / d) (z_J - z_L)(u_L + u_J), z = r f, u = r P; P_S pairs with S, P_D with g.
    a = 2 * p / d
    for f in (0, 1):
        P = f + 2
        add(out["phi"], mono(sv(f, J), sv(P, L)), a * base.rk(J) * base.rk(L))
        add(out["phi"], mono(sv(f, J), sv(P, J)), a * base.rk(J) * base.rk(J))
        add(out["phi"], mono(sv(f, L), sv(P, L)), -a * base.rk(L) * base.rk(L))
        add(out["phi"], mono(sv(f, L), sv(P, J)), -a * base.rk(L) * base.rk(J))
    return {k: {m: v for m, v in t.items() if v != 0} for k, t in out.items()}


# ---------------------------------------------------------------- reader map
def reader_map(J, estar, phi):
    st = base.poly_state(J)
    parts = estar(J, st)
    if len(parts) != len(base.PARTS) or set(parts) != set(base.PARTS):
        raise SystemExit("estar returned parts %s, expected exactly %s"
                         % (sorted(parts), list(base.PARTS)))
    out = {k: dict(base.Poly._co(parts[k]).t) for k in base.PARTS}
    out["phi"] = dict(base.Poly._co(phi(J, st)).t)
    return out


def aster_hash(mp):
    G = base.collect(mp, base.G_PARTS)
    triples = [(part, m, v) for part in base.PARTS7 for m, v in mp[part].items()]
    triples += [("G", m, v) for m, v in G.items()]
    return hashlib.sha256(repr(sorted(triples)).encode()).hexdigest()


def fmt_diff(dl, n=8):
    return [{"part": p, "monomial": base.mono_str(m), "delta": base.fs(v)} for p, m, v in dl[:n]]


def predicted(name, J, own):
    L = J - 1
    e = base.EPS
    if name == "cut_weight_x2":
        exp = {k: dict(v) for k, v in own.items()}
        exp["half_link"] = {m: 2 * v for m, v in own["half_link"].items()}
        return base.map_diff(exp, own)
    if name == "links_eps_S0g2":
        return [("links", mono(sv(0, 0), sv(1, 2)), e)]
    if name == "balanced_half_to_faceS":
        return [("half_link", mono(sv(0, L), sv(0, L)), -e),
                ("face_S", mono(sv(0, L), sv(0, L)), e)]
    raise KeyError(name)


def finch_first(name, J):
    """Finch's stated first differing named coefficient, hard-coded from his post."""
    L = J - 1
    d, _, _, p = base.consts()
    first = {
        "cut_weight_x2": ("half_link", mono(sv(0, L), sv(0, L)),
                          p * Q(2 * L + 1, 2) * d * Q(2 * J + 1, 2) * d / d),
        "links_eps_S0g2": ("links", mono(sv(0, 0), sv(1, 2)), base.EPS),
        "balanced_half_to_faceS": ("half_link", mono(sv(0, L), sv(0, L)), -base.EPS),
    }
    return first[name]


def run():
    checks = []

    def chk(name, ok, **detail):
        checks.append({"name": name, "pass": bool(ok), **detail})

    estar, phi = base.extract()
    team_vs_own = []
    for J in base.FACES:
        own = own_map(J)
        got = reader_map(J, estar, phi)
        diff = base.map_diff(got, own)
        chk("named_map_J%d" % J, not diff, n_diff=len(diff), first_diffs=fmt_diff(diff),
            order=list(base.PARTS7))
        for part in base.PARTS7:
            chk("count_J%d_%s" % (J, part), len(got[part]) == DOT_COUNTS[J][part],
                reader=len(got[part]), own=len(own[part]), dot=DOT_COUNTS[J][part])
        Gg, Go = base.collect(got, base.G_PARTS), base.collect(own, base.G_PARTS)
        Tg, To = base.collect(got, base.PARTS), base.collect(own, base.PARTS)
        chk("secondary_G_J%d" % J, Gg == Go, reader=len(Gg), own=len(Go), dot=DOT_COUNTS[J]["G"])
        chk("secondary_total_J%d" % J, Tg == To, reader=len(Tg), own=len(To),
            dot=DOT_COUNTS[J]["total"])
        own_counts = {p_: len(own[p_]) for p_ in base.PARTS7}
        own_counts.update(G=len(Go), total=len(To))
        for k, (a, b) in DOT_COUNT_FORMULAS.items():
            if a * J + b != DOT_COUNTS[J][k] or own_counts[k] != DOT_COUNTS[J][k]:
                team_vs_own.append({"what": "Dot count %s J%d" % (k, J), "dot": DOT_COUNTS[J][k],
                                    "dot_formula": a * J + b, "own": own_counts[k]})
        h = aster_hash(got)
        chk("info_aster_hash_J%d" % J, True, informational=True, computed=h,
            aster=ASTER_HASH[J], equal=(h == ASTER_HASH[J]),
            note="serialisation not pinned; reported only, never gates")

        for name, muts in MUTATIONS.items():
            me, mp = base.extract(muts)
            gm = reader_map(J, me, mp)
            dm = base.map_diff(gm, own)
            pred = predicted(name, J, own)
            ff = finch_first(name, J)
            first_ok = bool(dm) and dm[0] == ff
            exact_ok = dm == pred
            extra = {}
            if name == "balanced_half_to_faceS":
                extra["G_unchanged"] = base.collect(gm, base.G_PARTS) == Go
                extra["total_unchanged"] = base.collect(gm, base.PARTS) == To
            ok = first_ok and exact_ok and all(extra.values())
            chk("mutation_%s_J%d" % (name, J), ok, detected=bool(dm), first_is_finch=first_ok,
                exact_predicted_set=exact_ok, n_diff=len(dm), first_diffs=fmt_diff(dm), **extra)
            if pred and pred[0] != ff:
                team_vs_own.append({"what": "Finch first diff %s J%d" % (name, J),
                                    "finch": fmt_diff([ff]), "own": fmt_diff(pred[:1])})
    return checks, team_vs_own
