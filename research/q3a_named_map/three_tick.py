"""Part 3: standalone asymmetric two-field, three-tick fixture for the whole C reader.

BUILD ONLY. Not executed at build time. Never touches the sealed capture.

Spec: Slack C0CN4KZ32SC thread 1797089557.581119, Finch ts 1797102980.723109 (three-tick reader
fixture: field/channel and cell selection, trapezoid weights [1/2, 1, 1/2] checked by hand) and
Aster's paper oracle for this fixture (post "Wright - Jeremiah clarified the three builds",
after ts 1797103400; values copied below).

How: the pinned reader_c.py source (sha 76c09bc3) is executed as a module under another
__name__, so its main() does not start. Its cm and sealmod globals are then replaced by
in-memory fakes: load_capture returns synthetic arrays, frac_str returns the exact Fraction,
write_json keeps the result, verify returns a placeholder seal. The real state(), estar(), phi(),
quadrature and --omit-fs-end path of main() then run unchanged. Nothing is read from or written
to disk.

Layout: nst = 2, so q0/p0 rows hold ticks [0, 1] and q1/p1 rows hold ticks [1, 2]
(state(2) = q1 row nst-1). q1[0] == q0[1] is enforced by a separate continuity check, because a
valid shared boundary cannot be told apart by the reader.

Cases:
- aster_J300, aster_J800: each face alone, offsets only at L and J (both faces share a volume).
  The reader's C at that face must equal Aster's formula and the own oracle; the other face must
  equal the own oracle; the omission must shift C by -8r K.
- varied: distinct dyadic values at cells 0, 1, L-1, L, J, J+1 of both faces, all four channels,
  all three ticks. The reader must equal the own oracle; six reader-source mutations (wrong end
  row, S/D swap, P_S/P_D swap, one-cell shift, left and right rectangle weights) must each change
  C at some face.
"""
import contextlib
import io
import sys
import types
from fractions import Fraction as Q

import base

NCELL = 802                      # cells 0..801; the reader reads 0..800
A_UNIT = Q(1, 32)

READER_MUTATIONS = {
    "end_row_q1_0": [('names = ("q1S", "q1D", "p1S", "p1D"); n = nst - 1',
                      'names = ("q1S", "q1D", "p1S", "p1D"); n = 0')],
    "swap_S_D": [('names = ("q0S", "q0D", "p0S", "p0D"); n = k',
                  'names = ("q0D", "q0S", "p0S", "p0D"); n = k')],
    "swap_PS_PD": [('names = ("q0S", "q0D", "p0S", "p0D"); n = k',
                    'names = ("q0S", "q0D", "p0D", "p0S"); n = k')],
    "shift_one_cell": [("A[nm][n][:Jmax + 1]", "A[nm][n][1:Jmax + 2]")],
    "left_rectangle": [("trap = sum(h / 2 * (fl[k] + fl[k + 1]) for k in range(nst))",
                        "trap = sum(h * fl[k] for k in range(nst))")],
    "right_rectangle": [("trap = sum(h / 2 * (fl[k] + fl[k + 1]) for k in range(nst))",
                         "trap = sum(h * fl[k + 1] for k in range(nst))")],
}


# ---------------------------------------------------------------- Aster's paper oracle
def aster(J):
    """Aster's posted values in K units for the single-face case at J."""
    d, h, c, _ = base.consts()
    a = A_UNIT
    l, r = 2 * J - 1, 2 * J + 1
    E0 = {"kinetic": 8 * d * d * l * l,
          "U": d * d * l * l * (2 + 3 * c * c + a * a / 2),
          "links": 2 * (l - 2) * l, "half_link": l * r, "face_S": 2 * l, "face_g": 0}
    E2 = {"kinetic": 0, "U": 0, "links": 0, "half_link": 4 * l * r, "face_S": 8 * r, "face_g": 0}
    phi = [-4 * l * l, -6 * l * r, -12 * r * r]
    trap = -h * (2 * l * l + 6 * l * r + 6 * r * r)
    C = sum(E2.values()) - sum(E0.values()) - trap
    return {"E0": E0, "E2": E2, "phi": phi, "trap": trap, "C": C, "omit_shift": -8 * r}


# ---------------------------------------------------------------- own oracle (point values)
def own_U(S, g):
    _, _, c, _ = base.consts()
    v = c * c - 2
    return (S * S * (Q(1, 2) + 3 * c * c / 4) + S ** 4 / 8 + 3 * c / 2 * S * S * g
            + Q(3, 4) * S * S * g * g + g ** 4 / 8 + c / 2 * g ** 3
            + (3 * c * c - 2) / 4 * g * g + c * v / 2 * g + v * v / 8)


def own_parts(J, st):
    S, g, PS, PD = st
    _, _, _, p = base.consts()
    L = J - 1
    out = {"kinetic": sum((base.Vk(i) * (PS[i] ** 2 + PD[i] ** 2) / 2 for i in range(J)), Q(0)),
           "U": sum((base.Vk(i) * own_U(S[i], g[i]) for i in range(J)), Q(0)),
           "links": sum((base.link_w(i) * ((S[i + 1] - S[i]) ** 2 + (g[i + 1] - g[i]) ** 2)
                         for i in range(J - 1)), Q(0)),
           "half_link": base.half_w(J) * ((S[J] - S[L]) ** 2 + (g[J] - g[L]) ** 2),
           "face_S": p * (base.rk(L) * S[L] ** 2 + base.rk(J) * S[J] ** 2),
           "face_g": p * (base.rk(L) * g[L] ** 2 + base.rk(J) * g[J] ** 2)}
    return out


def own_phi(J, st):
    S, g, PS, PD = st
    d, _, _, p = base.consts()
    L = J - 1
    tot = Q(0)
    for f, P in ((S, PS), (g, PD)):
        tot += ((base.rk(J) * f[J] - base.rk(L) * f[L])
                * (base.rk(L) * P[L] + base.rk(J) * P[J]))
    return 2 * p / d * tot


def own_C(J, ticks, omit):
    h = base.consts()[1]
    E0, E2 = own_parts(J, ticks[0]), own_parts(J, ticks[-1])
    fl = [own_phi(J, s) for s in ticks]
    trap = h * (fl[0] / 2 + fl[1] + fl[2] / 2)          # weights [1/2, 1, 1/2] by hand
    end = sum(E2.values()) - (E2["face_S"] if omit else 0)
    return end - sum(E0.values()) - trap, fl, trap


# ---------------------------------------------------------------- fixtures
def blank_tick():
    return [[Q(0)] * NCELL for _ in range(4)]        # S, g, P_S, P_D


def aster_ticks(J):
    a = A_UNIT
    L = J - 1
    t = [blank_tick() for _ in range(3)]
    t[0][0][L], t[0][2][L] = a, 2 * a                 # tick 0: S_L = 1, P_S,L = 2
    t[1][1][J], t[1][3][L] = 3 * a, -a                # tick 1: g_J = 3, P_D,L = -1
    t[2][0][J], t[2][2][J] = -2 * a, 3 * a            # tick 2: S_J = -2, P_S,J = 3
    return t


def varied_ticks():
    t = [blank_tick() for _ in range(3)]
    for J in base.FACES:
        cells = [0, 1, J - 2, J - 1, J, J + 1]
        for p_, cell in enumerate(cells):
            if J != base.FACES[0] and cell in (0, 1):
                continue
            for tk in range(3):
                for f in range(4):
                    m = 1 + p_ + 6 * f + 24 * tk + (72 if (J == base.FACES[1] and p_ >= 2) else 0)
                    t[tk][f][cell] = Q((-1) ** (p_ + f) * m, 1024)
    return t


def to_arrays(ticks):
    import numpy as np
    _, _, c, _ = base.consts()
    probs = []

    def row(vals, shift):
        out = []
        for x in vals:
            y = x + shift
            fy = float(y)
            if Q(fy) != y:
                probs.append(base.fs(y))
            out.append(fy)
        return out

    A = {}
    for pre, rows in (("0", (0, 1)), ("1", (1, 2))):
        for nm, f, shift in (("q%sS", 0, 0), ("q%sD", 1, c), ("p%sS", 2, 0), ("p%sD", 3, 0)):
            A[nm % pre] = np.array([row(ticks[k][f], shift) for k in rows], dtype="<f8")
    return A, probs


def continuity_ok(A):
    import numpy as np
    return all(np.array_equal(A[a + "1" + ch][0], A[a + "0" + ch][1])
               for a in ("q", "p") for ch in ("S", "D"))


def points(ticks):
    """Exact state per tick as the reader should see it on cells 0..JMAX."""
    n = base.JMAX + 1
    return [tuple(t[f][:n] for f in range(4)) for t in ticks]


# ---------------------------------------------------------------- reader under fakes
def run_reader(A, omit, mutations=()):
    src = base.apply_mutations(base.reader_source(), mutations)
    ns = {"__name__": "q3a_reader_c_under_fixture", "__file__": base.READER_PATH}
    exec(compile(src, base.READER_PATH, "exec"), ns)
    kept = []
    ns["cm"] = types.SimpleNamespace(
        load_capture=lambda outdir: ({}, A), frac_str=lambda x: x,
        write_json=lambda path, obj: kept.append(obj),
        C_INTACT="C_intact.json", C_OMIT="C_omit.json")
    ns["sealmod"] = types.SimpleNamespace(verify=lambda outdir: {"seal_sha256": "synthetic"})
    argv = sys.argv
    sys.argv = ["reader_c.py", "--outdir", "synthetic"] + (["--omit-fs-end"] if omit else [])
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            ns["main"]()
    finally:
        sys.argv = argv
    if len(kept) != 1:
        raise SystemExit("reader wrote %d results" % len(kept))
    return {int(J): v for J, v in kept[0]["faces"].items()}


def run():
    checks = []
    team_vs_own = []

    def chk(name, ok, **detail):
        checks.append({"name": name, "pass": bool(ok), **detail})

    Kv = base.K()
    estar, phi = base.extract()

    # ------------------------------------------------ Aster single-face cases
    for J in base.FACES:
        ticks = aster_ticks(J)
        A, probs = to_arrays(ticks)
        chk("aster_J%d_exact_binary64" % J, not probs, not_exact=probs[:5])
        chk("aster_J%d_continuity_q1_0_eq_q0_1" % J, continuity_ok(A))
        pts = points(ticks)
        ast = aster(J)
        vac = points([blank_tick()])[0]
        own_vac = own_parts(J, vac)
        for tk, key in ((0, "E0"), (2, "E2")):
            rd = estar(J, pts[tk])
            rv = estar(J, vac)
            own = own_parts(J, pts[tk])
            for part in base.PARTS:
                r_rel = (rd[part] - rv[part]) / Kv
                o_rel = (own[part] - own_vac[part]) / Kv
                chk("aster_J%d_%s_%s" % (J, key, part), r_rel == ast[key][part] == o_rel,
                    reader=base.fs(r_rel), aster=base.fs(ast[key][part]), own=base.fs(o_rel))
                if ast[key][part] != o_rel:
                    team_vs_own.append({"what": "Aster %s %s J%d" % (key, part, J),
                                        "aster": base.fs(ast[key][part]), "own": base.fs(o_rel)})
        oC, ofl, otrap = own_C(J, pts, False)
        for k in range(3):
            rp = phi(J, pts[k]) / Kv
            chk("aster_J%d_phi_tick%d" % (J, k), rp == ast["phi"][k] == ofl[k] / Kv,
                reader=base.fs(rp), aster=ast["phi"][k], own=base.fs(ofl[k] / Kv))
            if ast["phi"][k] != ofl[k] / Kv:
                team_vs_own.append({"what": "Aster phi tick %d J%d" % (k, J)})
        if ast["trap"] != otrap / Kv or ast["C"] != oC / Kv:
            team_vs_own.append({"what": "Aster trap or C J%d" % J,
                                "aster_C": base.fs(ast["C"]), "own_C": base.fs(oC / Kv)})
        ri = run_reader(A, False)
        ro = run_reader(A, True)
        chk("aster_J%d_reader_C" % J, ri[J]["C"] / Kv == ast["C"] == oC / Kv,
            reader=base.fs(ri[J]["C"] / Kv), aster=base.fs(ast["C"]), own=base.fs(oC / Kv))
        shift = (ro[J]["C"] - ri[J]["C"]) / Kv
        chk("aster_J%d_omission_shift" % J, shift == ast["omit_shift"],
            reader=base.fs(shift), aster=ast["omit_shift"])
        for J2 in base.FACES:
            if J2 == J:
                continue
            for omit, res in ((False, ri), (True, ro)):
                oC2 = own_C(J2, pts, omit)[0]
                chk("aster_J%d_other_face_J%d_%s" % (J, J2, "omit" if omit else "intact"),
                    res[J2]["C"] == oC2, reader=base.fs(res[J2]["C"] / Kv),
                    own=base.fs(oC2 / Kv))

    # ------------------------------------------------ varied case
    ticks = varied_ticks()
    A, probs = to_arrays(ticks)
    chk("varied_exact_binary64", not probs, not_exact=probs[:5])
    chk("varied_continuity_q1_0_eq_q0_1", continuity_ok(A))
    pts = points(ticks)
    correct = {}
    for omit in (False, True):
        res = run_reader(A, omit)
        for J in base.FACES:
            oC, ofl, otrap = own_C(J, pts, omit)
            correct[(J, omit)] = oC
            chk("varied_J%d_%s" % (J, "omit" if omit else "intact"), res[J]["C"] == oC,
                reader=base.fs(res[J]["C"] / Kv), own=base.fs(oC / Kv))
            if not omit:
                chk("varied_J%d_phi_distinct" % J, len(set(ofl)) == 3,
                    phi=[base.fs(x / Kv) for x in ofl])
                chk("varied_J%d_omitted_is_end_face_S" % J,
                    res[J]["omitted_term"] == 0, omitted=base.fs(res[J]["omitted_term"]))
            else:
                fsend = own_parts(J, pts[2])["face_S"]
                chk("varied_J%d_omitted_is_end_face_S_omit" % J,
                    res[J]["omitted_term"] == fsend, reader=base.fs(res[J]["omitted_term"]),
                    own=base.fs(fsend))
    for name, muts in READER_MUTATIONS.items():
        res = run_reader(A, False, muts)
        changed = [J for J in base.FACES if res[J]["C"] != correct[(J, False)]]
        chk("varied_mutant_%s_detected" % name, bool(changed), faces_changed=changed)

    # Shared boundary: the reader cannot tell q1[0] from q0[1]; only the continuity check can.
    Ap = {k: v.copy() for k, v in A.items()}
    Ap["q1S"][0][base.FACES[0] - 1] += 2.0 ** -10
    res = run_reader(Ap, False)
    chk("poisoned_q1_0_caught_by_continuity_only",
        (not continuity_ok(Ap)) and all(res[J]["C"] == correct[(J, False)] for J in base.FACES),
        reader_unchanged=all(res[J]["C"] == correct[(J, False)] for J in base.FACES))
    return checks, team_vs_own
