"""Q3a static spatial controls: standalone exact-rational checks of the C reader's energy.

BUILD ONLY. Not executed at build time (Finch: "No execution"); only syntax and import
checks were run. Running it needs a separate go.

Source of the proposals: Slack C0CN4KZ32SC, thread ts 1797089557.581119, after the Q3a
dry-control run (Aster r1/r2 link control and mixed cross-check, Finch's i=0 addition,
Aster r3 diagonal oracle, Finch's same-cell total-energy term and distance-two
counterexample).

What is evaluated: the C reader's own energy expressions, extracted verbatim at run time
from research/q3a_dry_control/reader_c.py (pinned by sha256 below, unchanged since
30750b67): the radius and volume lists (lines 34-35), U (47-50) and estar (52-63). They are
executed in a closure with exact Fractions of the pinned binary64 dr, c and pi. No sealed
capture, no state loading, no evolution, no engine import.

What it is compared with: an oracle in this file only, written from the integer
polynomials with its own affine radii r_k = (2k+1) d / 2; it does not use the reader's r,
V or link sum.

Controls
 1a S-link negation (Aster r1, index set r2 = {0,199,299,499,799,800}): S = +1/64 on every
    cell, D = c, momenta 0; negate S on cells 0..i. One jump of 1/32 at link i.
    Expected E_J(neg) - E_J(base) = W_i * m(i,J), W_i = p d (2i+1)(2i+3)/2048,
    m = 1 for i <= J-2, 1/2 for i = J-1, else 0; all of it in links (or half_link).
    Unchanged baseline and reversed comparison included (reversal checks sign only).
    J800 mutant: skip link i=499 in the end-state (negated) interior-link sum only.
    Mutant minus intact must be exactly (0, -W_499) in face order (300, 800).
 1b Adjacent mixed differences (Aster cross-check, same r2 set): S = 0, D = c, momenta 0.
    E(a,b) adds a to field X at cell i and b to field Y at cell i+1, a = b = h = 1/32.
    E(h,h) - E(h,0) - E(0,h) + E(0,0) = -2 W_i m(i,J) for S/S and D/D, exactly 0 for S/D
    and D/S; every other named part exactly 0.
 2  Diagonal oracle (Aster r3): G = links + half_link + face_S + face_g equals
    (p/d)[4|z_0|^2 + 2 sum_{i=0}^{J-2} |z_{i+1}-z_i|^2 + |z_J - z_L|^2], z_k = r_k (S_k, g_k).
    A single h impulse in either field at cell k gives G/h^2 = (p/d) r_k^2 x
    6 (k=0), 4 (1..J-2), 3 (L), 1 (J), 0 (k > J). Same-cell S/g mixed difference of G = 0.
 3  Same-cell total energy (Finch): at (S,D) = (0,c), four-corner mixed difference with
    S += a, D += b at the same cell k: (3/4) V_k a^2 (2cb + b^2) for k < J, 0 for k >= J,
    with a = h and b = +h and -h. Checked by named part: U carries it, G and kinetic are 0.
 4  Distance-two counterexample (Finch), must-fail mutant: add eps S_0 g_2 (eps = 1/1024)
    to the extracted links expression. It must pass controls 1a, 1b, 2 and 3 and fail the
    distance-two probe (S at cell 0, D at cell 2), whose intact value is exactly 0.
 5  Same-cell G mutant (Finch's coverage gap): add eps S_199 g_199 to the links expression.
    It must pass 1a, 1b, 4 and every single-field diagonal, and fail only the same-cell
    checks at cell 199 (control 2 G mixed by eps h^2; control 3 links part and total by
    eps h b for b = +h and -h).

Second expected source: Finch's exact table (Slack, same thread, after ts
1797101843.958449) is hard-coded as multiples of K = pi_repr dr_repr / 4096 and checked
against this file's oracle first; the reader and mutants are still evaluated, and a
mismatch makes the final verdict FAIL (no early stop). Both agree on paper. The J800 mutant
is read two ways: single-jump energy difference (-W_499 = -1999998 K) and four-corner mixed
difference (+2 W_499 = +3999996 K), zero at J300.

Scope (Finch, Aster): the extracted expressions and the audited faces only. Not tested
here: capture-to-state indexing, binary64-to-rational conversion of captured rows,
start/end selection, trapezoid weights, flux, the omission switch, manifest and seal, R,
KDK evolution, runtime arithmetic. The six links are a targeted sample, not a proof of all
7J+3 quadratic coefficients. Mutations are applied to the extracted source text, never to
the expected values.

Usage (needs a go): python3 -I static_spatial_controls.py [--out result.json]
Exit 0 only if every intact check passes and both mutants behave as predeclared.
"""
import argparse
import ast
import hashlib
import json
import os
import sys
import textwrap
from fractions import Fraction as Q

HERE = os.path.dirname(os.path.abspath(__file__))
READER_PATH = os.path.normpath(os.path.join(HERE, "..", "q3a_dry_control", "reader_c.py"))
READER_SHA256 = "76c09bc3e4dbb9021eccd9b71ee5167ad0743ad1e3eca8caa496e2a7ad5ae291"
SPEC_PATH = os.path.normpath(os.path.join(HERE, "..", "q3a_dry_control", "spec.py"))

# Pinned represented constants (same bit patterns as spec.py; checked against it at run time).
DR_HEX = "0x1.999999999999ap-5"      # 0.05
C_HEX = "0x1.6a09e667f3bcdp+0"       # sqrt(2) as binary64
PI_HEX = "0x1.921fb54442d18p+1"      # pi as binary64
JMAX = 800                           # reader_c.py line 33: max(spec.FACES)
FACES = (300, 800)
NC = 802                             # cells 0..801; cell 801 is read by neither face

H = Q(1, 32)                         # impulse / increment, exactly representable
S_LINK = Q(1, 64)                    # link-control amplitude (jump 2 * 1/64 = 1/32)
LINK_I = (0, 199, 299, 499, 799, 800)            # r2
MUT_SKIP_I = 499                                 # J800 mutant link
MUT_EPS = Q(1, 1024)                             # distance-two mutant coefficient
DIAG_K = (0, 1, 199, 298, 299, 300, 301, 798, 799, 800, 801)
SAME_K = DIAG_K
PARTS = ("kinetic", "U", "links", "half_link", "face_S", "face_g")
G_PARTS = ("links", "half_link", "face_S", "face_g")
FIELDS = ("S", "D")                  # field index 0 = S, 1 = g = D - c

# Source mutations (applied to the extracted estar text; each must match exactly once).
LINK_TAIL = "for i in range(J - 1)) / dr"
MUT_SKIP_TEXT = "for i in range(J - 1) if i != %d) / dr" % MUT_SKIP_I
MUT_D2_TEXT = "for i in range(J - 1)) / dr + MUT_EPS * S[0] * g[2]"
MUT_SC_K = 199                                   # same-cell G mutant cell (Finch's coverage gap)
MUT_SC_TEXT = "for i in range(J - 1)) / dr + MUT_EPS * S[%d] * g[%d]" % (MUT_SC_K, MUT_SC_K)

# Finch's independent exact table (Slack C0CN4KZ32SC, thread ts 1797089557.581119, his post
# after ts 1797101843.958449), hard-coded as a second expected source. All values are
# multiples of K = pi_repr * dr_repr / 4096. Wright's own derivation agrees on every entry.
FINCH_K = Q(3185953450396557943612684691335, 83076749736557242056487941267521536)
FINCH_MIXED = {  # S/S and D/D four-corner mixed difference, (J300, J800)
    0: (-12, -12), 199: (-639996, -639996), 299: (-719998, -1439996),
    499: (0, -3999996), 799: (0, -5119998), 800: (0, 0)}
FINCH_DIAG = {  # single impulse h = 1/32, either field: G multiplier factor * (2k+1)^2
    300: {0: 6, 1: 36, 299: 1076403, 300: 361201, 301: 0},
    800: {0: 6, 1: 36, 799: 7670403, 800: 2563201, 801: 0}}
FINCH_MUT_4C = (0, 3999996)      # drop i499: mutant minus intact, four-corner mixed
FINCH_MUT_JUMP = (0, -1999998)   # drop i499: mutant minus intact, single-jump energy difference


def consts():
    return (Q(float.fromhex(DR_HEX)), Q(float.fromhex(C_HEX)), Q(float.fromhex(PI_HEX)))


def fs(x):
    x = Q(x)
    return "%d/%d" % (x.numerator, x.denominator)


# ---------------------------------------------------------------- reader extraction
def load_reader(mutation=None):
    """Return (estar, extracted_source) from reader_c.py, optionally with one text mutation."""
    with open(READER_PATH, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    if sha != READER_SHA256:
        raise SystemExit("reader_c.py sha256 %s != pinned %s" % (sha, READER_SHA256))
    src = raw.decode("utf-8")
    lines = src.splitlines(keepends=True)
    tree = ast.parse(src)
    mains = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main"]
    if len(mains) != 1:
        raise SystemExit("reader_c.py: expected one main()")

    def seg(node):
        return textwrap.dedent("".join(lines[node.lineno - 1:node.end_lineno]))

    assigns = {"r": None, "V": None}
    defs = {"U": None, "estar": None}
    for n in mains[0].body:
        if (isinstance(n, ast.Assign) and len(n.targets) == 1
                and isinstance(n.targets[0], ast.Name) and n.targets[0].id in assigns):
            if assigns[n.targets[0].id] is not None:
                raise SystemExit("reader_c.py: %s assigned twice" % n.targets[0].id)
            assigns[n.targets[0].id] = seg(n)
        elif isinstance(n, ast.FunctionDef) and n.name in defs:
            if defs[n.name] is not None:
                raise SystemExit("reader_c.py: %s defined twice" % n.name)
            defs[n.name] = seg(n)
    missing = [k for k, v in list(assigns.items()) + list(defs.items()) if v is None]
    if missing:
        raise SystemExit("reader_c.py: missing %s" % missing)

    estar_src = defs["estar"]
    if estar_src.count(LINK_TAIL) != 1:
        raise SystemExit("reader_c.py: link-sum text not found exactly once")
    if mutation is not None:
        estar_src = estar_src.replace(LINK_TAIL, mutation)
    code = "\n".join([assigns["r"], assigns["V"], defs["U"], estar_src])
    d, c, p = consts()
    ns = {"Q": Q, "dr": d, "c": c, "pi": p, "Jmax": JMAX, "MUT_EPS": MUT_EPS}
    exec(compile(code, "<reader_c.py extract>", "exec"), ns)
    return ns["estar"], code


# ---------------------------------------------------------------- independent oracle
def rk(k):
    d, _, _ = consts()
    return Q(2 * k + 1, 2) * d


def Vk(k):
    d, _, p = consts()
    return 4 * p * rk(k) ** 2 * d


def W(i):
    d, _, p = consts()
    return p * d * (2 * i + 1) * (2 * i + 3) / 2048


def link_mult(i, J):
    if i <= J - 2:
        return Q(1)
    if i == J - 1:
        return Q(1, 2)
    return Q(0)


def diag_coef(k, J):
    if k == 0:
        return Q(6)
    if 1 <= k <= J - 2:
        return Q(4)
    if k == J - 1:
        return Q(3)
    if k == J:
        return Q(1)
    return Q(0)


def G_r3(J, st):
    d, _, p = consts()
    S, g = st[0], st[1]
    z = [(rk(k) * S[k], rk(k) * g[k]) for k in range(J + 1)]

    def n2(a, b):
        return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2

    L = J - 1
    tot = 4 * (z[0][0] ** 2 + z[0][1] ** 2)
    tot += 2 * sum(n2(z[i + 1], z[i]) for i in range(J - 1))
    tot += n2(z[J], z[L])
    return p / d * tot


# ---------------------------------------------------------------- states and helpers
def zero_state():
    return ([Q(0)] * NC, [Q(0)] * NC, [Q(0)] * NC, [Q(0)] * NC)


def bump(st, adds):
    """adds: list of (field_index, cell, increment)."""
    S, g, PS, PD = (list(a) for a in st)
    for fld, k, v in adds:
        (S if fld == 0 else g)[k] += v
    return (S, g, PS, PD)


def mixed(E, J, st0, add_a, add_b):
    """Four-corner mixed difference by named part."""
    Eab = E(J, bump(st0, [add_a, add_b]))
    Ea0 = E(J, bump(st0, [add_a]))
    E0b = E(J, bump(st0, [add_b]))
    E00 = E(J, st0)
    return {k: Eab[k] - Ea0[k] - E0b[k] + E00[k] for k in PARTS}


def total(parts):
    return sum(parts[k] for k in PARTS)


def gsum(parts):
    return sum(parts[k] for k in G_PARTS)


def rec(out, control, label, J, expected, got):
    out.append({"control": control, "case": label, "face": J,
                "expected": fs(expected), "got": fs(got), "pass": Q(expected) == Q(got)})


def check_parts(out, control, label, J, exp_parts, got_parts):
    for k in PARTS:
        rec(out, control, "%s part=%s" % (label, k), J, exp_parts.get(k, Q(0)), got_parts[k])
    rec(out, control, "%s total" % label, J, sum(exp_parts.values(), Q(0)), total(got_parts))


# ---------------------------------------------------------------- controls
def control_1a(E_base, E_end):
    out = []
    base = ([S_LINK] * NC, [Q(0)] * NC, [Q(0)] * NC, [Q(0)] * NC)
    base_copy = ([S_LINK] * NC, [Q(0)] * NC, [Q(0)] * NC, [Q(0)] * NC)
    diffs = {}
    for J in FACES:
        Eb = E_base(J, base)
        Ebc = E_base(J, base_copy)
        rec(out, "1a", "unchanged baseline", J, Q(0), total(Ebc) - total(Eb))
        for i in LINK_I:
            neg = ([-S_LINK if k <= i else S_LINK for k in range(NC)],
                   [Q(0)] * NC, [Q(0)] * NC, [Q(0)] * NC)
            En = E_end(J, neg)
            got = {k: En[k] - Eb[k] for k in PARTS}
            exp = {}
            if i <= J - 2:
                exp["links"] = W(i)
            elif i == J - 1:
                exp["half_link"] = W(i) / 2
            check_parts(out, "1a", "negate 0..%d" % i, J, exp, got)
            rec(out, "1a", "reversed 0..%d" % i, J, -W(i) * link_mult(i, J), total(Eb) - total(En))
            diffs[(i, J)] = total(got)
    return out, diffs


def control_1b(E):
    out = []
    totals = {}
    st0 = zero_state()
    for J in FACES:
        for i in LINK_I:
            for X in (0, 1):
                for Y in (0, 1):
                    got = mixed(E, J, st0, (X, i, H), (Y, i + 1, H))
                    exp = {}
                    if X == Y:
                        if i <= J - 2:
                            exp["links"] = -2 * W(i)
                        elif i == J - 1:
                            exp["half_link"] = -W(i)       # -2 W_i x 1/2
                    lab = "%s@%d/%s@%d" % (FIELDS[X], i, FIELDS[Y], i + 1)
                    check_parts(out, "1b", lab, J, exp, got)
                    if X == Y:
                        rec(out, "1b", "%s Finch table" % lab, J,
                            FINCH_MIXED[i][FACES.index(J)] * FINCH_K, total(got))
                    totals[(i, J, X, Y)] = total(got)
    return out, totals


def control_2(E):
    out = []
    d, _, p = consts()
    st0 = zero_state()
    for J in FACES:
        G0 = gsum(E(J, st0))
        rec(out, "2", "G(0)", J, Q(0), G0)
        rec(out, "2", "G_r3(0)", J, Q(0), G_r3(J, st0))
        for X in (0, 1):
            for k in DIAG_K:
                imp = bump(st0, [(X, k, H)])
                Gi = gsum(E(J, imp))
                exp = H * H * (p / d) * rk(k) ** 2 * diag_coef(k, J)
                rec(out, "2", "impulse %s@%d" % (FIELDS[X], k), J, exp, Gi - G0)
                rec(out, "2", "r3 form %s@%d" % (FIELDS[X], k), J, G_r3(J, imp), Gi)
                if k in FINCH_DIAG[J]:
                    rec(out, "2", "impulse %s@%d Finch table" % (FIELDS[X], k), J,
                        FINCH_DIAG[J][k] * FINCH_K, Gi - G0)
        for k in DIAG_K:
            m = mixed(E, J, st0, (0, k, H), (1, k, H))
            rec(out, "2", "G same-cell S/D @%d" % k, J, Q(0), gsum(m))
    return out


def control_3(E):
    out = []
    _, c, _ = consts()
    st0 = zero_state()
    for J in FACES:
        for k in SAME_K:
            for b in (H, -H):
                m = mixed(E, J, st0, (0, k, H), (1, k, b))
                exp = {}
                if k < J:
                    exp["U"] = Q(3, 4) * Vk(k) * H * H * (2 * c * b + b * b)
                check_parts(out, "3", "same-cell S+%s D%+d/32 @%d" % (fs(H), int(b * 32), k), J, exp, m)
    return out


def control_4(E):
    out = []
    st0 = zero_state()
    for J in FACES:
        m = mixed(E, J, st0, (0, 0, H), (1, 2, H))
        check_parts(out, "4", "distance-two S@0/D@2", J, {}, m)
    return out


def failures(checks):
    return [c for c in checks if not c["pass"]]


def oracle_vs_finch():
    """Wright's oracle against Finch's table: paper agreement, recorded as checks."""
    out = []
    d, _, p = consts()
    rec(out, "oracle", "K = pi dr / 4096", 0, p * d / 4096, FINCH_K)
    for i, pair in FINCH_MIXED.items():
        for J, v in zip(FACES, pair):
            rec(out, "oracle", "mixed i=%d" % i, J, -2 * W(i) * link_mult(i, J), v * FINCH_K)
    for J, tab in FINCH_DIAG.items():
        for k, v in tab.items():
            rec(out, "oracle", "diag k=%d" % k, J, H * H * (p / d) * rk(k) ** 2 * diag_coef(k, J),
                v * FINCH_K)
    for J, v4, vj in zip(FACES, FINCH_MUT_4C, FINCH_MUT_JUMP):
        own = W(MUT_SKIP_I) if J == 800 else Q(0)
        rec(out, "oracle", "mutant 499 four-corner", J, 2 * own, v4 * FINCH_K)
        rec(out, "oracle", "mutant 499 single jump", J, -own, vj * FINCH_K)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    args = ap.parse_args()

    sys.path.insert(0, os.path.dirname(SPEC_PATH))
    import spec  # noqa: E402  (consistency check of the pins only)
    pin_probs = []
    if (spec.DR_HEX, spec.C_HEX, spec.PI_HEX) != (DR_HEX, C_HEX, PI_HEX):
        pin_probs.append("hex pins differ from spec.py")
    if max(spec.FACES) != JMAX or tuple(spec.FACES) != FACES:
        pin_probs.append("faces differ from spec.py")

    # The two oracles are compared first; a mismatch fails the final verdict (no early stop).
    oracles = oracle_vs_finch()
    oracles_ok = not failures(oracles)

    E, src = load_reader()
    E_skip, _ = load_reader(MUT_SKIP_TEXT)
    E_d2, _ = load_reader(MUT_D2_TEXT)
    E_sc, _ = load_reader(MUT_SC_TEXT)

    def suite(Eb, Ee=None):
        c1a, diffs = control_1a(Eb, Eb if Ee is None else Ee)
        c1b, tot1b = control_1b(Eb)
        return ({"1a": c1a, "1b": c1b, "2": control_2(Eb), "3": control_3(Eb), "4": control_4(Eb)},
                diffs, tot1b)

    # Intact reader.
    intact, diff_intact, tot_intact = suite(E)
    intact_ok = not pin_probs and oracles_ok and all(not failures(v) for v in intact.values())

    # Mutant 1: skip link 499. Single-jump readout with the mutant on the end-state sum only;
    # four-corner readout with the mutant on every corner.
    _, diff_skip = control_1a(E, E_skip)
    _, tot_skip = control_1b(E_skip)
    skip_rows = []
    for i in LINK_I:
        for J in FACES:
            hit = (i == MUT_SKIP_I and J == 800)
            exp = -W(MUT_SKIP_I) if hit else Q(0)
            got = diff_skip[(i, J)] - diff_intact[(i, J)]
            skip_rows.append({"readout": "single jump", "i": i, "face": J,
                              "expected": fs(exp), "got": fs(got), "pass": exp == got})
            for X in (0, 1):
                for Y in (0, 1):
                    exp4 = 2 * W(MUT_SKIP_I) if (hit and X == Y) else Q(0)
                    got4 = tot_skip[(i, J, X, Y)] - tot_intact[(i, J, X, Y)]
                    skip_rows.append({"readout": "four-corner %s/%s" % (FIELDS[X], FIELDS[Y]),
                                      "i": i, "face": J, "expected": fs(exp4), "got": fs(got4),
                                      "pass": exp4 == got4})
    skip_ok = all(r["pass"] for r in skip_rows)

    # Mutant 2, distance-two eps S_0 g_2: passes 1a, 1b, 2, 3; fails 4 by exactly eps h^2.
    d2, _, _ = suite(E_d2)
    d2_passes_others = all(not failures(d2[k]) for k in ("1a", "1b", "2", "3"))
    want = {}
    for J in FACES:
        want[(J, "distance-two S@0/D@2 part=links")] = MUT_EPS * H * H
        want[(J, "distance-two S@0/D@2 total")] = MUT_EPS * H * H
    got_fail = {(r["face"], r["case"]): Q(r["got"]) - Q(r["expected"]) for r in failures(d2["4"])}
    d2_ok = d2_passes_others and got_fail == want

    # Mutant 3, same-cell eps S_k g_k in G (Finch's gap): passes 1a, 1b, 4 and every
    # single-field diagonal; fails only the same-cell checks at k, by exactly eps h b.
    sc, _, _ = suite(E_sc)
    sc_passes_others = all(not failures(sc[k]) for k in ("1a", "1b", "4"))
    want_sc = {}
    for J in FACES:
        want_sc[("2", J, "G same-cell S/D @%d" % MUT_SC_K)] = MUT_EPS * H * H
        for b in (H, -H):
            lab = "same-cell S+%s D%+d/32 @%d" % (fs(H), int(b * 32), MUT_SC_K)
            want_sc[("3", J, lab + " part=links")] = MUT_EPS * H * b
            want_sc[("3", J, lab + " total")] = MUT_EPS * H * b
    got_sc = {(r["control"], r["face"], r["case"]): Q(r["got"]) - Q(r["expected"])
              for k in ("2", "3") for r in failures(sc[k])}
    sc_ok = sc_passes_others and got_sc == want_sc

    ok = intact_ok and skip_ok and d2_ok and sc_ok
    result = {
        "reader_c_sha256": READER_SHA256,
        "extract_sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
        "pins": {"DR_HEX": DR_HEX, "C_HEX": C_HEX, "PI_HEX": PI_HEX, "JMAX": JMAX, "NC": NC},
        "pin_problems": pin_probs,
        "oracle_vs_finch": {"n": len(oracles), "failures": failures(oracles)},
        "intact": {k: {"n": len(v), "failures": failures(v)} for k, v in intact.items()},
        "intact_pass": intact_ok,
        "mutant_skip_499": {"rows": skip_rows, "as_predeclared": skip_ok},
        "mutant_distance_two": {"passes_1a_1b_2_3": d2_passes_others,
                                "control_4_failures": failures(d2["4"]), "as_predeclared": d2_ok},
        "mutant_same_cell_G": {"k": MUT_SC_K, "passes_1a_1b_4": sc_passes_others,
                               "control_2_3_failures": failures(sc["2"]) + failures(sc["3"]),
                               "as_predeclared": sc_ok},
        "verdict": "PASS" if ok else "FAIL",
    }
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(result, f, indent=1, sort_keys=True)
    print(json.dumps({"verdict": result["verdict"], "oracles_agree": oracles_ok,
                      "intact_pass": intact_ok, "mutant_skip_499": skip_ok,
                      "mutant_distance_two": d2_ok, "mutant_same_cell_G": sc_ok,
                      "checks": {k: len(v) for k, v in intact.items()}}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
