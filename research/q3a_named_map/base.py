"""Shared pieces for the Q3a named-map build (no checks run on import).

BUILD ONLY. Nothing in this directory was executed at build time.

- Pins: the C reader research/q3a_dry_control/reader_c.py by sha256 (unchanged since 30750b67)
  and the represented binary64 constants dr, h, c, pi.
- extract(): the reader's own r, V (lines 34-35), U (47-50), estar (52-63) and phi (65-69),
  taken verbatim at run time and executed in a closure, with optional text mutations of the
  extracted source. Never the reader's main(), capture, seal or disk.
- Poly: exact sparse polynomial over Fractions, so the extracted expressions can be expanded
  into named coefficient maps. Variables are (field, cell) with fields 0 = S, 1 = g = D - c,
  2 = P_S, 3 = P_D; a monomial is the sorted tuple of its variables with repetition, () for
  the constant.
- Own oracle pieces: affine radii r_k = (2k+1) d / 2, V_k, link weights, written here without
  the reader's helpers.

Specs: Slack C0CN4KZ32SC thread 1797089557.581119 (Finch ts 1797102875.093349, Dot ts
1797102885.106549, Aster ts 1797102958.411379, Finch ts 1797102980.723109).
"""
import ast
import hashlib
import os
import textwrap
from fractions import Fraction as Q

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURE_DIR = os.path.normpath(os.path.join(HERE, "..", "q3a_dry_control"))
READER_PATH = os.path.join(FIXTURE_DIR, "reader_c.py")
READER_SHA256 = "76c09bc3e4dbb9021eccd9b71ee5167ad0743ad1e3eca8caa496e2a7ad5ae291"

DR_HEX = "0x1.999999999999ap-5"      # 0.05
H_HEX = "0x1.999999999999ap-6"       # 0.025 (dt)
C_HEX = "0x1.6a09e667f3bcdp+0"       # sqrt(2) as binary64
PI_HEX = "0x1.921fb54442d18p+1"      # pi as binary64
JMAX = 800                           # reader_c.py line 33: max(spec.FACES)
FACES = (300, 800)
EPS = Q(1, 1024)

PARTS = ("kinetic", "U", "links", "half_link", "face_S", "face_g")
PARTS7 = PARTS + ("phi",)
G_PARTS = ("links", "half_link", "face_S", "face_g")


def consts():
    """(dr, h, c, pi) as exact Fractions of the pinned binary64 values."""
    return tuple(Q(float.fromhex(x)) for x in (DR_HEX, H_HEX, C_HEX, PI_HEX))


# K as posted in the Slack thread (Finch's K-table); checked against pi*dr/4096.
K_POSTED = Q(3185953450396557943612684691335, 83076749736557242056487941267521536)


def K():
    d, _, _, p = consts()
    return p * d / 4096


def fs(x):
    x = Q(x)
    return "%d/%d" % (x.numerator, x.denominator)


def check_spec_pins():
    """Compare this directory's pins with spec.py (consistency only)."""
    import sys
    sys.path.insert(0, FIXTURE_DIR)
    import spec  # noqa: E402
    probs = []
    if (spec.DR_HEX, spec.H_HEX, spec.C_HEX, spec.PI_HEX) != (DR_HEX, H_HEX, C_HEX, PI_HEX):
        probs.append("hex pins differ from spec.py")
    if (Q(spec.DR), Q(spec.H), Q(spec.C), Q(spec.PI)) != consts():
        probs.append("spec.py values differ from the hex pins")
    if tuple(spec.FACES) != FACES or max(spec.FACES) != JMAX:
        probs.append("faces differ from spec.py")
    return probs


# ------------------------------------------------------------------ reader extraction
def reader_source():
    with open(READER_PATH, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    if sha != READER_SHA256:
        raise SystemExit("reader_c.py sha256 %s != pinned %s" % (sha, READER_SHA256))
    return raw.decode("utf-8")


def extract_code(mutations=()):
    """Return the extracted reader text (r, V, U, estar, phi), with mutations applied.
    mutations: (old, new) pairs, each old string required exactly once in the extract.
    Text only: nothing is executed here."""
    src = reader_source()
    lines = src.splitlines(keepends=True)
    tree = ast.parse(src)
    mains = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main"]
    if len(mains) != 1:
        raise SystemExit("reader_c.py: expected one main()")

    def seg(node):
        return textwrap.dedent("".join(lines[node.lineno - 1:node.end_lineno]))

    want = {"r": None, "V": None, "U": None, "estar": None, "phi": None}
    for n in mains[0].body:
        name = None
        if (isinstance(n, ast.Assign) and len(n.targets) == 1
                and isinstance(n.targets[0], ast.Name) and n.targets[0].id in ("r", "V")):
            name = n.targets[0].id
        elif isinstance(n, ast.FunctionDef) and n.name in ("U", "estar", "phi"):
            name = n.name
        if name is not None:
            if want[name] is not None:
                raise SystemExit("reader_c.py: %s found twice" % name)
            want[name] = seg(n)
    missing = [k for k, v in want.items() if v is None]
    if missing:
        raise SystemExit("reader_c.py: missing %s" % missing)
    code = "\n".join(want[k] for k in ("r", "V", "U", "estar", "phi"))
    return apply_mutations(code, mutations)


def apply_mutations(code, mutations):
    for old, _ in mutations:
        if code.count(old) != 1:
            raise SystemExit("mutation text not found exactly once: %r" % old)
    for old, new in mutations:
        code = code.replace(old, new)
    return code


def bind(code):
    """Execute the extracted definitions in a closure namespace; returns (estar, phi)."""
    d, _, c, p = consts()
    ns = {"Q": Q, "dr": d, "c": c, "pi": p, "Jmax": JMAX, "MUT_EPS": EPS}
    exec(compile(code, "<reader_c.py extract>", "exec"), ns)
    return ns["estar"], ns["phi"]


def extract(mutations=()):
    return bind(extract_code(mutations))


# ------------------------------------------------------------------ sparse polynomials
class Poly:
    """Exact sparse polynomial: {monomial tuple: Fraction}. Supports + - * ** and / by a scalar."""
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {m: v for m, v in (t or {}).items() if v != 0}

    @staticmethod
    def var(field, cell):
        return Poly({((field, cell),): Q(1)})

    @staticmethod
    def _co(x):
        if isinstance(x, Poly):
            return x
        if isinstance(x, (int, Q)):
            return Poly({(): Q(x)})
        return NotImplemented

    def __add__(self, o):
        o = Poly._co(o)
        if o is NotImplemented:
            return o
        t = dict(self.t)
        for m, v in o.t.items():
            t[m] = t.get(m, Q(0)) + v
        return Poly(t)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.t.items()})

    def __sub__(self, o):
        o = Poly._co(o)
        if o is NotImplemented:
            return o
        return self + (-o)

    def __rsub__(self, o):
        o = Poly._co(o)
        if o is NotImplemented:
            return o
        return o + (-self)

    def __mul__(self, o):
        if isinstance(o, (int, Q)):
            return Poly({m: v * o for m, v in self.t.items()})
        if not isinstance(o, Poly):
            return NotImplemented
        t = {}
        for m1, v1 in self.t.items():
            for m2, v2 in o.t.items():
                m = tuple(sorted(m1 + m2))
                t[m] = t.get(m, Q(0)) + v1 * v2
        return Poly(t)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            return NotImplemented
        out = Poly({(): Q(1)})
        for _ in range(n):
            out = out * self
        return out

    def __truediv__(self, o):
        if isinstance(o, (int, Q)) and o != 0:
            return Poly({m: v / o for m, v in self.t.items()})
        return NotImplemented


def poly_state(J):
    """Symbolic state (S, g, P_S, P_D) on cells 0..J."""
    return tuple([Poly.var(f, k) for k in range(J + 1)] for f in range(4))


def monomial_order(m):
    return (len(m) == 0, m)          # constant last; then field order, ascending cells


def map_diff(got, exp):
    """got, exp: {part: {monomial: Fraction}}. Returns ordered list of (part, monomial, delta)."""
    out = []
    for part in PARTS7:
        g, e = got.get(part, {}), exp.get(part, {})
        keys = sorted(set(g) | set(e), key=monomial_order)
        for m in keys:
            delta = g.get(m, Q(0)) - e.get(m, Q(0))
            if delta != 0:
                out.append((part, m, delta))
    return out


def collect(mapping, parts):
    t = {}
    for part in parts:
        for m, v in mapping.get(part, {}).items():
            t[m] = t.get(m, Q(0)) + v
    return {m: v for m, v in t.items() if v != 0}


def mono_str(m):
    if not m:
        return "1"
    names = ("S", "g", "PS", "PD")
    out, i = [], 0
    while i < len(m):
        j = i
        while j < len(m) and m[j] == m[i]:
            j += 1
        f, k = m[i]
        out.append("%s%d%s" % (names[f], k, "" if j - i == 1 else "^%d" % (j - i)))
        i = j
    return "*".join(out)


# ------------------------------------------------------------------ own oracle pieces
def rk(k):
    d = consts()[0]
    return Q(2 * k + 1, 2) * d


def Vk(k):
    d, _, _, p = consts()
    return 4 * p * rk(k) ** 2 * d


def link_w(i):
    """Full-link coefficient 2 pi r_i r_{i+1} / d."""
    d, _, _, p = consts()
    return 2 * p * rk(i) * rk(i + 1) / d


def half_w(J):
    d, _, _, p = consts()
    return p * rk(J - 1) * rk(J) / d
