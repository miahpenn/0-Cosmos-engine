"""The two lapse repairs of the W1 G4 stepping check (DESIGN r2, Drive 12TTpSNQZxM_sgyjuiLZPAIg9DBotmTDP, with
AMENDMENT 1, Drive 1piZmd4Iz11VdV7fE5UjhpbeH5Dgxmvqu). Wright, 2026-12-07. No engine/ or vendor/ file is edited.

U, the u-solve. engine/cmc_gauge.py of PR #620's head c7a6e2a8, read from git, with exactly three lines changed
(right side m + rhs from the same m = Q/inv and rhs = -kdot/inv arrays the as-coded rows use; u = 0 at the last
cell; alpha = 1 + u stored, u kept for F). The changed source is sha-pinned (U_SOURCE_SHA256). It is executed as a
module inside the engine package but is not put in sys.modules, so it stays outside the import closure, as the W1
harness's other-rows solver did. The positivity guard on alpha is unchanged.

F, feeding u. A class-level wrap of the grid's two fourth-order derivative methods (vendor r0_operators
SphericalCellGrid, and the native grid as well). After each solve the kernel registers u under the bytes of
alpha = 1 + u. A derivative call whose input bytes match a registered alpha differentiates that solve's u instead.
Collision rule (AMENDMENT 1 s2): on a match use the newest solve's u; count collisions (same alpha bytes, different
u) and the largest u difference, not a hold; HOLD if the input matches an older solve and not the newest.
Unmatched alpha-like inputs follow AMENDMENT 2 s2 (a site rule, Amendment 1's "hold on any alpha site that finds no
match"): an alpha site is a caller (method and caller chain) that has received a matched alpha in this arm; an
unmatched alpha-like input there is a HOLD; anywhere else it is counted and logged by caller, with the field it
equals (a or b of one of the last WINDOW solves' geometries, else "other"), and does not stop the arm. The scorer
lists those callers and holds on any that is not an a or b derivative. (a and b sit within rounding of 1 and their
last cells cross 1 mid-run, so they can look alpha-like.) Registrations live for the last WINDOW solves, so an alpha
from step k that is differentiated again early in step k+1 is still checkable.
"Alpha-like" (Duet's build point): parity +1 input, last cell exactly 1.0, every cell within 1e-6 of 1, and not
every cell exactly 1.0. Calls of the grid's other derivative methods (second-order cell derivatives, face
gradients) are watched too: an alpha-like or registered input there is a hold, since F does not feed them.
Every alpha call is logged by method and caller chain (the per-caller log of AMENDMENT 1 s2). The solver files are
named alike in the chain (cmc_gauge.py for the as-coded and the u-solve source; AMENDMENT 2 s1), so B2f's and B2n's
call lists can be compared.
"""
import collections
import hashlib
import subprocess
import sys
import types
from pathlib import Path

import numpy as np

GAUGE_REV = "c7a6e2a8f0e54bbf2b2638a6be8e89eeee4596f3"   # PR #620 head: engine/cmc_gauge.py of the new rows
GAUGE_SHA256 = "197df056208aa4ad9f493a38786762d4eb3d319e6d41d5f6b199d73f9dfaa8c3"
SOLVE_LINE = "    alpha = solve_banded((lower, upper), band, bvec, check_finite=False)\n"
U_EDITS = (
    ("        bvec[i] = rhs[i]\n", "        bvec[i] = m[i] + rhs[i]\n"),
    ("    bvec[n - 1] = 1.0\n", "    bvec[n - 1] = 0.0\n"),
    (SOLVE_LINE,
     "    u = solve_banded((lower, upper), band, bvec, check_finite=False); alpha = 1.0 + u; LAST_U[0] = u\n"),
)
U_SOURCE_SHA256 = "f6c9c06b2cc187c9f175dddd3f453130c99398a05cd743765ee7b35ab8423ca0"
# Dry-load must-fails (r2 s4 item 2, AMENDMENT 1 s1): one line inserted just before the u-solve line.
MUST_FAIL_LINES = {
    "mf1_row0_diagonal_x(1+1e-6)": "    band[upper, 0] *= 1.0 + 1e-6\n",
    "mf2_row0_rhs_plus_1e-10": "    bvec[0] += 1e-10\n",
}
FEED_METHODS = ("cell_derivative_fourth", "cell_second_derivative_fourth")
WATCH_METHODS = ("cell_derivative", "cell_second_derivative", "gradient_faces", "gradient_faces_fourth")
WINDOW = 12   # solves kept (4 per step: three steps)
ALPHA_TOL = 1e-6


def gauge_source(harness_root):
    src = subprocess.check_output(["git", "show", f"{GAUGE_REV}:engine/cmc_gauge.py"], cwd=harness_root, text=True)
    if hashlib.sha256(src.encode()).hexdigest() != GAUGE_SHA256:
        raise SystemExit("engine/cmc_gauge.py at the new-rows commit is not the pinned source")
    return src


def u_source(harness_root, must_fail=None):
    """The u-solve source; with must_fail, that line inserted just before the solve. Each edit must hit once."""
    src = gauge_source(harness_root)
    for old, new in U_EDITS:
        if src.count(old) != 1:
            raise SystemExit(f"u-solve edit does not apply exactly once: {old!r}")
        src = src.replace(old, new)
    if hashlib.sha256(src.encode()).hexdigest() != U_SOURCE_SHA256:
        raise SystemExit("u-solve source is not the pinned U_SOURCE_SHA256")
    if must_fail is not None:
        solve = U_EDITS[2][1]
        src = src.replace(solve, MUST_FAIL_LINES[must_fail] + solve)
    return src


def load_solver(harness_root, must_fail=None):
    """Module object holding solve_cmc_lapse (u-solve) and LAST_U, plus the sha256 of its source."""
    src = u_source(harness_root, must_fail)
    name = "u" if must_fail is None else must_fail.split("_")[0]
    mod = types.ModuleType(f"engine._cmc_gauge_{name}")
    mod.__package__ = "engine"
    mod.__file__ = f"<git {GAUGE_REV}:engine/cmc_gauge.py, u-solve{'' if must_fail is None else ', ' + must_fail}>"
    mod.LAST_U = [None]
    exec(compile(src, mod.__file__, "exec"), mod.__dict__)
    return mod, hashlib.sha256(src.encode()).hexdigest()


def alpha_like(values, parity):
    v = np.asarray(values)
    return (parity == 1 and v.ndim == 1 and v.dtype == np.float64 and v.size > 0 and v[-1] == 1.0
            and bool(np.all(np.abs(v - 1.0) <= ALPHA_TOL)) and not bool(np.all(v == 1.0)))


def _key(values):
    v = np.asarray(values)
    if v.ndim != 1 or v.dtype != np.float64:
        return None
    return np.ascontiguousarray(v).tobytes()


def _file_name(filename):
    """The caller-chain name of a source file. The u-solve (and must-fail) sources carry a pseudo file name; they keep
    cmc_gauge.py's line numbers, so they are named cmc_gauge.py like the as-coded solver (AMENDMENT 2 s1)."""
    if filename.startswith(f"<git {GAUGE_REV}:engine/cmc_gauge.py"):
        return "cmc_gauge.py"
    return Path(filename).name


def _site(frame, depth=4):
    chain = []
    while frame is not None and len(chain) < depth:
        code = frame.f_code
        chain.append(f"{_file_name(code.co_filename)}:{code.co_name}:{frame.f_lineno}")
        frame = frame.f_back
    return " < ".join(chain)


class Registry:
    """alpha bytes -> u of the solve that produced them, for the last WINDOW solves, plus the per-caller log."""

    def __init__(self, feed, window=WINDOW):
        self.feed = feed            # True: substitute u (F arms); False: register and log only (as-coded list)
        self.window = window
        self.active = True
        self.seq = 0
        self.entries = collections.OrderedDict()   # seq -> (key, u)
        self.by_key = {}                            # key -> [seq, ...] ascending
        self.collisions = 0
        self.max_collision_du = 0.0
        self.calls = collections.Counter()          # "outcome | method | caller chain" -> count (matched alpha)
        self.alpha_sites = set()                    # "method | caller chain" that received a matched alpha
        self.metric = collections.deque(maxlen=window)   # (a bytes, b bytes) of the last solves' geometries
        self.unmatched_elsewhere = collections.Counter()  # "field | method | caller chain" -> count
        self.holds = collections.Counter()
        self.first_holds = []

    def register(self, alpha, u):
        key = _key(alpha)
        if key is None:
            raise ValueError("alpha must be a 1-D float64 array")
        u = np.array(u, dtype=float)
        self.seq += 1
        for s in self.by_key.get(key, ()):
            old = self.entries[s][1]
            if old.tobytes() != u.tobytes():
                self.collisions += 1
                self.max_collision_du = max(self.max_collision_du, float(np.max(np.abs(u - old))))
        self.entries[self.seq] = (key, u)
        self.by_key.setdefault(key, []).append(self.seq)
        while len(self.entries) > self.window:
            s, (k, _) = self.entries.popitem(last=False)
            self.by_key[k].remove(s)
            if not self.by_key[k]:
                del self.by_key[k]

    def register_metric(self, a, b):
        """The a and b the solve saw, so an unmatched alpha-like input elsewhere can be named (AMENDMENT 2 s2)."""
        self.metric.append((_key(a), _key(b)))

    def _field(self, key):
        for ka, kb in reversed(self.metric):
            if key == ka:
                return "a"
            if key == kb:
                return "b"
        return "other"

    def _hold(self, kind, label):
        self.holds[kind] += 1
        if len(self.first_holds) < 50:
            self.first_holds.append({"kind": kind, "call": label, "solve_seq": self.seq})

    def screen(self, method, values, parity, frame):
        """Returns the array the wrapped method should differentiate."""
        key = _key(values)
        if key is None:
            return values
        seqs = self.by_key.get(key)
        if not seqs and not alpha_like(values, parity):
            return values
        site = _site(frame)
        label = f"{method} | {site}"
        if not seqs:
            if label in self.alpha_sites:
                self._hold("unmatched_alpha_like_at_alpha_site", label)
                self.calls[f"unmatched_alpha_like_at_alpha_site | {label}"] += 1
            else:
                self.unmatched_elsewhere[f"{self._field(key)} | {label}"] += 1
            return values
        self.alpha_sites.add(label)
        s = seqs[-1]
        outcome = "newest" if s == self.seq else "older_solve_not_newest"
        if outcome != "newest":
            self._hold(outcome, f"{method} | {site}")
        if method not in FEED_METHODS:
            self._hold("alpha_to_unfed_method", f"{method} | {site}")
        elif parity != 1:
            self._hold("alpha_with_odd_parity", f"{method} | {site}")
        elif self.feed:
            values = self.entries[s][1]
        self.calls[f"{outcome} | {method} | {site}"] += 1
        return values

    def summary(self):
        matched = collections.Counter()
        for label, n in self.calls.items():
            outcome, method, site = label.split(" | ", 2)
            if not outcome.startswith("unmatched"):
                matched[f"{method} | {site}"] += n
        not_ab = {k: v for k, v in self.unmatched_elsewhere.items() if not k.startswith(("a | ", "b | "))}
        return {"feed": self.feed, "solves_registered": self.seq, "window": self.window,
                "collisions": self.collisions, "max_collision_u_difference": self.max_collision_du,
                "holds": dict(self.holds), "hold_count": int(sum(self.holds.values())),
                "first_holds": self.first_holds, "alpha_calls_total": int(sum(matched.values())),
                "alpha_calls_by_outcome_method_caller": dict(sorted(self.calls.items())),
                "alpha_calls_by_method_caller": dict(sorted(matched.items())),
                "alpha_sites": sorted(self.alpha_sites),
                "unmatched_alpha_like_elsewhere": dict(sorted(self.unmatched_elsewhere.items())),
                "unmatched_alpha_like_elsewhere_total": int(sum(self.unmatched_elsewhere.values())),
                "unmatched_alpha_like_elsewhere_not_a_or_b": dict(sorted(not_ab.items()))}


def install(registry, classes):
    """Class-level wrap of every grid class given. Returns the originals so tests can undo it."""
    originals = []
    for cls in classes:
        for name in FEED_METHODS + WATCH_METHODS:
            orig = cls.__dict__.get(name)
            if orig is None:
                continue
            originals.append((cls, name, orig))

            def wrapped(self, values, *args, _orig=orig, _name=name, **kwargs):
                if registry.active:
                    parity = kwargs.get("parity", 1)   # gradient_faces takes no parity: screened as even
                    values = registry.screen(_name, values, parity, sys._getframe(1))
                return _orig(self, values, *args, **kwargs)
            wrapped.__wrapped__ = orig
            wrapped.__name__ = name
            setattr(cls, name, wrapped)
    return originals


def uninstall(originals):
    for cls, name, orig in originals:
        setattr(cls, name, orig)
