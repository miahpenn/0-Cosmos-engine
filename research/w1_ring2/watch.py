"""The unmatched-alpha watch that follows the state (DESIGN r1 s5 hold 2), research/w1_ring/watch.py of 87cca534,
with one addition for DESIGN r2 FINAL s1 (Wright, 2026-12-08): every derivative call made while the connection term
computes C is logged by method and caller chain (term_sites). The watch itself is not widened: same methods, same
band, same rules. NumPy only.

The ring's |alpha - 1| is about 1.1e-4, so the stepping check's fixed band (every cell within 1e-6 of 1) would
never see an alpha-like input (DERIVATION 1RsP9O2cDe9bqeX9gzQKUQrXW0wQdBJb5 s5, Big L in Slack). Hold 2 asks for
"|alpha - 1| up to 2 max |u|, not 1e-6". The band here is 2 max |u| of the newest registered solve.
"""
import collections
import math

import numpy as np

from research.w1_stepcheck import repair

BAND_FACTOR = 2.0


class Registry(repair.Registry):
    """The stepping check's registry (research/w1_stepcheck/repair.py) with one change: "alpha-like" uses the band
    |alpha - 1| <= 2 max |u| of the newest registered solve (DESIGN r1 s5 hold 2) in place of the fixed 1e-6, which
    the ring's |alpha - 1| of about 1.1e-4 would never meet. Every other rule (parity +1, last cell exactly 1.0,
    not every cell exactly 1.0, the site rule, the window, collisions, the holds) is the stepping check's.
    Before the first registration the band is the stepping check's 1e-6."""

    def __init__(self, feed, window=repair.WINDOW, factor=BAND_FACTOR):
        super().__init__(feed, window)
        self.factor = factor
        self.band = None
        self.band_range = [math.inf, 0.0]
        self.term_active = False                       # set by research/w1_ring2/term.py while C is computed
        self.term_sites = collections.Counter()        # "method | caller chain" -> calls inside the term

    def register(self, alpha, u):
        super().register(alpha, u)
        self.band = self.factor*float(np.max(np.abs(np.asarray(u, float))))
        self.band_range = [min(self.band_range[0], self.band), max(self.band_range[1], self.band)]

    def alpha_like(self, values, parity):
        tol = repair.ALPHA_TOL if self.band is None else self.band
        v = np.asarray(values)
        return (parity == 1 and v.ndim == 1 and v.dtype == np.float64 and v.size > 0 and v[-1] == 1.0
                and bool(np.all(np.abs(v - 1.0) <= tol)) and not bool(np.all(v == 1.0)))

    def screen(self, method, values, parity, frame):
        """repair.Registry.screen, line for line, with self.alpha_like in place of the fixed-band alpha_like, and the
        term's call sites logged first (DESIGN r2 FINAL s1)."""
        if self.term_active:
            self.term_sites[f"{method} | {repair._site(frame)}"] += 1
        key = repair._key(values)
        if key is None:
            return values
        seqs = self.by_key.get(key)
        if not seqs and not self.alpha_like(values, parity):
            return values
        site = repair._site(frame)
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
        if method not in repair.FEED_METHODS:
            self._hold("alpha_to_unfed_method", f"{method} | {site}")
        elif parity != 1:
            self._hold("alpha_with_odd_parity", f"{method} | {site}")
        elif self.feed:
            values = self.entries[s][1]
        self.calls[f"{outcome} | {method} | {site}"] += 1
        return values

    def summary(self):
        out = super().summary()
        out["alpha_like_band"] = {"rule": f"|alpha - 1| <= {self.factor:g} max |u| of the newest solve",
                                  "min": None if self.band is None else self.band_range[0],
                                  "max": None if self.band is None else self.band_range[1],
                                  "last": self.band}
        out["term_sites"] = dict(sorted(self.term_sites.items()))
        out["term_site_calls_total"] = int(sum(self.term_sites.values()))
        return out
