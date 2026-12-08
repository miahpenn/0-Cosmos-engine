"""The connection term of DESIGN r2 FINAL (FROZEN), ring test of the connection term at dr 0.1 and 0.05 (Drive
1OiCh4pM3mT8Su9Gr327RgrehVZcxjm1l, sha256 b90a970d...). Wright, 2026-12-08. No engine/ or vendor/ file is edited.

s1 Term: "wrap vacuum_bssn.primary_l2_rhs and return Aa - alpha(2X^2C/r)/3, with C = constraints()["connection"]."
The wrap replaces the attribute on the one cached vacuum_bssn module (engine/v55_pirk_adapter.vendor_modules), so
every caller that looks primary_l2_rhs up on that module (the step's l2 terms and the lapse solve's K projection)
gets the same function. K is returned unchanged; only Aa changes, and only when the wrap is on. Recorded H and M
come from vacuum_bssn.constraints, which the wrap does not touch.

While the wrap is on and computes C, the feeding registry is told so (term_active), so every derivative call made
inside constraints() is logged by method and caller chain: the new call sites, listed by name (TERM_SITES in
arms.py), not a widened watch.
"""
import numpy as np

MARK = "w1_ring2_connection_term"


class ConnectionTerm:
    """Callable standing in for vacuum_bssn.primary_l2_rhs. on=False returns the original's result object itself."""

    def __init__(self, vac, on, registry=None):
        self.vac = vac
        self.original = vac.primary_l2_rhs
        if getattr(self.original, "mark", None) == MARK:
            raise RuntimeError("the connection term is already installed")
        self.on = bool(on)
        self.registry = registry
        self.calls = 0
        self.mark = MARK

    def connection(self, grid, state):
        if self.registry is not None:
            self.registry.term_active = True
        try:
            return self.vac.constraints(grid, state)["connection"]
        finally:
            if self.registry is not None:
                self.registry.term_active = False

    def __call__(self, grid, state):
        out = self.original(grid, state)
        if not self.on:
            return out
        self.calls += 1
        C = self.connection(grid, state)
        r = grid.centers
        return {**out, "Aa": out["Aa"] - state.alpha*(2.0*state.X**2*C/r)/3.0}


def install(vac, on, registry=None):
    term = ConnectionTerm(vac, on, registry)
    vac.primary_l2_rhs = term
    return term


def uninstall(vac, term):
    if vac.primary_l2_rhs is not term:
        raise RuntimeError("primary_l2_rhs is not the installed term")
    vac.primary_l2_rhs = term.original


def term_on_check(vac, grid, state, registry=None):
    """DESIGN r2 FINAL s3 hold 3 on a copy of a t = 0 state: Lambda += 1e-6 r exp(-r^2); with the term on, Aa_t must
    differ from the term-off Aa_t by -alpha(2X^2C/r)/3, to rounding. The wrap is installed for the check and taken
    off again. Returns the record; 'pass' is the hold."""
    g = state.geometry.copy()
    r = np.asarray(grid.centers, float)
    g.Lambda = g.Lambda + 1e-6*r*np.exp(-r**2)
    term = install(vac, False, registry)
    try:
        aa_off = np.array(vac.primary_l2_rhs(grid, g)["Aa"], float)
        k_off = np.array(vac.primary_l2_rhs(grid, g)["K"], float)
        term.on = True
        aa_on = np.array(vac.primary_l2_rhs(grid, g)["Aa"], float)
        k_on = np.array(vac.primary_l2_rhs(grid, g)["K"], float)
    finally:
        uninstall(vac, term)
    C = np.asarray(vac.constraints(grid, g)["connection"], float)
    expected = -(g.alpha*(2.0*g.X**2*C/r)/3.0)
    got = aa_on - aa_off
    gap = np.abs(got - expected)
    rounding = 8*np.finfo(float).eps*(np.abs(aa_off) + np.abs(expected))
    unperturbed = np.asarray(vac.constraints(grid, state.geometry)["connection"], float)
    ok = bool(np.all(gap <= rounding) and np.max(np.abs(expected)) > 1e-8 and np.array_equal(k_on, k_off))
    return {"pass": ok, "max_abs_expected": float(np.max(np.abs(expected))),
            "max_abs_difference_on_minus_off": float(np.max(np.abs(got))),
            "max_abs_gap": float(np.max(gap)), "max_gap_over_rounding_bound": float(np.max(gap/np.maximum(rounding, 1e-300))),
            "K_unchanged_bitwise": bool(np.array_equal(k_on, k_off)),
            "max_abs_C_perturbed_cells_0_5": float(np.max(np.abs(C[:6]))),
            "max_abs_C_unperturbed_t0": float(np.max(np.abs(unperturbed))),
            "rule": "|(T - K) - (-alpha(2X^2C/r)/3)| <= 8 eps (|Aa_K| + |term|) in every cell; max |term| > 1e-8; K equal"}
