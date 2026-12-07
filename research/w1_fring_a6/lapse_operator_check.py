"""Static check of the fourth-order CMC lapse rows on the stored f_ring A6 saves.

DERIVATION-W1-lapse-operator-fourth-order-2026-12-05 (Drive
1wnPwuaA3foSkUDA0jrYYb_0d2XfR1HXuW65QLEqxv4g), PL1: with the section 2 rows,
max |K_t - kdot| over cells 0..n-2 is <= 1e-11 on the stored A6 states.

No time step is taken. Each stored state is loaded, the lapse is solved once
with the solver on main (three-point rows, source read from git) and once with
the solver in this tree (fourth-order rows), and the K equation is applied to
each lapse:

    K_t = primary_l2(K) + primary_l3_with_matter(K),   residual = K_t - kdot.

Also reported: the same residual for the stored lapse, and the match between
the derived operator rows and the vendor's lap_alpha (random vector and the
solved lapse), and centre exactness on r**2, r**4.

Usage (repo root): python -m research.w1_fring_a6.lapse_operator_check OUT.json [MAIN_REV]
"""
import copy
import hashlib
import json
import subprocess
import sys
import types
from pathlib import Path

import numpy as np

from engine import cmc_gauge as new_gauge
from engine import v55_pirk_adapter as ad
from engine.production_kernel import V55ProductionKernel
from research.w1_fring_a6.m_profile import load_state

ARMS = Path("results/research/w1_fring_a6/arms")
SAVES = ("A1", "A2", "B1", "B2")
KEYS = ("0.015", "0.8235", "1.6455", "3.291")
PROBE_CELLS = (0, 1, 5, 10)
TARGET = 1e-11


def main_solver(rev):
    """Load engine/cmc_gauge.py at REV as a module inside the engine package."""
    src = subprocess.run(
        ["git", "show", f"{rev}:engine/cmc_gauge.py"],
        check=True, capture_output=True, text=True,
    ).stdout
    mod = types.ModuleType("engine._cmc_gauge_main")
    mod.__package__ = "engine"
    mod.__file__ = f"<git {rev}:engine/cmc_gauge.py>"
    exec(compile(src, mod.__file__, "exec"), mod.__dict__)
    return mod, hashlib.sha256(src.encode()).hexdigest()


def k_rhs(grid, geometry, scalars, matter, vac, alpha):
    g = copy.deepcopy(geometry)
    np.copyto(g.alpha, alpha)
    l2 = np.asarray(vac.primary_l2_rhs(grid, g)["K"], float)
    l3 = np.asarray(ad.primary_l3_with_matter(grid, g, scalars, matter)["K"], float)
    return l2 + l3


def residual_summary(res, scale):
    body = res[:-1]
    return {
        "max_abs_cells_0_to_n-2": float(np.max(np.abs(body))),
        "argmax_cell": int(np.argmax(np.abs(body))),
        "max_abs_cells_0_to_7": float(np.max(np.abs(body[:8]))),
        "cells": {str(i): float(res[i]) for i in PROBE_CELLS},
        "last_cell_dirichlet": float(res[-1]),
        "scale_max_abs_Q_alpha": float(scale),
    }


def derived_operator(grid, geometry):
    """Dense rows 0..n-2 of L = inv*(D2 - c D1) from the derived integer stencils."""
    a, b, X = (np.asarray(v, float) for v in (geometry.a, geometry.b, geometry.X))
    r = np.asarray(grid.centers, float)
    d1 = lambda f: np.asarray(grid.cell_derivative_fourth(f, parity=1), float)  # noqa: E731
    inv = X * X / a
    c = 0.5 * d1(a) / a - d1(b) / b - 2.0 * (-0.5 * d1(X) / X) - 2.0 / r
    n, h = grid.n, float(grid.dr)
    L = np.zeros((n - 1, n))
    for i, (first, w1s, w2s) in enumerate(new_gauge._lapse_operator_rows(n)):
        for k, (w1, w2) in enumerate(zip(w1s, w2s)):
            L[i, first + k] += inv[i] * (w2 / (12.0 * h**2) - c[i] * w1 / (12.0 * h))
    return L


def vendor_lap(grid, geometry, vac, v):
    g = copy.deepcopy(geometry)
    np.copyto(g.alpha, v)
    return np.asarray(vac.geometry_terms(grid, g)["lap_alpha"], float)


def main(out, rev="main"):
    old_gauge, old_sha = main_solver(rev)
    go, vac, _ = ad.vendor_modules()
    state = V55ProductionKernel().initialize(
        resolution=1200, r_max=60., outer_edge="open_edge",
        eight_node_areal=True, initial_structure="none",
    )
    grid = state.grid
    new_src = Path("engine/cmc_gauge.py").read_bytes()
    report = {
        "check": "PL1 static K-equation residual, old (main) vs new (fourth-order) lapse rows",
        "target_max_abs": TARGET,
        "old_solver": {"rev": rev, "engine/cmc_gauge.py_sha256": old_sha},
        "new_solver": {"engine/cmc_gauge.py_sha256": hashlib.sha256(new_src).hexdigest()},
        "grid": {"n": int(grid.n), "dr": float(grid.dr)},
        "states": {},
    }
    rng = np.random.default_rng(20261205)
    worst_new = 0.0
    for arm in SAVES:
        for key in KEYS:
            path = ARMS / f"{arm}-t{key}.npz"
            with np.load(path) as z:
                load_state(state, z, vac)
            geom, scal, mat = state.geometry, state.scalars, state.matter
            stored_alpha = np.array(geom.alpha, float)
            alpha_old, kdot_old = old_gauge.solve_cmc_lapse(grid, geom, scal, mat)
            alpha_new, kdot_new = new_gauge.solve_cmc_lapse(grid, geom, scal, mat)
            assert np.array_equal(geom.alpha, stored_alpha), "solver changed the state"
            total = new_gauge.total_matter_projection(grid, geom, scal, mat)
            Q = (1.5 * geom.Aa**2 + geom.K**2 / 3.0
                 + 4.0 * np.pi * (total["rho"] + total["pr"] + 2.0 * total["pt"]))
            entry = {
                "file": str(path),
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "kdot_old": float(kdot_old), "kdot_new": float(kdot_new),
                "stored_alpha": residual_summary(
                    k_rhs(grid, geom, scal, mat, vac, stored_alpha) - kdot_new,
                    np.max(np.abs(Q * stored_alpha))),
                "old_rows": residual_summary(
                    k_rhs(grid, geom, scal, mat, vac, alpha_old) - kdot_old,
                    np.max(np.abs(Q * alpha_old))),
                "new_rows": residual_summary(
                    k_rhs(grid, geom, scal, mat, vac, alpha_new) - kdot_new,
                    np.max(np.abs(Q * alpha_new))),
                "alpha_min_old": float(np.min(alpha_old)),
                "alpha_min_new": float(np.min(alpha_new)),
                "max_abs_alpha_new_minus_old": float(np.max(np.abs(alpha_new - alpha_old))),
            }
            worst_new = max(worst_new, entry["new_rows"]["max_abs_cells_0_to_n-2"])
            if arm == "A1" and key == "3.291" or arm == "B1" and key == "3.291":
                L = derived_operator(grid, geom)
                match = {}
                for label, v in (("random", rng.standard_normal(grid.n)),
                                 ("alpha_new", alpha_new)):
                    ours = L @ v
                    theirs = vendor_lap(grid, geom, vac, v)[:-1]
                    diff = np.abs(ours - theirs)
                    match[label] = {
                        "max_abs_diff": float(diff.max()),
                        "max_rel_diff": float(np.max(diff / np.maximum(np.abs(theirs), 1e-300))),
                        "max_rel_to_max_vendor": float(diff.max() / np.max(np.abs(theirs))),
                    }
                entry["derived_vs_vendor_lap_alpha_rows_0_to_n-2"] = match
            report["states"][f"{arm}-t{key}"] = entry
    # Centre exactness of the derived rows on even polynomials (flat metric).
    r = np.asarray(grid.centers, float)
    h = float(grid.dr)
    centre = {}
    for p in (2, 4, 6):
        f = r**p
        rows = new_gauge._lapse_operator_rows(grid.n)[:2]
        got = []
        for i, (first, w1s, w2s) in enumerate(rows):
            d1 = sum(w * f[first + k] for k, w in enumerate(w1s)) / (12 * h)
            d2 = sum(w * f[first + k] for k, w in enumerate(w2s)) / (12 * h**2)
            exact = p * (p - 1) * r[i] ** (p - 2) + 2.0 / r[i] * p * r[i] ** (p - 1)
            err = abs(d2 + 2.0 / r[i] * d1 - exact)
            got.append((float(err / abs(exact)), float(err)))
        centre[f"r^{p}"] = {"rel_err_row0": got[0][0], "rel_err_row1": got[1][0],
                            "abs_err_row0": got[0][1], "abs_err_row1": got[1][1],
                            "h^4": h**4}
    report["centre_flat_laplacian_rel_err"] = centre
    report["worst_new_max_abs"] = worst_new
    report["PL1_pass"] = bool(worst_new <= TARGET)
    Path(out).write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({"worst_new_max_abs": worst_new, "PL1_pass": report["PL1_pass"]}))


if __name__ == "__main__":
    main(*sys.argv[1:])
