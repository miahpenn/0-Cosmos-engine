"""Dry load, holds and arm stepping for DESIGN r2 FINAL (FROZEN): ring test of the connection term at dr 0.1 and
0.05 (Lumen, Drive 1OiCh4pM3mT8Su9Gr327RgrehVZcxjm1l, sha256 b90a970defb22295a5594a963d265bd499b782aace07322d2d656ff14fd8aa1b).
Wright, 2026-12-08, on Jeremiah's build go. Built from research/w1_ring/arms.py of 87cca534; imported by run.py after
the W1 import root exists (engine/ and vendor/ from this harness tree: engine c7a6e2a8, vendor d6052d60).

Arms (s1): ring, #620's rows + F (u-solve, u fed), open edge, r_max 60, eight-node start, KO off, PIRK, to t 2.1,
fixed dt = 0.03 dr / divisor.
  K1  dr 0.05  dt 1.5e-3   1400 steps  term off      T1  as K1, term on
  K2  dr 0.05  dt 7.5e-4   2800 steps  term off      T2  as K2, term on
  K1x dr 0.1   dt 3e-3      700 steps  term off      T1x as K1x, term on
  K2x dr 0.1   dt 1.5e-3   1400 steps  term off      T2x as K2x, term on
Every arm carries the term wrap (research/w1_ring2/term.py); it is on in the T arms only. Hold 4 runs K1 for ten
steps with no wrap at all ("nowrap"), hold 1 runs A1n as coded (W1's arm: new rows, no F, no term, no wrap).
Ring data: dr 0.05 is W1's build unchanged (native_static.npz key dr0.05, edge tolerance 1.949e-7); dr 0.1 is
results/research/w1_ring_dr01/slice_dr01.npz key dr0.1 (sha256 pinned below), entered the same way, with edge
tolerance 1.943e-7 (s1). Records: H and M at cells 0-5 at every step of the coarse arms and every second step of the
fine arms (the common times E needs); full H, M and C at the saves t 0.015, 0.8235, 1.6455, 2.1 that fall on a step
(at dt 3e-3, 0.8235 and 1.6455 do not; s5); the dense centre record; the feeding log with the term's call sites.
"""
import copy
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np

from engine import cmc_gauge, scalar_system as ss, v55_initial as vi, v55_pirk_adapter as ad
from engine.adaptive_step import advance_with_radiation_admissibility_retries
from engine.native_geometry.evolution import native_cmc_explicit_metric_rhs
from engine.production_kernel import NativeSphericalCellGrid
from engine.run_production import assert_finite_state
from engine.stress_energy import assemble_total_stress_energy
from research.w1_fring_a6 import run as a6run
from research.w1_fring_smoke import areal_trace, metric_balance, origin_trace
from research.w1_lapse_confirm import arms as w1arms, identity
from research.w1_lapse_confirm.run import CENTRE_FIELDS, DENSE_CELLS, HARNESS_ROOT
from research.w1_stepcheck import arms as sc, repair
from research.w1_ring2 import term as term_mod
from research.w1_ring2.watch import Registry

ARMS = {  # name: (dr, divisor, term, steps, record stride, dense stride)
    "K1": (0.05, 1, False, 1400, 1, 14), "K2": (0.05, 2, False, 2800, 2, 28),
    "T1": (0.05, 1, True, 1400, 1, 14), "T2": (0.05, 2, True, 2800, 2, 28),
    "K1x": (0.1, 1, False, 700, 1, 7), "K2x": (0.1, 2, False, 1400, 2, 14),
    "T1x": (0.1, 1, True, 700, 1, 7), "T2x": (0.1, 2, True, 1400, 2, 14),
}
HOST_ARM = "A1n"                      # hold 1: W1's A1n as coded, ten steps
END = 2.1
SAVES = (0.015, 0.8235, 1.6455, 2.1)
LAST_CELL_SAVES = (0.8235, 1.6455, 2.1)   # research/w1_ring AMENDMENT 2 s3 records, kept (records only)
GRIDS = (0.05, 0.1)
EDGE_TOL = {0.05: 1.949e-7, 0.1: 1.943e-7}   # s1: dr 0.05 keeps W1's; dr 0.1 the tightest in the code
INPUTS = HARNESS_ROOT / "results/research/w1_ring_inputs"           # A1n, A2n of W1 run 47697577145
SLICE_DIR = HARNESS_ROOT / "results/research/w1_ring_dr01"
SLICE_DR01 = SLICE_DIR / "slice_dr01.npz"
SLICE_DR01_SHA256 = "337e8286585de62aee3123eea9208d8ac2c778874468ebc16a43ea0383d135c6"
NATIVE_STATIC_SHA256 = origin_trace.DIGEST     # 339652a2..., W1's dr 0.05 and 0.025 slice
A1N_SHA256 = "961a8d3f00ae633a00475b65e10ded8e69b4d2a9a78555b693c3c4580756828e"
DR01_LABEL = ("W1 ring dr 0.1 slice (DESIGN r2 FINAL s1) file sha256 " + SLICE_DR01_SHA256 + "; derivation "
              "research/w1_fring_a6/prepare_spatial.py at 87cca534 (same as dr 0.05/0.025/0.0125): HB Newton on dr*sqrt(u) "
              "with R from dr 0.05, seed the archived A1 member harmonics, residual 1.513e-12; slice_time=static; "
              "H0_phase=0.0056689681106181795; control dr 0.025 and 0.05 rebuilt bitwise vs native_static.npz "
              + NATIVE_STATIC_SHA256 + "; H0_chart=0.0056689681106181795")
WIDE = metric_balance.WIDE
X_TERMS, AB_TERMS = a6run.X_TERMS, a6run.AB_TERMS
F_RESIDUAL_HOLD = 1e-15            # s3 hold 2: cells 0..n-2
MUST_FAIL_ABOVE = 3e-12            # s3 hold 2: mf1, mf2 under F at t = 0
# s1: the term's derivative calls, by name (method | caller chain). Any other call site inside the term is a hold.
TERM_SITES = frozenset({
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:constraints:467 < term.py:connection:36 < term.py:__call__:46',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:constraints:468 < term.py:connection:36 < term.py:__call__:46',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:geometry_terms:205 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:geometry_terms:206 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:geometry_terms:209 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:geometry_terms:210 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:geometry_terms:211 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:geometry_terms:240 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:momentum_constraint:332 < vacuum_bssn.py:constraints:478 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:momentum_constraint:334 < vacuum_bssn.py:constraints:478 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:momentum_constraint:335 < vacuum_bssn.py:constraints:478 < term.py:connection:36',
    'cell_derivative_fourth | vacuum_bssn.py:_d:84 < vacuum_bssn.py:momentum_constraint:337 < vacuum_bssn.py:constraints:478 < term.py:connection:36',
    'cell_second_derivative_fourth | vacuum_bssn.py:_d2:88 < vacuum_bssn.py:geometry_terms:207 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_second_derivative_fourth | vacuum_bssn.py:_d2:88 < vacuum_bssn.py:geometry_terms:208 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_second_derivative_fourth | vacuum_bssn.py:_d2:88 < vacuum_bssn.py:geometry_terms:210 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
    'cell_second_derivative_fourth | vacuum_bssn.py:_d2:88 < vacuum_bssn.py:geometry_terms:241 < vacuum_bssn.py:constraints:464 < term.py:connection:36',
})
TERM_SITES_NOTE = ("the 16 new _d/_d2 call sites the connection term opens, read from the ten-step "
                   "T1, T2, T1x and T2x pieces in Wright's container (identical on all four)")


def far_cell(dr):
    return round(30/dr)            # r about 30 (W1's FAR_CELL 600 at dr 0.05)


def arm_dt(arm):
    dr, divisor = ARMS[arm][:2]
    return 0.03*dr/divisor


def on_step(t, dt):
    k = t/dt
    return abs(k - round(k)) <= 1e-9*max(1.0, k)


# ---------------------------------------------------------------- the kernel: the stepping check's repair kernel

Kernel = sc.RepairKernel


def build(dr, vac, kernel):
    """dr 0.05: W1's build (research/w1_lapse_confirm/arms.py build) unchanged. dr 0.1: the same supplied-slice
    entry, from slice_dr01.npz key dr0.1, not interpolated, after its sha256 is checked."""
    if dr == 0.05:
        w1arms.DR = 0.05
        state = w1arms.build("A", vac, kernel)
    elif dr == 0.1:
        if identity.sha(SLICE_DR01) != SLICE_DR01_SHA256:
            raise SystemExit("slice_dr01.npz is not the pinned file")
        go = ad.vendor_modules()[0]
        n = 600
        grid = go.SphericalCellGrid(n, 60.)
        with np.load(SLICE_DR01, allow_pickle=False) as z:
            values = [np.array(z["dr0.1_" + k], dtype=float) for k in ("S", "PS", "D", "PD")]
        values.extend((np.full(n, .179055), np.full(n, .00341913)))
        supplied = vi.SuppliedSlice(ss.ScalarFields(*values), np.asarray(grid.centers).copy(),
                                    .0056689681106181795, EDGE_TOL[0.1], DR01_LABEL)
        state = kernel.initialize(resolution=n, r_max=60., outer_edge="open_edge", eight_node_areal=True,
                                  initial_structure="supplied_slice", supplied_slice=supplied)
    else:
        raise ValueError(f"no ring data at dr {dr}")
    if state.grid.n != round(60/dr):
        raise RuntimeError("grid size does not match dr")
    return state


# ---------------------------------------------------------------- identity

def harness_files(research_shas):
    """sha256 of every research file imported, every file of the three packages, and the input folders."""
    files = dict(research_shas)
    for pkg in (Path(w1arms.__file__).parent, Path(sc.__file__).parent, Path(__file__).parent):
        for p in sorted(pkg.glob("*")):
            if p.suffix in (".py", ".json"):
                files[p.relative_to(HARNESS_ROOT).as_posix()] = identity.sha(p)
    for folder in (INPUTS, sc.INPUTS, SLICE_DIR):
        for p in sorted(folder.glob("*")):
            files[p.relative_to(HARNESS_ROOT).as_posix()] = identity.sha(p)
    return dict(sorted(files.items()))


def slice_checksums():
    """s3 hold 2: the two slice files and the host-check record against their pinned sha256."""
    got = {"results/research/w1_static_slice/native_static.npz": (identity.sha(HARNESS_ROOT / origin_trace.INPUT),
                                                                    NATIVE_STATIC_SHA256),
           "results/research/w1_ring_dr01/slice_dr01.npz": (identity.sha(SLICE_DR01), SLICE_DR01_SHA256),
           "results/research/w1_ring_inputs/A1n-full.json": (identity.sha(INPUTS / "A1n-full.json"), A1N_SHA256)}
    sums = dict(reversed(line.split()) for line in (SLICE_DIR / "SHA256SUMS").read_text().splitlines())
    rec = {k: {"sha256": a, "expected": b, "match": a == b} for k, (a, b) in got.items()}
    rec["w1_ring_dr01/SHA256SUMS"] = {n: identity.sha(SLICE_DIR / n) == h for n, h in sums.items()}
    rec["pass"] = all(v["match"] for k, v in rec.items() if k.endswith((".npz", ".json"))) and all(
        rec["w1_ring_dr01/SHA256SUMS"].values())
    return rec


def t0_checks(dr, state, vac, report):
    """W1's t = 0 checks at this dr. A (import closure) and B (W1's inputs) at both grids. C (row 0 against #591's
    trace) at dr 0.05 only: #591 has no dr 0.1 trace, so at dr 0.1 the slice's own sha256 stands in its place."""
    g = state.geometry
    report["inputs_B"] = identity.input_identity(HARNESS_ROOT, origin_trace.DIGEST)
    row0 = origin_trace.snapshot(state.grid, g, state.scalars, state.matter, vac)["cells"]
    if dr == 0.05:
        trace0 = json.loads((HARNESS_ROOT / "results/research/w1_fring_origin_trace/A-0.05.json").read_text())["rows"][0]
        report["t0_vs_591_trace_C"] = identity.t0_check(row0, trace0)
        c_ok = report["t0_vs_591_trace_C"]["pass"]
    else:
        report["t0_vs_591_trace_C"] = {"pass": None, "note": "no #591 trace at dr 0.1"}
        report["dr01_slice_sha256"] = {"sha256": identity.sha(SLICE_DR01), "expected": SLICE_DR01_SHA256}
        c_ok = report["dr01_slice_sha256"]["sha256"] == SLICE_DR01_SHA256
    report["row0_cells"] = row0
    report["R5_t0_cells_0_13"] = identity.r5(g)
    closure, research = identity.import_closure("new", HARNESS_ROOT, HARNESS_ROOT)
    report["import_closure_A"] = closure
    report["harness_sha256"] = harness_files(research)
    return report["inputs_B"]["pass"] and c_ok and closure["pass"] and state.t == 0.0


def state_sha256(state):
    """One sha256 over every state array (geometry, scalars, matter) and the clock, in a fixed order."""
    h = hashlib.sha256()
    for name, v in sorted(sc._state_snapshot(state).items()):
        a = np.ascontiguousarray(v)
        h.update(name.encode() + str(a.dtype).encode() + str(a.shape).encode() + a.tobytes())
    return h.hexdigest()


def full_hmc(state, vac):
    """Production H and M in every cell (origin_trace.snapshot's two lines, unchanged) and the connection C."""
    grid, g = state.grid, state.geometry
    stress = assemble_total_stress_energy(grid, g, state.scalars, state.matter)
    raw = vac.constraints(grid, g)
    return raw["hamiltonian"] - 16*np.pi*stress.rho, raw["momentum"] - 8*np.pi*stress.j, raw["connection"]


# ---------------------------------------------------------------- dry load (zero time steps): holds 2 and 3

def dry_state_ring(label, state, vac, solvers, registry):
    """s3 hold 2 on a t = 0 state: F residual <= 1e-15 over cells 0..n-2 (cell n-1 apart); mf1 and mf2 above 3e-12
    under F; as coded and U reported. Changes nothing in the state (checked). research/w1_ring's, unchanged."""
    grid, g, sc_, mt = state.grid, state.geometry, state.scalars, state.matter
    n = grid.n
    before = sc._state_snapshot(state)
    rec, holds = {"t": state.t, "n": n}, []
    alpha_c, kdot = cmc_gauge.solve_cmc_lapse(grid, g, sc_, mt)
    res_c = sc._residual(grid, g, sc_, mt, vac, alpha_c, kdot)
    rec["as_coded"] = {"kdot": float(kdot), "max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res_c[:-1]))),
                       "argmax": int(np.argmax(np.abs(res_c[:-1]))), "cell_n-1": float(res_c[n - 1]),
                       "alpha_centre": float(alpha_c[0])}
    out = {}
    for name, (mod, src_sha) in solvers.items():
        mod.LAST_U[0] = None
        alpha_u, kdot_u = mod.solve_cmc_lapse(grid, g, sc_, mt)
        u = mod.LAST_U[0]
        if kdot_u != kdot or not np.array_equal(alpha_u, 1.0 + u):
            raise SystemExit(f"{label} {name}: kdot or alpha = 1 + u does not hold")
        registry.active = False
        res_u = sc._residual(grid, g, sc_, mt, vac, alpha_u, kdot)
        registry.register_metric(g.a, g.b)
        registry.register(alpha_u, u)
        registry.active = True
        res_f = sc._residual(grid, g, sc_, mt, vac, alpha_u, kdot)
        registry.active = False
        out[name] = {"source_sha256": src_sha,
                     "U_max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res_u[:-1]))),
                     "U_argmax": int(np.argmax(np.abs(res_u[:-1]))),
                     "F_max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res_f[:-1]))),
                     "F_argmax": int(np.argmax(np.abs(res_f[:-1]))),
                     "F_cell_n-2": float(res_f[n - 2]), "F_cell_n-1": float(res_f[n - 1]),
                     "U_cell_n-2": float(res_u[n - 2]), "U_cell_n-1": float(res_u[n - 1]),
                     "max_abs_u": float(np.max(np.abs(u))), "u_centre": float(u[0]), "u_last": float(u[-1]),
                     "alpha_centre": float(alpha_u[0]), "alpha_band_after_this_solve": registry.band}
        if name == "u":
            out[name]["alpha_shift_vs_as_coded"] = sc._shift_record(alpha_u - alpha_c, grid.centers)
    rec["solves"] = out
    fr = out["u"]["F_max_abs_K_t_minus_kdot_cells_0_to_n-2"]
    if not fr <= F_RESIDUAL_HOLD:
        holds.append(f"{label}: F residual {fr:.3e} > {F_RESIDUAL_HOLD:g} at cell {out['u']['F_argmax']}")
    for mf in repair.MUST_FAIL_LINES:
        v = out[mf]["F_max_abs_K_t_minus_kdot_cells_0_to_n-2"]
        if not v > MUST_FAIL_ABOVE:
            holds.append(f"{label}: must-fail {mf} reads {v:.3e} under F, not above {MUST_FAIL_ABOVE:g}")
    after = sc._state_snapshot(state)
    if before.keys() != after.keys() or any(before[k].tobytes() != after[k].tobytes() for k in before):
        raise SystemExit(f"{label}: a dry-load solve changed the state")
    rec["holds"] = holds
    return rec


def preflight():
    return sc.preflight()


def dry_load(out):
    """Zero time steps. At dr 0.05 and dr 0.1: the t = 0 state as coded (the engine's own centre lapse, report only,
    Duet's item 3), t = 0 checks, hold 2 (feeding, F residual, mf1 and mf2, slice checksums) and hold 3 (the term is
    really on). Writes dryload.json and manifest.json."""
    problems, report = preflight()
    _, vac, _ = ad.vendor_modules()
    solvers = {"u": repair.load_solver(HARNESS_ROOT)}
    solvers.update({mf: repair.load_solver(HARNESS_ROOT, mf) for mf in repair.MUST_FAIL_LINES})
    report["u_solve_source_sha256"] = solvers["u"][1]
    report["must_fail_source_sha256"] = {mf: solvers[mf][1] for mf in repair.MUST_FAIL_LINES}
    report["slice_checksums"] = slice_checksums()
    holds = [] if report["slice_checksums"]["pass"] else ["hold 2: slice checksums do not match"]
    ok = True
    report["grids"] = {}
    for dr in GRIDS:
        rep = {}
        state = build(dr, vac, Kernel(vac))      # as coded: the engine's own t = 0 lapse
        ok_dr = t0_checks(dr, state, vac, rep)
        ok = ok and ok_dr
        rep["engine_centre_lapse_as_coded_t0_report_only"] = float(state.geometry.alpha[0])
        registry = Registry(feed=True)
        originals = repair.install(registry, sc.grid_classes())
        registry.active = False
        try:
            rep["hold_2"] = dry_state_ring(f"ring t = 0, dr {dr:g}", state, vac, solvers, registry)
            rep["hold_3_term_on"] = term_mod.term_on_check(vac, state.grid, state)
        finally:
            repair.uninstall(originals)
        rep["feeding_dry_load"] = registry.summary()
        holds += rep["hold_2"]["holds"]
        if registry.holds:
            holds.append(f"dr {dr:g} feeding: {dict(registry.holds)}")
        not_ab = rep["feeding_dry_load"]["unmatched_alpha_like_elsewhere_not_a_or_b"]
        if not_ab:
            holds.append(f"dr {dr:g} feeding: unmatched alpha-like input that is not a or b: {not_ab}")
        if not rep["hold_3_term_on"]["pass"]:
            holds.append(f"hold 3 at dr {dr:g}: the term is not seen on {rep['hold_3_term_on']}")
        if not ok_dr:
            holds.append(f"t = 0 checks at dr {dr:g} not clean")
        if getattr(vac.primary_l2_rhs, "mark", None) == term_mod.MARK:
            holds.append("the term wrap was left installed")
        report["grids"][f"{dr:g}"] = rep
    report["harness_sha256"] = report["grids"]["0.05"]["harness_sha256"]
    report["holds"] = holds
    report["refuse_to_start_problems"] = problems
    report["t0_checks_pass"] = bool(ok)
    report["clean"] = bool(ok and not problems and not holds)
    (out / "dryload.json").write_text(json.dumps(report, indent=1) + "\n")
    manifest = {"harness_commit": report["trees"]["harness_commit"], "harness_sha256": report["harness_sha256"],
                "profile": report["profile"], "u_solve_source_sha256": report["u_solve_source_sha256"],
                "dry_load_file": identity.sha(out / "dryload.json"), "problems": problems + holds,
                "clean": report["clean"]}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print("ring r2 dry load", "CLEAN" if report["clean"] else "NOT CLEAN", problems + holds, flush=True)
    return report["clean"]


# ---------------------------------------------------------------- stepping

def step_arm(arm, out, manifest_path, phase, wrap=True):
    """Takes time steps. Refuses to start on any change since the dry load. phase p10 (10 steps) or full."""
    manifest = json.loads(manifest_path.read_text())
    problems, pre = preflight()
    return run_arm(arm, out, phase, pre, problems, manifest=manifest, manifest_path=manifest_path, wrap=wrap)


def run_arm(arm, out, phase, pre, problems, manifest=None, manifest_path=None, steps_override=None, wrap=True):
    """The arm loop. arm in ARMS, or HOST_ARM (W1's A1n as coded: hold 1, p10 only, no wrap, no feeding).
    wrap=False (hold 4) runs the arm with no term wrap at all."""
    host = arm == HOST_ARM
    if host:
        if phase != "p10" or wrap:
            raise SystemExit("the host check is ten steps of A1n with no wrap")
        dr, divisor, term_on, span, stride, dense_stride = 0.05, 1, False, None, 1, 10
        mode = "n"
    else:
        dr, divisor, term_on, span, stride, dense_stride = ARMS[arm]
        mode = "f"
        if not wrap and (term_on or phase != "p10"):
            raise SystemExit("only a term-off arm runs without the wrap, and only for ten steps (hold 4)")
    dt = 0.03*dr/divisor
    end = {"p10": 10*dt, "full": END}[phase]
    steps = round(end/dt) if steps_override is None else steps_override
    if phase == "full" and steps != span:
        raise SystemExit("unexpected span")
    name = f"{arm}-{phase}" + ("" if wrap or host else "-nowrap")
    save_steps = {round(t/dt): t for t in SAVES if on_step(t, dt) and round(t/dt) <= steps}
    last_cell_steps = {round(t/dt) for t in LAST_CELL_SAVES if on_step(t, dt) and round(t/dt) <= steps}
    record_steps = set(range(0, steps + 1, stride)) | set(save_steps)
    if any(s % stride for s in save_steps):
        raise RuntimeError("a save falls between recorded steps")
    dense_steps = set(range(0, steps + 1, dense_stride)) | {steps}
    far = far_cell(dr)

    _, vac, _ = ad.vendor_modules()
    n = round(60/dr)
    native = NativeSphericalCellGrid(n, 60.)
    x_tot = {k: np.zeros(n, dtype=WIDE) for k in X_TERMS}
    ab_tot = {k: np.zeros((2, n), dtype=WIDE) for k in AB_TERMS}
    stages, carry = {}, {"previous": None, "initial": None, "count": 0}
    per_step, dense, saves, walls = [], [], {}, []
    probe = {"max": 0.0, "solves": 0}
    last_solve = {}

    solver, src_sha = (None, None) if host else repair.load_solver(HARNESS_ROOT)
    if manifest is not None and src_sha is not None and src_sha != manifest["u_solve_source_sha256"]:
        problems.append("u-solve source differs from the dry load's")
    registry = None if host else Registry(feed=True)
    originals = repair.install(registry, sc.grid_classes()) if registry is not None else []
    term = term_mod.install(vac, term_on, registry) if wrap else None

    def stage(stage_name, grid, geometry):  # research/w1_stepcheck/arms.py step_arm.stage, unchanged
        if stage_name == "after_initial_lapse_refresh":
            stages.clear()
        stages[stage_name] = geometry
        if stage_name != "corrected_after_boundary":
            return
        start, primary = stages["after_initial_lapse_refresh"], stages["primary_predictor_after_lapse"]
        predictor, stored = stages["explicit_predictor"], stages["corrected_before_boundary"]
        fields = np.stack([start.a, start.b, start.X])
        if carry["previous"] is None:
            carry["initial"] = fields.astype(WIDE)
        else:
            np.testing.assert_array_equal(fields, carry["previous"])
        end_ = np.stack([stored.a, stored.b, stored.X])
        np.testing.assert_array_equal(end_, np.stack([geometry.a, geometry.b, geometry.X]))
        r0, r1 = native_cmc_explicit_metric_rhs(native, start), native_cmc_explicit_metric_rhs(native, primary)
        keys = ("a", "b", "X")
        np.testing.assert_array_equal([getattr(start, k) + dt*r0[k] for k in keys],
                                      [getattr(predictor, k) for k in keys])
        increment = np.stack([(dt/2)*(r0[k] + r1[k]) for k in keys])
        np.testing.assert_array_equal(fields + increment, end_)
        wide_start, wide_end = fields[:2].astype(WIDE), end_[:2].astype(WIDE)
        primary_ab = np.stack([primary.a, primary.b]).astype(WIDE)
        f0 = start.alpha.astype(WIDE)*start.Aa.astype(WIDE)
        f1 = primary.alpha.astype(WIDE)*primary.Aa.astype(WIDE)
        rates = np.array([[-2], [1]], dtype=WIDE)
        tangent = (WIDE(dt)/2)*rates*(f0 + f1)
        ideal = (WIDE(dt)/2)*rates*(wide_start*f0 + primary_ab*f1)
        ideal_log = np.log1p(ideal/wide_start)
        inc = increment[:2].astype(WIDE)
        write = wide_end - wide_start - inc
        parts = {"tangent": tangent, "integration": ideal_log - tangent,
                 "increment_arithmetic": np.log1p((inc - ideal)/(wide_start + ideal)),
                 "write": np.log1p(write/(wide_start + inc))}
        for k, v in parts.items():
            ab_tot[k] += a6run.coords(v)
        g0 = start.X.astype(WIDE)*start.alpha.astype(WIDE)*start.K.astype(WIDE)
        g1 = primary.X.astype(WIDE)*primary.alpha.astype(WIDE)*primary.K.astype(WIDE)
        x_rate = (WIDE(dt)/2)*(g0 + g1)/3
        x_tot["tangent"] += x_rate
        x_tot["increment_arithmetic"] += increment[2].astype(WIDE) - x_rate
        x_tot["write"] += end_[2].astype(WIDE) - fields[2].astype(WIDE) - increment[2].astype(WIDE)
        carry["previous"] = end_
        carry["count"] += 1

    def lapse_probe(grid, geometry, scalars, matter, result):
        alpha, kdot = result
        res = (w1arms.k_rhs(grid, geometry, copy.deepcopy(scalars), copy.deepcopy(matter), vac, alpha) - kdot)[:-1]
        probe["max"] = max(probe["max"], float(np.max(np.abs(res))))
        probe["solves"] += 1

    def last_cell_probe(dense_too):
        def probe_(grid, geometry, scalars, matter, result):
            if dense_too:
                lapse_probe(grid, geometry, scalars, matter, result)
            alpha, kdot = result
            K_t = w1arms.k_rhs(grid, geometry, copy.deepcopy(scalars), copy.deepcopy(matter), vac, alpha)
            last_solve.clear()
            last_solve.update(alpha=np.array(alpha, copy=True), kdot=float(kdot), K_t_last=float(K_t[-1]),
                              K_t_minus_kdot_last=float(K_t[-1] - kdot))
        return probe_

    def write_record(final=False, state=None):
        record = {"arm": arm, "repair": mode, "rows": "new", "ring": True, "dr": dr, "n": n, "phase": phase,
                  "lambda": .03/divisor, "dt": dt, "steps": steps, "end": end, "term_on": term_on,
                  "term_wrap_present": term is not None, "term_calls": None if term is None else term.calls,
                  "record_stride": stride, "dense_stride": dense_stride, "far_cell": far, "preflight": pre,
                  "manifest": None if manifest_path is None else str(manifest_path),
                  "u_solve_source_sha256": src_sha,
                  "feeding": registry.summary() if registry is not None else None,
                  "saves": saves, "per_step": per_step, "dense": dense, "lapse_solves": kernel.solves,
                  "step_wall": float(np.mean(np.diff(walls))) if len(walls) > 1 else None,
                  "state_sha256": state_sha256(state) if final else None, "complete": final}
        tmp = out / f"{name}.json.tmp"
        tmp.write_text(json.dumps(record, allow_nan=False))
        tmp.replace(out / f"{name}.json")

    def check_feeding():
        if registry is not None and registry.holds and phase == "full":
            write_record()
            raise SystemExit(f"{name}: feeding hold {dict(registry.holds)}; arm stopped")

    def accepted(state, i):
        walls.append(time.perf_counter())
        g = state.geometry
        row = None
        if i in record_steps:
            row = dict(t=state.t, **origin_trace.snapshot(state.grid, g, state.scalars, state.matter, vac))
            H, M = row["cells"]["H"][:6], row["cells"]["M"][:6]
            finite = bool(np.all(np.isfinite(H)) and np.all(np.isfinite(M)))
            per_step.append({"step": i, "t": state.t, "H": H, "M": M, "finite": finite})
        if i in dense_steps:
            dense.append({"step": i, "t": state.t,
                          **{k: np.asarray(getattr(g, k))[:DENSE_CELLS].tolist() for k in CENTRE_FIELDS},
                          "K_far": float(g.K[far]),
                          "stage_max_abs_K_t_minus_kdot": probe["max"] if probe["solves"] else None,
                          "lapse_solves_probed": probe["solves"]})
        dense_next = (i + 1) in dense_steps
        if (i + 1) in last_cell_steps:
            last_solve.clear()
            kernel.lapse_probe = last_cell_probe(dense_next)
        else:
            kernel.lapse_probe = lapse_probe if dense_next else None
        probe.update(max=0.0, solves=0)
        check_feeding()
        if i % 200 == 0:
            print(name, "step", i, "t", state.t, "H0", per_step[-1]["H"][0] if row else None, flush=True)
        if i not in save_steps:
            return
        if carry["count"] != i:
            raise ValueError("ledger and accepted steps out of step")
        t = save_steps[i]
        obs = areal_trace.observe(state, vac, row)
        H_full, M_full, C_full = full_hmc(state, vac)
        idx = origin_trace.SAMPLES
        if H_full[idx].tolist() != row["cells"]["H"] or M_full[idx].tolist() != row["cells"]["M"]:
            raise RuntimeError("full H, M do not equal the snapshot's samples")
        endpoint = np.stack(metric_balance.metric_arrays(g, WIDE))
        x_identity = float(np.max(abs(endpoint[2] - carry["initial"][2] - sum(x_tot.values()))))
        ab_identity = float(np.max(abs(a6run.coords(np.log1p((endpoint[:2] - carry["initial"][:2])
                                                             / carry["initial"][:2])) - sum(ab_tot.values()))))
        if x_identity > 1e-12 or ab_identity > 1e-12:
            raise ValueError(f"ledger does not telescope at t {t}: {x_identity} {ab_identity}")
        saves[f"{t:g}"] = {"step": i, "t": state.t, "observe": obs["cells"], "row": row["cells"],
                           "ledger_identity_gap": {"X": x_identity, "DT": ab_identity},
                           "K_centre": np.asarray(g.K)[:DENSE_CELLS].tolist(), "K_far": float(g.K[far]),
                           "R5_cells_0_13": identity.r5(g),
                           "r": np.asarray(state.grid.centers, float).tolist(),
                           "H_full": H_full.tolist(), "M_full": M_full.tolist(), "C_full": C_full.tolist()}
        if i in last_cell_steps:
            if not last_solve or not np.array_equal(last_solve["alpha"], g.alpha):
                raise RuntimeError("last-cell record: the step's newest solve is not the accepted state's lapse")
            saves[f"{t:g}"]["last_cell"] = {
                "alpha_full": np.asarray(g.alpha, float).tolist(), "kdot": last_solve["kdot"],
                "K_t_last_cell": last_solve["K_t_last"], "K_t_minus_kdot_last_cell": last_solve["K_t_minus_kdot_last"],
                "last_cell": int(state.grid.n - 1), "r_last_cell": float(state.grid.centers[-1]),
                "records_only": True}
        a6run.save_state(out / f"{name}-t{t:g}.npz", state, vac, {
            "endpoint": endpoint, "initial": carry["initial"],
            **{f"X_{k}": v for k, v in x_tot.items()}, **{f"DT_{k}": v for k, v in ab_tot.items()}})
        write_record()

    def undo():
        if term is not None:
            term_mod.uninstall(vac, term)
        repair.uninstall(originals)

    kernel = Kernel(vac, stage, mode=mode, solver=solver, registry=registry)
    kernel.lapse_probe = lapse_probe     # the setup solve belongs to dense row 0
    if term is not None:
        term.on = False                  # setup is the same t = 0 state in every arm; the term is on from step 1
    state = build(dr, vac, kernel)
    if term is not None:
        term.on = term_on
    report = {}
    ok = t0_checks(dr, state, vac, report)
    research_now = report["harness_sha256"]
    if manifest is not None:
        problems += identity.manifest_problems(manifest, pre["profile"], pre["trees"], research_now)
    if not ok:
        problems.append("t = 0 checks not clean")
    pre["t0_checks"] = {k: v for k, v in report.items() if k != "row0_cells"}
    if problems:
        undo()
        (out / f"{name}-REFUSED.json").write_text(json.dumps({"problems": problems, "preflight": pre}, indent=1))
        raise SystemExit(f"refusing to start {name}: {problems}")

    assert_finite_state(state)
    accepted(state, 0)
    attempts = 0
    for i in range(1, steps + 1):
        kernel.enabled = True
        kernel.term_calls = 0
        kernel.boundary_calls = 0
        advanced = advance_with_radiation_admissibility_retries(kernel, state, dt)
        if advanced.retry_count:
            raise RuntimeError("retry would break the matched times")
        attempts += len(advanced.attempts)
        state = advanced.state
        if kernel.term_calls != 3 or kernel.boundary_calls != 2:
            raise RuntimeError("unexpected stage count")
        assert_finite_state(state)
        accepted(state, i)
    if attempts != steps or (steps_override is None and
                             not np.isclose(state.t, end, atol=max(1e-17, steps*np.spacing(end)), rtol=0)):
        raise RuntimeError("unexpected attempts or end time")
    end_profile = identity.host_profile()
    closure, research = identity.import_closure("new", HARNESS_ROOT, HARNESS_ROOT)
    pre["end_of_arm"] = {"profile_unchanged": end_profile == pre["profile"], "boot_id": end_profile["boot_id"],
                         "harness_unchanged": harness_files(research) == research_now,
                         "import_closure_A": closure}
    pre["attempts"] = attempts
    write_record(final=True, state=state)
    undo()
    void = not (pre["end_of_arm"]["profile_unchanged"] and pre["end_of_arm"]["harness_unchanged"] and closure["pass"])
    print(name, "done", steps, "VOID" if void else "complete", per_step[-1]["H"][0], flush=True)
    if void:
        raise SystemExit(f"{name}: identity changed during the arm; the arm is void")
