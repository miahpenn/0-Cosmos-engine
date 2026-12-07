"""Dry load and arm stepping for the W1 G4 stepping check (DESIGN r2 with AMENDMENTS 1 and 2). Wright, 2026-12-07.
Imported by run.py after the W1 import root exists (engine from this harness tree = PR #620 head c7a6e2a8).

Arms (no ring, dr 0.05, open edge, eight-node start, KO off, PIRK, the W1 harness's pins, dense records, fixed dt):
  B1u  u-solve, K reads 1 + u   dt 0.0015   1097 steps to t 1.6455
  B2u  u-solve, K reads 1 + u   dt 0.00075  2194 steps
  B1f  u-solve, u fed           dt 0.0015   1097 steps
  B2f  u-solve, u fed           dt 0.00075  2194 steps
  B2n  as coded (fresh control) dt 0.00075  2194 steps
The step itself is the W1 harness's (research/w1_lapse_confirm/arms.py step_arm), copied with three changes: the
kernel's lapse solve is the arm's repair, F arms install the feeding wrap, and the arm ends at t 1.6455. B2n runs
through exactly the W1 path (same kernel class, same probe schedule), so it can be compared with the stored B2n
bit for bit.
"""
import copy
import json
import tempfile
import time
from pathlib import Path

import numpy as np

from engine import cmc_gauge, v55_pirk_adapter as ad
from engine.adaptive_step import advance_with_radiation_admissibility_retries
from engine.native_geometry.evolution import native_cmc_explicit_metric_rhs
from engine.production_kernel import NativeSphericalCellGrid
from engine.run_production import assert_finite_state
from research.w1_fring_a6 import run as a6run
from research.w1_fring_smoke import areal_trace, metric_balance, origin_trace
from research.w1_lapse_confirm import arms as w1arms, gates, identity
from research.w1_lapse_confirm.run import CENTRE_FIELDS, DENSE_CELLS, DENSE_STRIDE, DR, FAR_CELL, HARNESS_ROOT
from research.w1_stepcheck import repair

ARMS = {  # name: (repair, divisor, steps to END)
    "B1u": ("u", 1, 1097), "B2u": ("u", 2, 2194), "B1f": ("f", 1, 1097), "B2f": ("f", 2, 2194),
    "B2n": ("n", 2, 2194)}
END = 1.6455
P10_ARMS = ("B2f", "B2n")          # AMENDMENT 1 s2: the 10-step F piece, and B2n registering without substituting
INPUTS = HARNESS_ROOT / "results/research/w1_stepcheck_inputs"
SAVED = INPUTS / "B2n-full-t0.8235.npz"
SAVED_SHA256 = "b6aa90ce9e0d5f7afa772f21587f910a5de8d9dc3ad98d6e39e7da8c8cb1b616"
SAVED_T = 0.8235                   # label
SAVED_CLOCK_T = 0.8235000000000035  # exact clock of the saved state: B2n-full.json saves["0.8235"] (step 1098)
WIDE = metric_balance.WIDE
X_TERMS, AB_TERMS = a6run.X_TERMS, a6run.AB_TERMS
TRACE = w1arms.TRACE
# Dry-load hold points (AMENDMENT 1 s1)
U_RESIDUAL_HOLD = 3e-12
F_RESIDUAL_HOLD = 1e-15            # cells 0..n-2; cell n-1 reported apart (AMENDMENT 2 s3 open 1)
MUST_FAIL_ABOVE = 3e-12
WAY_III_CENTRE = 4.01e-11          # r2 s4 item 3: alpha shift centre size within 10% of way (iii)


# ---------------------------------------------------------------- harness identity

def harness_files(research_shas):
    """sha256 of every research file imported, every file of both packages, and the inputs."""
    files = dict(research_shas)
    for pkg in (Path(w1arms.__file__).parent, Path(__file__).parent):
        for p in sorted(pkg.glob("*")):
            if p.suffix in (".py", ".json"):
                files[p.relative_to(HARNESS_ROOT).as_posix()] = identity.sha(p)
    for p in sorted(INPUTS.glob("*")):
        files[p.relative_to(HARNESS_ROOT).as_posix()] = identity.sha(p)
    return dict(sorted(files.items()))


def preflight():
    profile = identity.host_profile()
    problems = identity.profile_problems(profile)
    tree_p, trees = identity.tree_problems("new", HARNESS_ROOT, HARNESS_ROOT)
    problems += tree_p
    _, vac, _ = ad.vendor_modules()
    if vac.KO_EPSILON != 0:
        problems.append("expected KO off")
    return problems, {"profile": profile, "trees": trees, "KO_EPSILON": float(vac.KO_EPSILON)}


def t0_checks(state, vac, report):
    """W1's t = 0 checks A, B and C for the control field B (research/w1_lapse_confirm/arms.py t0_checks)."""
    g = state.geometry
    report["inputs_B"] = identity.input_identity(HARNESS_ROOT, origin_trace.DIGEST)
    row0 = origin_trace.snapshot(state.grid, g, state.scalars, state.matter, vac)["cells"]
    trace0 = json.loads((TRACE / "B-0.05.json").read_text())["rows"][0]
    report["t0_vs_591_trace_C"] = identity.t0_check(row0, trace0)
    report["R5_t0_cells_0_13"] = identity.r5(g)
    closure, research = identity.import_closure("new", HARNESS_ROOT, HARNESS_ROOT)
    report["import_closure_A"] = closure
    report["harness_sha256"] = harness_files(research)
    return (report["inputs_B"]["pass"] and report["t0_vs_591_trace_C"]["pass"] and closure["pass"]
            and state.t == 0.0)


# ---------------------------------------------------------------- the repairs in the kernel

class RepairKernel(w1arms.Kernel):
    """The W1 harness kernel with the arm's lapse solve. mode n: as coded (W1's path, untouched); u, f: u-solve.
    A registry (F arms, and B2n's register-only 10-step piece) receives every solve before its alpha is used."""

    def __init__(self, vacuum, stage_observer=None, mode="n", solver=None, registry=None):
        super().__init__(vacuum, stage_observer)
        self.mode, self.solver, self.registry = mode, solver, registry
        self.solves = 0

    def _solve_lapse(self, grid, geometry, scalars, matter, **kwargs):
        self.solves += 1
        if self.mode == "n" and self.registry is None:
            return super()._solve_lapse(grid, geometry, scalars, matter, **kwargs)   # W1's path, unchanged
        if self.mode == "n":   # register-only (B2n's 10-step piece): as-coded solve, registered before the probe
            result = super(w1arms.Kernel, self)._solve_lapse(grid, geometry, scalars, matter, **kwargs)
            self.registry.register_metric(geometry.a, geometry.b)
            self.registry.register(result[0], np.asarray(result[0]) - 1.0)
            if self.lapse_probe is not None:
                self.lapse_probe(grid, geometry, scalars, matter, result)
            return result
        if kwargs:
            raise RuntimeError("the u-solve arms carry no electromagnetic projection")
        self.solver.LAST_U[0] = None
        result = self.solver.solve_cmc_lapse(grid, geometry, scalars, matter)
        u = self.solver.LAST_U[0]
        if u is None or not np.array_equal(result[0], 1.0 + u):
            raise RuntimeError("u-solve did not return alpha = 1 + u")
        if self.registry is not None:
            self.registry.register_metric(geometry.a, geometry.b)
            self.registry.register(result[0], u)
        if self.lapse_probe is not None:
            self.lapse_probe(grid, geometry, scalars, matter, result)
        return result


def grid_classes():
    go = ad.vendor_modules()[0]
    return (go.SphericalCellGrid, NativeSphericalCellGrid)


# ---------------------------------------------------------------- saved state

def load_saved(state, vac, path=SAVED, sha256=SAVED_SHA256, t=SAVED_CLOCK_T):
    """Writes the saved B2n state into a freshly built B state (same grid and objects), then writes it back with
    the harness's own save_state and compares every array of the two files bit for bit (dtype, shape, bytes; same
    names). Runs before any solve on the saved state. Returns (state, round-trip record)."""
    got = identity.sha(path)
    if got != sha256:
        raise SystemExit(f"saved state {path.name}: sha256 {got} != pinned {sha256}")
    with np.load(path, allow_pickle=False) as z:
        stored = {k: np.array(z[k]) for k in z.files}
    g, sc, mt = state.geometry, state.scalars, state.matter
    used = set()
    for k in vac.ALL_FIELDS:
        np.copyto(getattr(g, k), stored[f"geometry_{k}"], casting="no")
        used.add(f"geometry_{k}")
    for k in ("S", "PS", "D", "PD", "phi", "Pi"):
        np.copyto(getattr(sc, k), stored[f"scalars_{k}"], casting="no")
        used.add(f"scalars_{k}")
    for species in ("dark_matter", "baryons", "radiation"):
        s = getattr(mt, species)
        for k in ("rest", "energy_t", "momentum_r"):
            np.copyto(getattr(s, k), stored[f"matter_{species}_{k}"], casting="no")
            used.add(f"matter_{species}_{k}")
    clock = stored["clock"]
    state.t, state.tau, state.e_folds = (float(x) for x in clock)
    used.add("clock")
    extra = {k: v for k, v in stored.items() if k not in used}
    with tempfile.TemporaryDirectory() as d:
        back = Path(d) / "roundtrip.npz"
        a6run.save_state(back, state, vac, extra)
        with np.load(back, allow_pickle=False) as z:
            written = {k: np.array(z[k]) for k in z.files}
    differ = sorted(k for k in set(stored) | set(written)
                    if k not in stored or k not in written or stored[k].dtype != written[k].dtype
                    or stored[k].shape != written[k].shape or stored[k].tobytes() != written[k].tobytes())
    record = {"file": path.relative_to(HARNESS_ROOT).as_posix(), "sha256": got, "arrays": len(stored),
              "state_arrays": len(used), "ledger_arrays_carried": sorted(extra), "arrays_differing": differ,
              "bitwise": not differ, "t": state.t, "t_expected": t}
    if state.t != t:
        record["bitwise"] = False
        record["arrays_differing"].append("clock: t is not the saved time")
    return state, record


# ---------------------------------------------------------------- dry load (zero time steps)

def _residual(grid, g, sc, mt, vac, alpha, kdot):
    return np.asarray(w1arms.k_rhs(grid, g, sc, mt, vac, alpha) - kdot, float)


def _state_snapshot(state):
    out = {f"geometry.{k}": np.array(getattr(state.geometry, k))
           for k in ("a", "b", "X", "alpha", "Aa", "K", "beta", "Lambda", "B")}
    out.update({f"scalars.{k}": np.array(getattr(state.scalars, k)) for k in ("S", "PS", "D", "PD", "phi", "Pi")})
    for species in ("dark_matter", "baryons", "radiation"):
        s = getattr(state.matter, species)
        out.update({f"matter.{species}.{k}": np.array(getattr(s, k)) for k in ("rest", "energy_t", "momentum_r")})
    out["clock"] = np.array([state.t, state.tau, state.e_folds])
    return out


def _shift_record(shift, centers):
    """alpha(u-solve) - alpha(as coded): centre, edge, and how closely it follows c0 + c2 r^2 (reported)."""
    r2 = np.asarray(centers, float)**2
    A = np.stack([np.ones_like(r2), r2], axis=1)
    coef, *_ = np.linalg.lstsq(A, shift, rcond=None)
    fit = A @ coef
    scale = float(np.max(np.abs(shift))) or 1.0
    return {"centre": float(shift[0]), "edge_last_cell": float(shift[-1]), "max_abs": float(np.max(np.abs(shift))),
            "argmax": int(np.argmax(np.abs(shift))), "parabola_fit_c0": float(coef[0]), "parabola_fit_c2": float(coef[1]),
            "parabola_fit_max_rel_residual": float(np.max(np.abs(shift - fit))/scale),
            "monotone_in_r": bool(np.all(np.diff(shift) <= 0) or np.all(np.diff(shift) >= 0))}


def dry_state(label, state, vac, solvers, registry, is_saved):
    """All dry-load readings on one state. Changes nothing in the state (checked)."""
    grid, g, sc, mt = state.grid, state.geometry, state.scalars, state.matter
    n = grid.n
    before = _state_snapshot(state)
    rec, holds = {"t": state.t}, []
    alpha_c, kdot = cmc_gauge.solve_cmc_lapse(grid, g, sc, mt)
    res_c = _residual(grid, g, sc, mt, vac, alpha_c, kdot)
    rec["as_coded"] = {"kdot": float(kdot), "max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res_c[:-1]))),
                       "argmax": int(np.argmax(np.abs(res_c[:-1])))}
    out = {}
    for name, (mod, src_sha) in solvers.items():
        mod.LAST_U[0] = None
        alpha_u, kdot_u = mod.solve_cmc_lapse(grid, g, sc, mt)
        u = mod.LAST_U[0]
        if kdot_u != kdot or not np.array_equal(alpha_u, 1.0 + u):
            raise SystemExit(f"{label} {name}: kdot or alpha = 1 + u does not hold")
        registry.active = False
        res_u = _residual(grid, g, sc, mt, vac, alpha_u, kdot)
        registry.register_metric(g.a, g.b)
        registry.register(alpha_u, u)
        registry.active = True
        res_f = _residual(grid, g, sc, mt, vac, alpha_u, kdot)
        registry.active = False
        out[name] = {"source_sha256": src_sha,
                     "U_max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res_u[:-1]))),
                     "U_argmax": int(np.argmax(np.abs(res_u[:-1]))),
                     "F_max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res_f[:-1]))),
                     "F_argmax": int(np.argmax(np.abs(res_f[:-1]))),
                     "F_cell_n-2": float(res_f[n - 2]), "F_cell_n-1": float(res_f[n - 1]),
                     "U_cell_n-2": float(res_u[n - 2]), "U_cell_n-1": float(res_u[n - 1]),
                     "u_centre": float(u[0]), "u_last": float(u[-1])}
        if name == "u":
            out[name]["alpha_shift_vs_as_coded"] = _shift_record(alpha_u - alpha_c, grid.centers)
    rec["solves"] = out
    u_rec = out["u"]
    # Hold points
    if not u_rec["U_max_abs_K_t_minus_kdot_cells_0_to_n-2"] <= U_RESIDUAL_HOLD:
        holds.append(f"{label}: U residual {u_rec['U_max_abs_K_t_minus_kdot_cells_0_to_n-2']:.3e} > {U_RESIDUAL_HOLD:g}")
    if not u_rec["F_max_abs_K_t_minus_kdot_cells_0_to_n-2"] <= F_RESIDUAL_HOLD:
        holds.append(f"{label}: F residual {u_rec['F_max_abs_K_t_minus_kdot_cells_0_to_n-2']:.3e} > {F_RESIDUAL_HOLD:g}"
                     f" at cell {u_rec['F_argmax']}")
    for mf in repair.MUST_FAIL_LINES:
        if mf.startswith("mf1") and not is_saved:
            out[mf]["counts"] = False   # u is close to zero at t = 0 (AMENDMENT 1 s1)
            continue
        out[mf]["counts"] = True
        for kind, key in (("U", "U_max_abs_K_t_minus_kdot_cells_0_to_n-2"), ("F", "F_max_abs_K_t_minus_kdot_cells_0_to_n-2")):
            if not out[mf][key] > MUST_FAIL_ABOVE:
                holds.append(f"{label}: must-fail {mf} reads {out[mf][key]:.3e} for {kind}, not above {MUST_FAIL_ABOVE:g}")
    shift = u_rec["alpha_shift_vs_as_coded"]
    if is_saved:
        if shift["edge_last_cell"] != 0.0:
            holds.append(f"{label}: alpha shift is not zero at the edge ({shift['edge_last_cell']:.3e})")
        if not abs(abs(shift["centre"]) - WAY_III_CENTRE) <= 0.1*WAY_III_CENTRE:
            holds.append(f"{label}: alpha shift centre {shift['centre']:.4e} not within 10% of way (iii) {WAY_III_CENTRE:g}")
    after = _state_snapshot(state)
    if before.keys() != after.keys() or any(before[k].tobytes() != after[k].tobytes() for k in before):
        raise SystemExit(f"{label}: a dry-load solve changed the state")
    rec["holds"] = holds
    return rec


def dry_load(out):
    """Zero time steps. Both dry-load states, the round trip, the hold points, the host record, the manifest."""
    problems, report = preflight()
    _, vac, _ = ad.vendor_modules()
    kernel = RepairKernel(vac)                      # as coded: builds the t = 0 state exactly as B2n does
    state = w1arms.build("B", vac, kernel)
    ok = t0_checks(state, vac, report)
    solvers = {"u": repair.load_solver(HARNESS_ROOT)}
    solvers.update({mf: repair.load_solver(HARNESS_ROOT, mf) for mf in repair.MUST_FAIL_LINES})
    report["u_solve_source_sha256"] = solvers["u"][1]
    report["must_fail_source_sha256"] = {mf: solvers[mf][1] for mf in repair.MUST_FAIL_LINES}
    registry = repair.Registry(feed=True)
    originals = repair.install(registry, grid_classes())
    registry.active = False
    try:
        report["t0"] = dry_state("t = 0 (H1 state)", state, vac, solvers, registry, is_saved=False)
        saved = w1arms.build("B", vac, RepairKernel(vac))
        saved, report["saved_state_round_trip"] = load_saved(saved, vac)
        if not report["saved_state_round_trip"]["bitwise"]:
            report["saved"] = None
            holds = ["saved state round trip is not bit for bit; no solve was made on it"]
        else:
            report["saved"] = dry_state(f"saved B2n t {SAVED_T}", saved, vac, solvers, registry, is_saved=True)
            holds = []
    finally:
        repair.uninstall(originals)
    report["feeding_dry_load"] = registry.summary()
    holds = report["t0"]["holds"] + (report["saved"] or {}).get("holds", []) + holds
    if registry.holds:
        holds.append(f"feeding: {dict(registry.holds)}")
    not_ab = report["feeding_dry_load"]["unmatched_alpha_like_elsewhere_not_a_or_b"]
    if not_ab:
        holds.append(f"feeding: unmatched alpha-like input that is not a or b: {not_ab}")
    report["holds"] = holds
    report["refuse_to_start_problems"] = problems
    report["t0_checks_pass"] = bool(ok)
    report["clean"] = bool(ok and not problems and not holds)
    (out / "dryload.json").write_text(json.dumps(report, indent=1) + "\n")
    manifest = {"harness_commit": report["trees"]["harness_commit"], "harness_sha256": report["harness_sha256"],
                "profile": report["profile"], "u_solve_source_sha256": report["u_solve_source_sha256"],
                "dry_load_file": identity.sha(out / "dryload.json"), "problems": problems + holds +
                ([] if ok else ["t = 0 checks (A, B, C) not clean"]), "clean": report["clean"]}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print("stepcheck dry load", "CLEAN" if report["clean"] else "NOT CLEAN", problems + holds, flush=True)
    return report["clean"]


# ---------------------------------------------------------------- stepping

def step_arm(arm, out, manifest_path, phase):
    """Takes time steps. Refuses to start on any change since the dry load. phase p10 (10 steps) or full (to
    t 1.6455). The body is W1's step_arm (research/w1_lapse_confirm/arms.py) with the repair kernel."""
    mode, divisor, span = ARMS[arm]
    if phase == "p10" and arm not in P10_ARMS:
        raise SystemExit(f"{arm} is not part of the 10-step piece")
    manifest = json.loads(manifest_path.read_text())
    problems, pre = preflight()
    dt = 0.03*DR/divisor
    end = {"p10": 10*dt, "full": END}[phase]
    steps = round(end/dt)
    if phase == "full" and steps != span:
        raise SystemExit("unexpected span")
    name = f"{arm}-{phase}"
    save_steps = {round(t/dt): t for t in gates.SAVES if round(t/dt) <= steps}
    stride = DENSE_STRIDE[divisor]
    dense_steps = set(range(0, steps + 1, stride)) | {steps}

    _, vac, _ = ad.vendor_modules()
    n = round(60/DR)
    native = NativeSphericalCellGrid(n, 60.)
    x_tot = {k: np.zeros(n, dtype=WIDE) for k in X_TERMS}
    ab_tot = {k: np.zeros((2, n), dtype=WIDE) for k in AB_TERMS}
    stages, carry = {}, {"previous": None, "initial": None, "count": 0}
    per_step, dense, saves, walls = [], [], {}, []
    probe = {"max": 0.0, "solves": 0}

    solver, src_sha = (None, None) if mode == "n" else repair.load_solver(HARNESS_ROOT)
    if src_sha is not None and src_sha != manifest["u_solve_source_sha256"]:
        problems.append("u-solve source differs from the dry load's")
    registry = None
    if mode == "f":
        registry = repair.Registry(feed=True)
    elif mode == "n" and phase == "p10":
        registry = repair.Registry(feed=False)
    originals = repair.install(registry, grid_classes()) if registry is not None else []

    def stage(stage_name, grid, geometry):  # research/w1_fring_a6/run.py run_arm.stage, unchanged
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

    def write_record(final=False):
        record = {"arm": arm, "repair": mode, "rows": "new", "ring": False, "phase": phase,
                  "lambda": .03/divisor, "dt": dt, "steps": steps, "end": end, "preflight": pre,
                  "manifest": str(manifest_path), "u_solve_source_sha256": src_sha,
                  "feeding": registry.summary() if registry is not None else None,
                  "saves": saves, "per_step": per_step, "dense": dense, "lapse_solves": kernel.solves,
                  "step_wall": float(np.mean(np.diff(walls))) if len(walls) > 1 else None, "complete": final}
        tmp = out / f"{name}.json.tmp"
        tmp.write_text(json.dumps(record, allow_nan=False))
        tmp.replace(out / f"{name}.json")

    def check_feeding():
        if registry is not None and registry.holds and phase == "full":
            write_record()
            raise SystemExit(f"{name}: feeding hold {dict(registry.holds)} (AMENDMENT 1 s2); arm stopped")

    def accepted(state, row):
        i = len(per_step)
        H, M = row["cells"]["H"][:6], row["cells"]["M"][:6]
        finite = bool(np.all(np.isfinite(H)) and np.all(np.isfinite(M)))
        per_step.append({"t": state.t, "H": H, "M": M, "finite": finite})
        walls.append(time.perf_counter())
        g = state.geometry
        if i in dense_steps:
            dense.append({"step": i, "t": state.t,
                          **{k: np.asarray(getattr(g, k))[:DENSE_CELLS].tolist() for k in CENTRE_FIELDS},
                          "K_600": float(g.K[FAR_CELL]),
                          "stage_max_abs_K_t_minus_kdot": probe["max"] if probe["solves"] else None,
                          "lapse_solves_probed": probe["solves"]})
        kernel.lapse_probe = lapse_probe if (i + 1) in dense_steps else None
        probe.update(max=0.0, solves=0)
        check_feeding()
        if i % 200 == 0:
            print(name, "step", i, "t", state.t, "H0", H[0], flush=True)
        if i not in save_steps:
            return
        if carry["count"] != i:
            raise ValueError("ledger and accepted steps out of step")
        t = save_steps[i]
        obs = areal_trace.observe(state, vac, row)
        endpoint = np.stack(metric_balance.metric_arrays(g, WIDE))
        x_identity = float(np.max(abs(endpoint[2] - carry["initial"][2] - sum(x_tot.values()))))
        ab_identity = float(np.max(abs(a6run.coords(np.log1p((endpoint[:2] - carry["initial"][:2])
                                                             / carry["initial"][:2])) - sum(ab_tot.values()))))
        if x_identity > 1e-12 or ab_identity > 1e-12:
            raise ValueError(f"ledger does not telescope at t {t}: {x_identity} {ab_identity}")
        saves[f"{t:g}"] = {"step": i, "t": state.t, "observe": obs["cells"], "row": row["cells"],
                           "ledger_identity_gap": {"X": x_identity, "DT": ab_identity},
                           "K_centre": np.asarray(g.K)[:DENSE_CELLS].tolist(), "K_600": float(g.K[FAR_CELL]),
                           "R5_cells_0_13": identity.r5(g)}
        a6run.save_state(out / f"{name}-t{t:g}.npz", state, vac, {
            "endpoint": endpoint, "initial": carry["initial"],
            **{f"X_{k}": v for k, v in x_tot.items()}, **{f"DT_{k}": v for k, v in ab_tot.items()}})
        write_record()

    kernel = RepairKernel(vac, stage, mode=mode, solver=solver, registry=registry)
    kernel.lapse_probe = lapse_probe   # the setup solve belongs to dense row 0
    state = w1arms.build("B", vac, kernel)
    report = {}
    ok = t0_checks(state, vac, report)
    research_now = report["harness_sha256"]
    problems += identity.manifest_problems(manifest, pre["profile"], pre["trees"], research_now)
    if not ok:
        problems.append("t = 0 checks (A, B, C) not clean")
    pre["t0_checks"] = report
    if problems:
        repair.uninstall(originals)
        (out / f"{name}-REFUSED.json").write_text(json.dumps({"problems": problems, "preflight": pre}, indent=1))
        raise SystemExit(f"refusing to start {name}: {problems}")

    def snap():
        assert_finite_state(state)
        row = dict(t=state.t, **origin_trace.snapshot(state.grid, state.geometry, state.scalars, state.matter, vac))
        accepted(state, row)

    snap()
    attempts = 0
    for _ in range(steps):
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
        snap()
    if attempts != steps or not np.isclose(state.t, end, atol=max(1e-17, steps*np.spacing(end)), rtol=0):
        raise RuntimeError("unexpected attempts or end time")
    end_profile = identity.host_profile()
    closure, research = identity.import_closure("new", HARNESS_ROOT, HARNESS_ROOT)
    pre["end_of_arm"] = {"profile_unchanged": end_profile == pre["profile"], "boot_id": end_profile["boot_id"],
                         "harness_unchanged": harness_files(research) == research_now,
                         "import_closure_A": closure}
    pre["attempts"] = attempts
    write_record(final=True)
    repair.uninstall(originals)
    void = not (pre["end_of_arm"]["profile_unchanged"] and pre["end_of_arm"]["harness_unchanged"] and closure["pass"])
    print(name, "done", steps, "VOID" if void else "complete", per_step[-1]["H"][0], flush=True)
    if void:
        raise SystemExit(f"{name}: identity changed during the arm; the arm is void")
