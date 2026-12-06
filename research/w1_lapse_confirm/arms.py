"""Dry load and arm stepping for the W1 lapse confirming run. Imported by run.py after its import root exists.

The arm loop follows research/w1_fring_smoke/origin_trace.run and research/w1_fring_a6/run.run_arm (A6 records and
the A7 in-run write ledger), with three changes the amendments call for:
  - origin_trace.run's equality check against 05c2a09 is replaced by the AMENDMENT-3 A import-closure check
    (both runnable trees fail the old check by design);
  - the pinned origin trace is a diagnostic only (AMENDMENT-2), so a mismatch is recorded, not raised;
  - the dense centre record (design s3) and the stage-level |K_t - kdot| at every lapse solve of a dense step.
Nothing in the step itself is changed: the kernel is origin_trace.Observer (V55ProductionKernel) with A6's quiet
stage record, and the lapse probe only reads (it works on a deep copy of the stage geometry).
"""
import copy
import dataclasses
import hashlib
import json
import subprocess
import time
import types
from pathlib import Path

import numpy as np

from engine import scalar_system as ss, v55_initial as vi, v55_pirk_adapter as ad
from engine.adaptive_step import advance_with_radiation_admissibility_retries
from engine.native_geometry.evolution import native_cmc_explicit_metric_rhs
from engine.production_kernel import NativeSphericalCellGrid
from engine.run_production import assert_finite_state
from research.w1_fring_a6 import run as a6run
from research.w1_fring_smoke import areal_trace, metric_balance, origin_trace
from research.w1_lapse_confirm import gates, identity
from research.w1_lapse_confirm.run import (ARMS, CENTRE_FIELDS, DENSE_CELLS, DENSE_STRIDE, DR, END, FAR_CELL,
                                           HARNESS_ROOT, SHORT_END)

WIDE = metric_balance.WIDE
X_TERMS, AB_TERMS = a6run.X_TERMS, a6run.AB_TERMS
TRACE = HARNESS_ROOT / "results/research/w1_fring_origin_trace"


def harness_files(research_shas):
    """Harness file sha256 (AMENDMENT-4 s3): every research file imported, plus this package's data files."""
    files = dict(research_shas)
    for p in sorted(Path(__file__).parent.glob("*")):
        if p.suffix in (".py", ".json"):
            files[p.relative_to(HARNESS_ROOT).as_posix()] = identity.sha(p)
    return dict(sorted(files.items()))


def other_rows_solver(rows, engine_tree):
    """The other row set's engine/cmc_gauge.py, read from git, as a module inside the engine package (not in
    sys.modules, so it is outside the import closure). Used only for the dry load's t = 0 comparison solve."""
    rev = identity.OLD_ROWS if rows == "new" else identity.NEW_ROWS
    src = subprocess.check_output(["git", "show", f"{rev}:engine/cmc_gauge.py"], cwd=HARNESS_ROOT, text=True)
    mod = types.ModuleType("engine._cmc_gauge_other")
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


class Kernel(origin_trace.Observer):
    """origin_trace's observer kernel with A6's quiet stage record and a read-only probe on every lapse solve."""

    def __init__(self, vacuum, stage_observer=None):
        super().__init__(vacuum, stage_observer)
        self.lapse_probe = None

    def record(self, stage, grid, geometry, scalars, matter):
        if self.stage_observer is not None:
            self.stage_observer(stage, grid, geometry.copy())

    def _solve_lapse(self, grid, geometry, scalars, matter, **kwargs):
        result = super()._solve_lapse(grid, geometry, scalars, matter, **kwargs)
        if self.lapse_probe is not None:
            self.lapse_probe(grid, geometry, scalars, matter, result)
        return result


def build(field, vac, kernel):
    """Initial state, exactly as origin_trace.run builds it (A6 slices)."""
    go = ad.vendor_modules()[0]
    n = round(60/DR)
    grid = go.SphericalCellGrid(n, 60.)
    opts = dict(resolution=n, r_max=60., outer_edge="open_edge", eight_node_areal=True)
    if field == "A":
        key = f"dr{DR:g}"
        labels = json.loads(Path("results/research/w1_c9_static/input_checks/report.json").read_text())
        with np.load(origin_trace.INPUT, allow_pickle=False) as z:
            values = [np.array(z[key + "_" + k], dtype=float) for k in ("S", "PS", "D", "PD")]
        values.extend((np.full(n, .179055), np.full(n, .00341913)))
        supplied = vi.SuppliedSlice(ss.ScalarFields(*values), np.asarray(grid.centers).copy(),
                                    .0056689681106181795, {.025: 1.943e-7, .05: 1.949e-7}[DR],
                                    labels["grids"][key]["G0.1_label"])
        return kernel.initialize(**opts, initial_structure="supplied_slice", supplied_slice=supplied)
    return kernel.initialize(**opts, initial_structure="none")


def preflight(arm, engine_tree):
    """Profile and tree checks that need no engine state. Returns (problems, record)."""
    rows = ARMS[arm][0]
    profile = identity.host_profile()
    problems = identity.profile_problems(profile)
    tree_p, trees = identity.tree_problems(rows, HARNESS_ROOT, engine_tree)
    problems += tree_p
    _, vac, _ = ad.vendor_modules()
    if vac.KO_EPSILON != 0:
        problems.append("expected KO off")
    return problems, {"profile": profile, "trees": trees, "KO_EPSILON": float(vac.KO_EPSILON)}


def t0_checks(arm, engine_tree, state, vac, report):
    rows, field, _, _ = ARMS[arm]
    g = state.geometry
    report["inputs_B"] = identity.input_identity(HARNESS_ROOT, origin_trace.DIGEST)
    row0 = origin_trace.snapshot(state.grid, g, state.scalars, state.matter, vac)["cells"]
    trace0 = json.loads((TRACE / f"{field}-0.05.json").read_text())["rows"][0]
    report["t0_vs_591_trace_C"] = identity.t0_check(row0, trace0)
    report["R5_t0_cells_0_13"] = identity.r5(g)
    closure, research = identity.import_closure(rows, HARNESS_ROOT, engine_tree)
    report["import_closure_A"] = closure
    report["harness_sha256"] = harness_files(research)
    return (report["inputs_B"]["pass"] and report["t0_vs_591_trace_C"]["pass"] and closure["pass"]
            and state.t == 0.0)


def setup_array_shas(roots, depth=4):
    """AMENDMENT-6 r4 s2a (Big L): sha256 of every array of the t = 0 state and of every array the setup builds.
    Walks each root through dataclass fields, instance attributes, dicts, lists and tuples (up to `depth` levels,
    each object once); an array is hashed with its dtype and shape; a float or int is kept as its exact hex. Reads
    only; nothing is changed."""
    out, seen = {}, set()

    def walk(obj, path, level):
        if isinstance(obj, np.ndarray):
            a = np.ascontiguousarray(obj)
            h = hashlib.sha256(f"{a.dtype.str}{a.shape}".encode())
            h.update(a.tobytes())
            out[path] = h.hexdigest()
            return
        if isinstance(obj, (bool, np.bool_)):
            out[path] = str(bool(obj))
            return
        if isinstance(obj, (float, np.floating)):
            out[path] = float(obj).hex()
            return
        if isinstance(obj, (int, np.integer)):
            out[path] = str(int(obj))
            return
        if obj is None or isinstance(obj, (str, bytes, types.ModuleType, type)) or callable(obj) and not \
                hasattr(obj, "__dict__") or level >= depth or id(obj) in seen:
            return
        seen.add(id(obj))
        if isinstance(obj, dict):
            items = [(str(k), v) for k, v in obj.items()]
        elif isinstance(obj, (list, tuple)):
            items = [(str(i), v) for i, v in enumerate(obj)]
        elif dataclasses.is_dataclass(obj):
            items = [(f.name, getattr(obj, f.name)) for f in dataclasses.fields(obj)]
        elif hasattr(obj, "__dict__"):
            items = [(k, v) for k, v in vars(obj).items() if not k.startswith("__")]
        else:
            items = [(k, getattr(obj, k)) for k in getattr(type(obj), "__slots__", ()) if hasattr(obj, k)]
        for k, v in sorted(items, key=lambda kv: kv[0]):
            if not callable(v) or isinstance(v, np.ndarray) or hasattr(v, "__dict__"):
                walk(v, f"{path}/{k}", level + 1)

    for name, root in roots.items():
        walk(root, name, 0)
    return dict(sorted(out.items()))


def dry_load(arm, engine_tree, out):
    """Zero time steps. No advance call is made."""
    rows, field, divisor, steps = ARMS[arm]
    problems, report = preflight(arm, engine_tree)
    report.update(arm=arm, rows=rows, field=field, divisor=divisor, dt=0.03*DR/divisor, span_steps=steps,
                  time_steps_taken=0)
    _, vac, _ = ad.vendor_modules()
    kernel = Kernel(vac)
    state = build(field, vac, kernel)
    ok = t0_checks(arm, engine_tree, state, vac, report)
    # One CMC solve at t = 0 per row set (AMENDMENT-2 dry load), on the setup state; the state is not changed.
    g, sc, mt = state.geometry, state.scalars, state.matter
    stored = np.array(g.alpha, float)
    from engine import cmc_gauge as own
    other, other_sha = other_rows_solver(rows, engine_tree)
    solvers = {"old": own if rows == "old" else other, "new": own if rows == "new" else other}
    solved = {}
    for k, solver in solvers.items():
        alpha, kdot = solver.solve_cmc_lapse(state.grid, g, sc, mt)
        res = (k_rhs(state.grid, g, sc, mt, vac, alpha) - kdot)[:-1]
        solved[k] = alpha
        report.setdefault("t0_lapse", {})[f"{k}_rows"] = {
            "kdot": float(kdot), "alpha_min": float(alpha.min()),
            "max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res))), "argmax": int(np.argmax(np.abs(res)))}
    if not np.array_equal(g.alpha, stored):
        raise SystemExit("a t = 0 solve changed the state")
    d = solved["new"] - solved["old"]
    report["t0_lapse"].update({
        "max_abs_alpha_new_minus_old": float(np.max(np.abs(d))), "argmax": int(np.argmax(np.abs(d))),
        "setup_alpha_minus_own_rows_solve_max_abs": float(np.max(np.abs(stored - solved[rows]))),
        "other_rows_cmc_gauge_sha256": other_sha,
        "R5_alpha_old_rows_solve": identity.uniformity(solved["old"]),
        "R5_alpha_new_rows_solve": identity.uniformity(solved["new"])})
    report["t0_setup_array_sha256"] = setup_array_shas({
        "state": state, "grid": state.grid, "geometry": g, "scalars": sc, "matter": mt, "kernel": kernel,
        "lapse_solve_old_rows": solved["old"], "lapse_solve_new_rows": solved["new"]})
    if not np.array_equal(g.alpha, stored):
        raise SystemExit("hashing the setup arrays changed the state")
    report["refuse_to_start_problems"] = problems
    report["clean"] = bool(ok and not problems)
    (out / f"dryload-{arm}.json").write_text(json.dumps(report, indent=1) + "\n")
    print(arm, "dry load", "CLEAN" if report["clean"] else "NOT CLEAN", problems, flush=True)


def make_manifest(out):
    loads = {arm: json.loads((out / f"dryload-{arm}.json").read_text()) for arm in ARMS}
    first = loads["A1n"]
    problems = [f"{a} not clean" for a, d in loads.items() if not d["clean"]]
    for a, d in loads.items():
        if d["trees"]["harness_commit"] != first["trees"]["harness_commit"]:
            problems.append(f"{a}: harness commit differs")
        if d["harness_sha256"] != first["harness_sha256"]:
            problems.append(f"{a}: harness file sha256 differ")
        if d["profile"] != first["profile"]:
            problems.append(f"{a}: profile differs")
    manifest = {"harness_commit": first["trees"]["harness_commit"], "harness_sha256": first["harness_sha256"],
                "profile": first["profile"], "dry_load_files": {a: identity.sha(out / f"dryload-{a}.json")
                                                                for a in ARMS},
                "problems": problems, "clean": not problems}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print("manifest", "CLEAN" if manifest["clean"] else "NOT CLEAN", problems, flush=True)


def step_arm(arm, engine_tree, out, manifest_path, phase, tag, probe_on=True):
    """Takes time steps. Refuses to start on any change since the dry load.

    probe_on=False (AMENDMENT-5 s4, p2 only): the lapse probe is never attached, so the step runs with no probe
    call at all; the dense stage residual is then recorded as None. Everything else is identical."""
    rows, field, divisor, span = ARMS[arm]
    manifest = json.loads(manifest_path.read_text())
    problems, pre = preflight(arm, engine_tree)
    dt = 0.03*DR/divisor
    end = {"p2": 10*dt, "p3": 10*dt, "short": SHORT_END, "full": END}[phase]
    steps = round(end/dt)
    if phase == "full" and steps != span:
        raise SystemExit("unexpected span")
    if not probe_on and phase != "p2":
        raise SystemExit("probe off is only for the AMENDMENT-5 s4 A1o p2 check")
    name = f"{arm}-{phase}" + (f"-{tag}" if tag else "") + ("" if probe_on else "-probeoff")
    save_steps = {round(t/dt): t for t in gates.SAVES if round(t/dt) <= steps}
    stride = DENSE_STRIDE[divisor]
    dense_steps = set(range(0, steps + 1, stride)) | {steps}
    trace = json.loads((TRACE / f"{field}-0.05.json").read_text())["rows"]

    _, vac, _ = ad.vendor_modules()
    n = round(60/DR)
    native = NativeSphericalCellGrid(n, 60.)
    x_tot = {k: np.zeros(n, dtype=WIDE) for k in X_TERMS}
    ab_tot = {k: np.zeros((2, n), dtype=WIDE) for k in AB_TERMS}
    stages, carry = {}, {"previous": None, "initial": None, "count": 0}
    per_step, dense, saves, walls = [], [], {}, []
    trace_diag = []
    probe = {"max": 0.0, "solves": 0}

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
        # Deep copies: the probe cannot write into anything the step uses.
        res = (k_rhs(grid, geometry, copy.deepcopy(scalars), copy.deepcopy(matter), vac, alpha) - kdot)[:-1]
        probe["max"] = max(probe["max"], float(np.max(np.abs(res))))
        probe["solves"] += 1

    def write_record(final=False):
        record = {"arm": arm, "rows": rows, "ring": field == "A", "phase": phase, "tag": tag, "probe": "on" if probe_on else "off",
                  "lambda": .03/divisor, "dt": dt, "steps": steps, "preflight": pre, "manifest": str(manifest_path),
                  "saves": saves, "per_step": per_step, "dense": dense,
                  "origin_trace_diagnostic_first_rows": trace_diag,
                  "step_wall": float(np.mean(np.diff(walls))) if len(walls) > 1 else None, "complete": final}
        tmp = out / f"{name}.json.tmp"
        tmp.write_text(json.dumps(record, allow_nan=False))
        tmp.replace(out / f"{name}.json")

    def accepted(state, row):
        i = len(per_step)
        if divisor == 1 and i < 11 and i < len(trace):  # the pinned trace is at dt 1.5e-3 (diagnostic only)
            trace_diag.append({"step": i, "equal_to_pinned_origin_trace": row == trace[i]})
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
        kernel.lapse_probe = lapse_probe if probe_on and (i + 1) in dense_steps else None
        probe.update(max=0.0, solves=0)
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

    kernel = Kernel(vac, stage)
    kernel.lapse_probe = lapse_probe if probe_on else None  # the setup solve belongs to dense row 0
    state = build(field, vac, kernel)
    report = {}
    ok = t0_checks(arm, engine_tree, state, vac, report)
    research_now = report["harness_sha256"]
    problems += identity.manifest_problems(manifest, pre["profile"], pre["trees"], research_now)
    if not ok:
        problems.append("t = 0 checks (A, B, C) not clean")
    pre["t0_checks"] = report
    if problems:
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
    # End-of-arm identity: same container life, same harness files, closure unchanged by lazy imports.
    end_profile = identity.host_profile()
    closure, research = identity.import_closure(rows, HARNESS_ROOT, engine_tree)
    pre["end_of_arm"] = {"profile_unchanged": end_profile == pre["profile"],
                         "boot_id": end_profile["boot_id"],
                         "harness_unchanged": harness_files(research) == research_now,
                         "import_closure_A": closure}
    pre["attempts"] = attempts
    write_record(final=True)
    void = not (pre["end_of_arm"]["profile_unchanged"] and pre["end_of_arm"]["harness_unchanged"] and closure["pass"])
    print(name, "done", steps, "VOID" if void else "complete", per_step[-1]["H"][0], flush=True)
    if void:
        raise SystemExit(f"{name}: identity changed during the arm; all arms are void (AMENDMENT-2 s1)")
