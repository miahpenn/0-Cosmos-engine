"""Dry load and arm stepping for the W1 ring convergence test at dr 0.025 (DESIGN r1, Drive
16obhsj305ud3dQT2ELMxtB1pt766kb86, with AMENDMENT 1, Drive 1yktTWGFRS90mGXU_h9PQJfnbeTUbOe3L) and the G4' no-ring
lanes (DRAFT r3 with its Amendment 1, Drive 1-3Srr7DBrKrZKJ0ku8xhtARlOKWRhp11, sha256 471693f4..., adopted by
Jeremiah 2026-12-07 21:00 UTC). Wright, 2026-12-07. Imported by run.py after the W1 import root exists (engine from
this harness tree, whose engine/ and vendor/ equal PR #620 head c7a6e2a8 and vendor d6052d60).

Arms (#620's rows, open edge, r_max 60, eight-node start, KO off, PIRK, fixed dt = 0.03 dr / divisor):
  R1f  ring, dr 0.025, F (u-solve, u fed)   dt 7.5e-4   2800 steps to t 2.1      records every step
  R2f  ring, dr 0.025, F                    dt 3.75e-4  5600 steps to t 2.1      records every 2nd step
  B1   no ring, dr 0.05, F                  dt 1.5e-3   1097 steps to t 1.6455   records every step
  B2   no ring, dr 0.05, F                  dt 7.5e-4   2194 steps to t 1.6455   records every step
  B1c  as B1, alpha held at exactly 1, no lapse solve (the G4' control)
  B2c  as B2, alpha held at exactly 1, no lapse solve
The step is the stepping check's (research/w1_stepcheck/arms.py step_arm, itself W1's), with: dr per arm (the ring
at dr 0.025 is built from native_static.npz key dr0.025, not interpolated), the end time per arm, the centre H and
M recorded only at the times the scorer uses (DESIGN r1 s6: every step in R1f, every second step in R2f; every
step in the G4' arms, r3 s2), the dense record at a longer stride on the ring, the full H and M arrays at each save
(DESIGN r1 s4's second reading), the unmatched-alpha watch following the state (DESIGN r1 s5 hold 2), and the
alpha = 1 flag (G4' r3 s4), off in every arm but B1c and B2c. The records only read.
AMENDMENT 2 (Drive 1NG5Q2LIpVL0MLmzKr3gdVwUTbCM0dXsd) s3, records only, ring arms: at t 0.8235, 1.6455 and the end
the save also holds the full radial alpha profile and, from the step's last lapse solve (the one on the completed
slice, whose alpha the accepted state carries, checked bit for bit), kdot and K_t in the last cell (K_t - kdot
elsewhere is taken over cells 0..n-2, so the last cell was never kept). H and M in full were already saved.
"""
import copy
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np

from engine import cmc_gauge, v55_pirk_adapter as ad
from engine.adaptive_step import advance_with_radiation_admissibility_retries
from engine.native_geometry.evolution import native_cmc_explicit_metric_rhs
from engine.production_kernel import NativeSphericalCellGrid
from engine.run_production import assert_finite_state
from engine.stress_energy import assemble_total_stress_energy
from research.w1_fring_a6 import run as a6run
from research.w1_fring_smoke import areal_trace, metric_balance, origin_trace
from research.w1_lapse_confirm import arms as w1arms, gates, identity
from research.w1_lapse_confirm.run import CENTRE_FIELDS, DENSE_CELLS, FAR_CELL, HARNESS_ROOT
from research.w1_stepcheck import arms as sc, repair
from research.w1_ring.watch import Registry

ARMS = {  # name: (field, dr, mode, divisor, end, steps, record stride, dense stride)
    "R1f": ("A", 0.025, "f", 1, 2.1, 2800, 1, 28),
    "R2f": ("A", 0.025, "f", 2, 2.1, 5600, 2, 56),
    "B1": ("B", 0.05, "f", 1, 1.6455, 1097, 1, 22),
    "B2": ("B", 0.05, "f", 2, 1.6455, 2194, 1, 44),
    "B1c": ("B", 0.05, "c", 1, 1.6455, 1097, 1, 22),
    "B2c": ("B", 0.05, "c", 2, 1.6455, 2194, 1, 44),
}
RING_ARMS = ("R1f", "R2f")
G4P_ARMS = ("B1", "B2", "B1c", "B2c")
SAVES = {"A": (0.015, 0.8235, 1.6455, 2.1), "B": (0.015, 0.8235, 1.6455)}
LAST_CELL_SAVES = {"A": (0.8235, 1.6455, 2.1), "B": ()}   # AMENDMENT 2 s3: records only, ring arms
RING_DR = 0.025
INPUTS = HARNESS_ROOT / "results/research/w1_ring_inputs"
TRACE_A025 = "results/research/w1_fring_origin_trace/A-0.025.json"
TRACE_A025_SHA256 = "10fdcb52ccd7d249c8b6ba051f474abffb4cee554180e7172474a6067a42f8f7"
WIDE = metric_balance.WIDE
X_TERMS, AB_TERMS = a6run.X_TERMS, a6run.AB_TERMS
# Dry-load hold points (DESIGN r1 s5 hold 1, AMENDMENT 1 s3)
F_RESIDUAL_HOLD = 1e-15            # cells 0..n-2; cell n-1 reported apart
MUST_FAIL_ABOVE = 3e-12            # each must-fail under F at t = 0


# ---------------------------------------------------------------- the kernel: the stepping check's, plus the flag

class Kernel(sc.RepairKernel):
    """The stepping check's repair kernel. mode "c" is the alpha = 1 flag (G4' r3 s4): no lapse solve, alpha exactly
    1 in every cell at every solve point (setup included). The second value, kdot, is not used by the step (the
    kernel takes [0] at every call site) and is returned as nan; no probe runs in this mode. Any other mode is the
    stepping check's kernel, unchanged: the flag is off."""

    def _solve_lapse(self, grid, geometry, scalars, matter, **kwargs):
        if self.mode != "c":
            return super()._solve_lapse(grid, geometry, scalars, matter, **kwargs)
        if kwargs:
            raise RuntimeError("the alpha = 1 arms carry no electromagnetic projection")
        self.solves += 1
        return np.ones(grid.n, dtype=np.float64), math.nan


def build(field, dr, vac, kernel):
    """W1's build (research/w1_lapse_confirm/arms.py build) at this dr: the ring from native_static.npz key
    dr{dr:g}, not interpolated. w1arms.build reads its module's DR, so it is set here, once per process."""
    w1arms.DR = dr
    state = w1arms.build(field, vac, kernel)
    if state.grid.n != round(60/dr):
        raise RuntimeError("grid size does not match dr")
    return state


# ---------------------------------------------------------------- identity

def harness_files(research_shas):
    """sha256 of every research file imported, every file of the three packages, and both input folders."""
    files = dict(research_shas)
    for pkg in (Path(w1arms.__file__).parent, Path(sc.__file__).parent, Path(__file__).parent):
        for p in sorted(pkg.glob("*")):
            if p.suffix in (".py", ".json"):
                files[p.relative_to(HARNESS_ROOT).as_posix()] = identity.sha(p)
    for folder in (INPUTS, sc.INPUTS):
        for p in sorted(folder.glob("*")):
            files[p.relative_to(HARNESS_ROOT).as_posix()] = identity.sha(p)
    return dict(sorted(files.items()))


def input_problems():
    """The ring's stored inputs (scorer check 4 and the baseline): sha256 against INPUTS/SHA256SUMS."""
    sums = dict(reversed(line.split()) for line in (INPUTS / "SHA256SUMS").read_text().splitlines())
    return [f"{n}: sha256 does not match SHA256SUMS" for n, h in sums.items() if identity.sha(INPUTS / n) != h]


def t0_checks(field, dr, state, vac, report):
    """W1's t = 0 checks A, B and C at this field and dr. Check C compares row 0 with #591's trace at the same dr
    (A-0.025.json for the ring, pinned here since W1 pinned only the dr 0.05 traces; B-0.05.json for the G4' arms)."""
    g = state.geometry
    report["inputs_B"] = identity.input_identity(HARNESS_ROOT, origin_trace.DIGEST)
    trace_file = HARNESS_ROOT / f"results/research/w1_fring_origin_trace/{field}-{dr:g}.json"
    trace_ok = True
    if field == "A" and dr == RING_DR:
        got = identity.sha(trace_file)
        report["trace_A_0.025_sha256"] = {"sha256": got, "expected": TRACE_A025_SHA256}
        trace_ok = got == TRACE_A025_SHA256
    row0 = origin_trace.snapshot(state.grid, g, state.scalars, state.matter, vac)["cells"]
    trace0 = json.loads(trace_file.read_text())["rows"][0]
    report["t0_vs_591_trace_C"] = identity.t0_check(row0, trace0)
    report["R5_t0_cells_0_13"] = identity.r5(g)
    closure, research = identity.import_closure("new", HARNESS_ROOT, HARNESS_ROOT)
    report["import_closure_A"] = closure
    report["harness_sha256"] = harness_files(research)
    report["ring_input_problems"] = input_problems()
    return (report["inputs_B"]["pass"] and trace_ok and report["t0_vs_591_trace_C"]["pass"] and closure["pass"]
            and not report["ring_input_problems"] and state.t == 0.0)


def state_sha256(state):
    """One sha256 over every state array (geometry, scalars, matter) and the clock, in a fixed order."""
    h = hashlib.sha256()
    for name, v in sorted(sc._state_snapshot(state).items()):
        a = np.ascontiguousarray(v)
        h.update(name.encode() + str(a.dtype).encode() + str(a.shape).encode() + a.tobytes())
    return h.hexdigest()


def full_hm(state, vac):
    """Production H and M in every cell: origin_trace.snapshot's two lines, unchanged."""
    grid, g = state.grid, state.geometry
    stress = assemble_total_stress_energy(grid, g, state.scalars, state.matter)
    raw = vac.constraints(grid, g)
    return raw["hamiltonian"] - 16*np.pi*stress.rho, raw["momentum"] - 8*np.pi*stress.j


# ---------------------------------------------------------------- dry load at dr 0.025 (zero time steps)

def dry_state_ring(label, state, vac, solvers, registry):
    """DESIGN r1 s5 hold 1 on the ring's t = 0 state: F residual <= 1e-15 over cells 0..n-2 (cell n-1 apart); both
    must-fails above 3e-12 under F; as coded and U reported. Changes nothing in the state (checked)."""
    grid, g, sc_, mt = state.grid, state.geometry, state.scalars, state.matter
    n = grid.n
    before = sc._state_snapshot(state)
    rec, holds = {"t": state.t, "n": n}, []
    alpha_c, kdot = cmc_gauge.solve_cmc_lapse(grid, g, sc_, mt)
    res_c = sc._residual(grid, g, sc_, mt, vac, alpha_c, kdot)
    rec["as_coded"] = {"kdot": float(kdot), "max_abs_K_t_minus_kdot_cells_0_to_n-2": float(np.max(np.abs(res_c[:-1]))),
                       "argmax": int(np.argmax(np.abs(res_c[:-1]))), "cell_n-1": float(res_c[n - 1])}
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
                     "alpha_band_after_this_solve": registry.band}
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
    """Zero time steps. The ring's t = 0 state at dr 0.025 with the hold-1 readings, the G4' t = 0 state at dr 0.05
    (t = 0 checks only), the alpha = 1 flag's t = 0 state, the host record and the manifest."""
    problems, report = preflight()
    _, vac, _ = ad.vendor_modules()
    state = build("A", RING_DR, vac, Kernel(vac))     # as coded: builds the t = 0 ring exactly as W1's A arms do
    ok = t0_checks("A", RING_DR, state, vac, report)
    solvers = {"u": repair.load_solver(HARNESS_ROOT)}
    solvers.update({mf: repair.load_solver(HARNESS_ROOT, mf) for mf in repair.MUST_FAIL_LINES})
    report["u_solve_source_sha256"] = solvers["u"][1]
    report["must_fail_source_sha256"] = {mf: solvers[mf][1] for mf in repair.MUST_FAIL_LINES}
    registry = Registry(feed=True)
    originals = repair.install(registry, sc.grid_classes())
    registry.active = False
    try:
        report["ring_t0"] = dry_state_ring(f"ring t = 0, dr {RING_DR:g}", state, vac, solvers, registry)
    finally:
        repair.uninstall(originals)
    report["feeding_dry_load"] = registry.summary()
    holds = list(report["ring_t0"]["holds"])
    if registry.holds:
        holds.append(f"feeding: {dict(registry.holds)}")
    not_ab = report["feeding_dry_load"]["unmatched_alpha_like_elsewhere_not_a_or_b"]
    if not_ab:
        holds.append(f"feeding: unmatched alpha-like input that is not a or b: {not_ab}")
    # The G4' arms' t = 0 state (dr 0.05, no ring): W1's checks A, B and C; and the flag's t = 0 state.
    b_rep = {}
    b_state = build("B", 0.05, vac, Kernel(vac, mode="f", solver=solvers["u"][0]))
    b_ok = t0_checks("B", 0.05, b_state, vac, b_rep)
    c_state = build("B", 0.05, vac, Kernel(vac, mode="c"))
    c_alpha_one = bool(np.all(c_state.geometry.alpha == 1.0))
    same = {k: v.tobytes() == sc._state_snapshot(c_state)[k].tobytes()
            for k, v in sc._state_snapshot(b_state).items() if k != "geometry.alpha"}
    report["g4p_t0"] = {"t0_checks_pass": bool(b_ok), "t0_vs_591_trace_C": b_rep["t0_vs_591_trace_C"]["pass"],
                        "control_alpha_exactly_one": c_alpha_one,
                        "control_state_equal_but_alpha": all(same.values()),
                        "control_arrays_differing": sorted(k for k, v in same.items() if not v)}
    if not b_ok:
        holds.append("G4' t = 0 checks (A, B, C at dr 0.05) not clean")
    if not c_alpha_one or not all(same.values()):
        holds.append(f"alpha = 1 flag: t = 0 state not as planned {report['g4p_t0']}")
    report["holds"] = holds
    report["refuse_to_start_problems"] = problems
    report["t0_checks_pass"] = bool(ok)
    report["clean"] = bool(ok and not problems and not holds)
    (out / "dryload.json").write_text(json.dumps(report, indent=1) + "\n")
    manifest = {"harness_commit": report["trees"]["harness_commit"], "harness_sha256": report["harness_sha256"],
                "profile": report["profile"], "u_solve_source_sha256": report["u_solve_source_sha256"],
                "dry_load_file": identity.sha(out / "dryload.json"), "problems": problems + holds +
                ([] if ok else ["t = 0 checks (A, B, C) at dr 0.025 not clean"]), "clean": report["clean"]}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print("ring dry load", "CLEAN" if report["clean"] else "NOT CLEAN", problems + holds, flush=True)
    return report["clean"]


# ---------------------------------------------------------------- stepping

def step_arm(arm, out, manifest_path, phase):
    """Takes time steps. Refuses to start on any change since the dry load. phase p10 (10 steps) or full."""
    manifest = json.loads(manifest_path.read_text())
    problems, pre = preflight()
    return run_arm(arm, out, phase, pre, problems, manifest=manifest, manifest_path=manifest_path)


def run_arm(arm, out, phase, pre, problems, manifest=None, manifest_path=None, steps_override=None):
    """The arm loop. step_arm is the only caller in a run; tests call it with steps_override and their own pre."""
    field, dr, mode, divisor, end_full, span, stride, dense_stride = ARMS[arm]
    dt = 0.03*dr/divisor
    end = {"p10": 10*dt, "full": end_full}[phase]
    steps = round(end/dt) if steps_override is None else steps_override
    if phase == "full" and steps != span:
        raise SystemExit("unexpected span")
    name = f"{arm}-{phase}"
    save_steps = {round(t/dt): t for t in SAVES[field] if round(t/dt) <= steps}
    last_cell_steps = {round(t/dt) for t in LAST_CELL_SAVES[field] if round(t/dt) <= steps}
    if not last_cell_steps <= set(save_steps):
        raise RuntimeError("a last-cell save is not a save")
    record_steps = set(range(0, steps + 1, stride)) | set(save_steps)
    if any(s % stride for s in save_steps):
        raise RuntimeError("a save falls between recorded steps")
    dense_steps = set(range(0, steps + 1, dense_stride)) | {steps}

    _, vac, _ = ad.vendor_modules()
    n = round(60/dr)
    native = NativeSphericalCellGrid(n, 60.)
    x_tot = {k: np.zeros(n, dtype=WIDE) for k in X_TERMS}
    ab_tot = {k: np.zeros((2, n), dtype=WIDE) for k in AB_TERMS}
    stages, carry = {}, {"previous": None, "initial": None, "count": 0}
    per_step, dense, saves, walls = [], [], {}, []
    probe = {"max": 0.0, "solves": 0}
    last_solve = {}   # AMENDMENT 2 s3: the newest solve of a save step (records only)

    solver, src_sha = (None, None) if mode == "c" else repair.load_solver(HARNESS_ROOT)
    if manifest is not None and src_sha is not None and src_sha != manifest["u_solve_source_sha256"]:
        problems.append("u-solve source differs from the dry load's")
    registry = Registry(feed=True) if mode == "f" else None
    originals = repair.install(registry, sc.grid_classes()) if registry is not None else []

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
        """AMENDMENT 2 s3: keeps kdot and K_t of each solve of the step (the newest overwrites), and runs the
        dense probe as well when the step is a dense step. Reads only, like the dense probe."""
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
        record = {"arm": arm, "repair": mode, "alpha_one_flag": mode == "c", "rows": "new", "ring": field == "A",
                  "dr": dr, "n": n, "phase": phase, "lambda": .03/divisor, "dt": dt, "steps": steps, "end": end,
                  "record_stride": stride, "dense_stride": dense_stride, "preflight": pre,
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
                          "K_600": float(g.K[FAR_CELL]),
                          "stage_max_abs_K_t_minus_kdot": probe["max"] if probe["solves"] else None,
                          "lapse_solves_probed": probe["solves"]})
        dense_next = (i + 1) in dense_steps and mode != "c"
        if (i + 1) in last_cell_steps and mode != "c":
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
        H_full, M_full = full_hm(state, vac)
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
                           "K_centre": np.asarray(g.K)[:DENSE_CELLS].tolist(), "K_600": float(g.K[FAR_CELL]),
                           "R5_cells_0_13": identity.r5(g),
                           "r": np.asarray(state.grid.centers, float).tolist(),
                           "H_full": H_full.tolist(), "M_full": M_full.tolist()}
        if i in last_cell_steps:
            if not last_solve or not np.array_equal(last_solve["alpha"], g.alpha):
                raise RuntimeError("last-cell record: the step's newest solve is not the accepted state's lapse")
            saves[f"{t:g}"]["amendment_2"] = {
                "alpha_full": np.asarray(g.alpha, float).tolist(), "kdot": last_solve["kdot"],
                "K_t_last_cell": last_solve["K_t_last"], "K_t_minus_kdot_last_cell": last_solve["K_t_minus_kdot_last"],
                "last_cell": int(state.grid.n - 1), "r_last_cell": float(state.grid.centers[-1]),
                "records_only": True}
        a6run.save_state(out / f"{name}-t{t:g}.npz", state, vac, {
            "endpoint": endpoint, "initial": carry["initial"],
            **{f"X_{k}": v for k, v in x_tot.items()}, **{f"DT_{k}": v for k, v in ab_tot.items()}})
        write_record()

    kernel = Kernel(vac, stage, mode=mode, solver=solver, registry=registry)
    kernel.lapse_probe = lapse_probe if mode != "c" else None   # the setup solve belongs to dense row 0
    state = build(field, dr, vac, kernel)
    report = {}
    ok = t0_checks(field, dr, state, vac, report)
    research_now = report["harness_sha256"]
    if manifest is not None:
        problems += identity.manifest_problems(manifest, pre["profile"], pre["trees"], research_now)
    if not ok:
        problems.append("t = 0 checks (A, B, C) not clean")
    if mode == "c" and not np.all(state.geometry.alpha == 1.0):
        problems.append("alpha = 1 flag: setup alpha is not exactly 1")
    pre["t0_checks"] = report
    if problems:
        repair.uninstall(originals)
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
        if mode == "c" and not np.all(state.geometry.alpha == 1.0):
            raise RuntimeError("alpha = 1 flag: alpha left 1")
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
    repair.uninstall(originals)
    void = not (pre["end_of_arm"]["profile_unchanged"] and pre["end_of_arm"]["harness_unchanged"] and closure["pass"])
    print(name, "done", steps, "VOID" if void else "complete", per_step[-1]["H"][0], flush=True)
    if void:
        raise SystemExit(f"{name}: identity changed during the arm; the arm is void")
