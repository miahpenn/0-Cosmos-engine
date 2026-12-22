"""F32: dust at the regular centre on the true shell measure (engine/dust_shell.py). Origin: Aster, Dec 8 2026."""
import hashlib
import json
import os
import subprocess
import sys
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pytest

import engine.lattice_wall as lw
import engine.production_kernel as pk
from engine import matter_rhs, run_production, scalar_system
from engine.cmc_gauge import _proper_volume_weights
from engine.dust_shell import dust_rhs, restart_dust_arrays, shell_factors
from engine.matter_rhs import species_rhs
from engine.matter_system import (
    BSSNMetricSlice, ConservedSpecies, MetricDerivativeSet, Species, _metric_arrays, _species_rhs_components,
    initialize_dust, initialize_radiation,
)


def flat(n, r_max=12.0, alpha=None):
    r = (np.arange(n) + 0.5) * (r_max / n)
    one, zero = np.ones(n), np.zeros(n)
    return BSSNMetricSlice(r, one, one, one, one if alpha is None else alpha(r), zero, zero, zero, zero, zero)


def derivatives(metric, dalpha=None):
    zero = np.zeros(len(metric.r))
    radial = {"alpha": zero, "beta": zero, "rr": zero, "thth": 2.0 * metric.r}
    if dalpha is not None:
        radial["alpha"] = dalpha(metric.r)
    return MetricDerivativeSet({k: zero for k in radial}, radial)


def rates(rhs, n, H):
    """Rates over their exact values for uniform dust with v = H r (slow: W = 1 up to H^2 r^2)."""
    metric = flat(n)
    out = rhs(metric, derivatives(metric), initialize_dust(_metric_arrays(metric), np.ones(n), H * metric.r),
              Species.BARYON)
    return out.rest / (-3.0 * H * metric.r**2), out.momentum_r / (-4.0 * H * H * metric.r**3)


@pytest.mark.parametrize("n", (24, 96, 384))
@pytest.mark.parametrize("H", (-1e-4, 1e-4))
def test_uniform_flow_has_the_exact_rate_in_every_inner_cell(n, H):
    rest, momentum = rates(dust_rhs, n, H)
    assert np.max(np.abs(rest[:-2] - 1.0)) < 5e-6
    assert np.max(np.abs(momentum[:-2] - 1.0)) < 5e-6


@pytest.mark.parametrize("n", (24, 96, 384))
def test_the_midpoint_measure_fails_it_by_the_same_factor_at_every_resolution(n):
    assert rates(species_rhs, n, -1e-4)[0][:3] == pytest.approx([4 / 3, 28 / 27, 76 / 75], abs=1e-6)
    assert rates(species_rhs, n, 1e-4)[0][0] == pytest.approx(2 / 3, abs=1e-6)


def test_the_two_corrections_are_separately_attributable():
    """Uniform infall, cell 0: the shell factor alone leaves 1 (its face speed comes from cell 1); uniform outflow
    leaves cell 0's own first-face slope, so the factor alone gives 1/2 and only both give 1."""
    r = flat(48).r
    mass = shell_factors(r)[0]
    for H, factor_only in ((-1e-4, 1.0), (1e-4, 0.5)):
        assert (rates(species_rhs, 48, H)[0] / mass)[0] == pytest.approx(factor_only, abs=1e-6)
        assert rates(dust_rhs, 48, H)[0][0] == pytest.approx(1.0, abs=1e-6)


def pile_up(rhs, n, t_end=2.1):
    """Aster's toy: uniform dust from rest in a fixed smooth lapse; cell 0 over an even fit through cells 1-5."""
    metric = flat(n, 1.0, lambda r: 1.0 + 5e-5 * r * r)
    md = derivatives(metric, lambda r: 1e-4 * r)
    y = initialize_dust(_metric_arrays(metric), np.ones(n))
    names, dt = ("rest", "energy_t", "momentum_r"), 0.05
    add = lambda s, k, h: ConservedSpecies(*(getattr(s, q) + h * getattr(k, q) for q in names))  # noqa: E731
    for _ in range(round(t_end / dt)):
        y = add(y, rhs(metric, md, add(y, rhs(metric, md, y, Species.BARYON), dt / 2), Species.BARYON), dt)
    rho = y.rest / metric.r**2
    fit = np.polynomial.Polynomial.fit(metric.r[1:6] ** 2, rho[1:6], 1)
    return rho[0] / fit(metric.r[0] ** 2) - 1.0, rho[0] - 1.0


def test_the_first_cell_pile_up_is_gone():
    sizes = []
    for n in (10, 20, 40):
        before, rise = pile_up(species_rhs, n)
        assert before > 0.15 * rise > 0.0
        assert abs(pile_up(dust_rhs, n)[0]) < 1e-3 * before
        sizes.append(before)
    assert np.ptp(sizes) < 1e-3 * sizes[0]          # the defect does not shrink with dr


def evolved(edge, steps=6, **attributes):
    """A pocket state with moving, non-uniform dust, live S, D and phi, on the real kernel path."""
    k = pk.V55ProductionKernel()
    for name, value in {"dust_measure": "shell", **attributes}.items():
        setattr(k, name, value)
    st = k.initialize(resolution=24, r_max=24.0, initial_structure="rescaled_pocket", pocket_x=0.3, outer_edge=edge)
    for _ in range(steps):
        st = k.step(st, 0.06 * float(st.grid.dr))
    return k, st


def use(kernel, state, measure):
    """Both sides at once, to compare the measures on one stage; a run never does this."""
    kernel.dust_measure = state.dust_measure = measure


@pytest.mark.parametrize("edge", (lw.OPEN_EDGE, lw.LATTICE_WALL))
def test_exchange_and_boundary_flux_balance_on_the_kernel_path(monkeypatch, edge):
    """Signed, cell by cell: what dark matter gives, the scalar takes, unchanged by the shell measure; and the exact
    shell mass changes only by the outer face flux and that exchange."""
    k, st = evolved(edge)
    captured = {}
    original = pk.dust_rhs

    def record(metric, md, state, species, **kw):
        captured[species] = (metric, md, state, kw)
        return original(metric, md, state, species, **kw)

    monkeypatch.setattr(pk, "dust_rhs", record)
    scalar, matter, _ = k._rhs(st)
    use(k, st, "midpoint")
    scalar_before, matter_before, _ = k._rhs(st)
    np.testing.assert_array_equal(scalar.Pi, scalar_before.Pi)
    metric, md, state, kw = captured[Species.DARK_MATTER]
    r, dr = metric.r, metric.r[1] - metric.r[0]
    q_e, q_s, q_rest = _species_rhs_components(metric, md, state, Species.DARK_MATTER,
                                               **{k_: v for k_, v in kw.items() if k_ not in ("wall_faces", "exchange")})[3:]
    assert np.max(np.abs(q_e)) > 0 and np.max(np.abs(q_s)) > 0
    off = {**kw, "beta_dm": np.zeros_like(kw["beta_dm"])}
    with_exchange, without = (original(metric, md, state, Species.DARK_MATTER, **a) for a in (kw, off))
    for name, q in (("rest", q_rest), ("energy_t", q_e), ("momentum_r", q_s)):
        got = getattr(with_exchange, name) - getattr(without, name)
        scale = np.max(np.abs(getattr(with_exchange, name))) + np.max(np.abs(q))
        np.testing.assert_allclose(got, q, rtol=0, atol=8 * np.finfo(float).eps * scale)
    # The scalar's side of the same exchange: alpha beta rho in Pi_t, densitized, against the dust energy it costs.
    f = st.scalars
    rho = pk.dm_density(metric, st.matter)
    beta = scalar_system.dark_matter_coupling(f.phi, pk.BETA_DM)
    pull = (scalar_system.scalar_rhs_arrays(st.grid if edge == lw.OPEN_EDGE else lw.bind(st.grid, st.geometry),
                                            st.geometry, f, beta_dm=beta, rho_dm=rho).Pi
            - scalar_system.scalar_rhs_arrays(st.grid if edge == lw.OPEN_EDGE else lw.bind(st.grid, st.geometry),
                                              st.geometry, f, beta_dm=np.zeros_like(beta), rho_dm=rho).Pi)
    sqrt_gamma = np.array([m.sqrt_gamma for m in _metric_arrays(metric)])
    gained = sqrt_gamma * f.Pi * pull
    np.testing.assert_allclose(q_e + gained, 0.0, atol=1e-10 * np.max(np.abs(q_e)))

    # Momentum: the scalar's -phi' alpha beta rho. Recovered dust energy at fixed metric (Aster, Finch):
    # (D q_rest + S q_S / gamma_rr) / hypot(D, S / sqrt(gamma_rr)) is the positive Eulerian energy posting q_E.
    dphi = np.asarray(kw["dphi_r"])
    np.testing.assert_allclose(q_s * f.Pi, -q_e * dphi, atol=1e-10 * np.max(np.abs(q_e * dphi)))
    A = np.array([m.gamma_rr for m in _metric_arrays(metric)])
    D, S = np.asarray(state.rest), np.asarray(state.momentum_r)
    recovered = (D * q_rest + S * q_s / A) / np.hypot(D, S / np.sqrt(A))
    np.testing.assert_allclose(recovered, q_e, atol=1e-12 * np.max(np.abs(q_e)))

    flux = _species_rhs_components(metric, md, state, Species.DARK_MATTER,
                                   **{k_: v for k_, v in kw.items() if k_ not in ("wall_faces", "exchange")})[0]
    if "wall_faces" in kw:
        kw["wall_faces"](metric, state, Species.DARK_MATTER, flux)
    shells = dr * shell_factors(r)[0]
    np.testing.assert_allclose(r * r * shells, np.diff(np.append(0.0, r + dr / 2) ** 3) / 3.0, rtol=1e-13)
    residual = np.sum(with_exchange.rest * shells) + flux[-1, 0] - np.sum(q_rest * shells)
    assert abs(residual) < 1e-13 * np.sum(np.abs(with_exchange.rest) * shells)


@pytest.mark.parametrize("edge", (lw.OPEN_EDGE, lw.LATTICE_WALL))
def test_the_switch_replays_the_earlier_measure_and_radiation_never_changes(monkeypatch, edge):
    k, st = evolved(edge, dust_measure="midpoint")
    monkeypatch.setattr(pk, "dust_rhs", lambda *a, **kw: pytest.fail("the switch is off"))
    k._rhs(st)
    monkeypatch.undo()
    _, before, _ = k._rhs(st)
    use(k, st, "shell")
    _, after, _ = k._rhs(st)
    for name in ("rest", "energy_t", "momentum_r"):
        np.testing.assert_array_equal(getattr(before["radiation"], name), getattr(after["radiation"], name))
        assert not np.array_equal(getattr(before["baryons"], name), getattr(after["baryons"], name))


def test_radiation_is_refused():
    metric = flat(24)
    state = initialize_radiation(_metric_arrays(metric), np.ones(24))
    with pytest.raises(ValueError, match="pressure"):
        dust_rhs(metric, derivatives(metric), state, Species.RADIATION)


def test_the_charged_carrier_keeps_the_measure_its_gauss_shells_close_on(monkeypatch):
    seen = []
    for name in ("dust_rhs", "species_rhs"):
        original = getattr(pk, name)
        monkeypatch.setattr(pk, name, lambda *a, _f=original, _n=name, **kw: seen.append((_n, a[3])) or _f(*a, **kw))
    kernel = pk.V55ProductionKernel()
    kernel.dust_measure = "shell"
    state = kernel.initialize(resolution=16, r_max=8.0, outer_edge="open_edge", initial_structure="none",
                              radial_maxwell_charge_to_mass=0.0, charged_dust_density=np.full(16, 1e-6))
    kernel._rhs(state)
    assert seen == [("dust_rhs", Species.DARK_MATTER), ("dust_rhs", Species.BARYON),
                    ("species_rhs", Species.RADIATION), ("species_rhs", Species.BARYON)]


def test_the_default_run_never_uses_it_and_its_checkpoint_does_not_change(monkeypatch, tmp_path):
    monkeypatch.setattr(pk, "dust_rhs", lambda *a, **kw: pytest.fail("not opted in"))
    k = pk.V55ProductionKernel()
    st = k.initialize(resolution=16, r_max=8.0)
    st = k.step(st, 0.06 * float(st.grid.dr))
    assert k.dust_measure == st.dust_measure == "midpoint" and "dust_measure" not in st.history[-1]
    k.checkpoint(st, tmp_path / "old.npz")
    with np.load(tmp_path / "old.npz") as z:
        assert "dust_measure" not in z.files and not any(name.endswith("_shell") for name in z.files)
        got = restart_dust_arrays(z, "midpoint")
        np.testing.assert_array_equal(got["dm_rest"], st.matter.dark_matter.rest)
        with pytest.raises(ValueError, match="mismatch"):
            restart_dust_arrays(z, "shell")


@pytest.mark.parametrize("edge", (lw.OPEN_EDGE, lw.LATTICE_WALL))
def test_the_measure_is_bound_to_the_run_its_ledger_and_its_checkpoint(tmp_path, edge):
    k, st = evolved(edge, steps=2)
    assert st.dust_measure == st.history[-1]["dust_measure"] == "shell"
    old = pk.V55ProductionKernel()
    with pytest.raises(ValueError, match="mismatch"):
        old.step(st, 0.06 * float(st.grid.dr))
    k.checkpoint(st, tmp_path / "new.npz")
    with np.load(tmp_path / "new.npz") as z:
        assert str(z["dust_measure"]) == "shell" and "dm_rest" not in z.files  # an unaware reader fails here
        with pytest.raises(ValueError, match="mismatch"):
            restart_dust_arrays(z, "midpoint")
        saved = restart_dust_arrays(z, "shell")
        with pytest.raises(ValueError, match="do not match"):
            restart_dust_arrays({**{n: z[n] for n in z.files}, "dm_rest": saved["dm_rest"]}, "shell")
        with pytest.raises(ValueError, match="unknown"):
            restart_dust_arrays({**{n: z[n] for n in z.files}, "dust_measure": np.asarray("cells")}, "shell")
    # Restart in memory from the saved dust, on the same measure: the next step is the same step, bit for bit.
    lanes = {lane: ConservedSpecies(*(saved[f"{short}_{part}"] for part in ("rest", "energy_t", "momentum_r")))
             for lane, short in (("dark_matter", "dm"), ("baryons", "baryon"))}
    again = replace(st, matter=replace(st.matter, **lanes))
    one, two = (k.step(x, 0.06 * float(st.grid.dr)) for x in (st, again))
    np.testing.assert_array_equal(one.matter.baryons.rest, two.matter.baryons.rest)
    np.testing.assert_array_equal(one.geometry.X, two.geometry.X)
    # A state rebuilt without its measure is the earlier one, and the shell kernel refuses it.
    with pytest.raises(ValueError, match="mismatch"):
        k.step(replace(st, dust_measure="midpoint"), 0.06 * float(st.grid.dr))
    with pytest.raises(ValueError, match="unknown"):
        k.step(replace(st, dust_measure=True), 0.06 * float(st.grid.dr))


@pytest.mark.parametrize("still", (False, True))
@pytest.mark.parametrize("edge", (lw.OPEN_EDGE, lw.LATTICE_WALL))
def test_signed_cut_balances_of_the_dust_and_of_its_exchange(monkeypatch, edge, still):
    """Every cut from the centre outwards, in each channel's own weight (cell averages of r^2 for rest and energy, of
    r^3 for momentum): what the dust gains is the cut flux plus its sources, and what the scalar gives. ``still`` sets
    Pi = 0, where only the momentum exchange is left and it must be compared directly (Aster)."""
    k, st = evolved(edge)
    if still:
        st.scalars.Pi[:] = 0.0
    seen, original, inner = {}, pk.dust_rhs, matter_rhs._species_rhs_components

    def components(*a, **kw):
        out = inner(*a, **kw)
        seen[a[3]] = out
        return out

    monkeypatch.setattr(pk, "dust_rhs", lambda *a, **kw: seen.setdefault("args", (a, kw)) and None or original(*a, **kw))
    monkeypatch.setattr(matter_rhs, "_species_rhs_components", components)
    consumed, matter, _ = k._rhs(st)
    (metric, _, _, _), kw = seen["args"]
    face, source_e, source_s, q_e, q_s, q_rest = seen[Species.DARK_MATTER]  # face is the consumed array: edited in place
    r, dr = metric.r, metric.r[1] - metric.r[0]
    mass, momentum = (dr * w for w in shell_factors(r))
    got = matter["dark_matter"]
    np.testing.assert_array_equal(face[0], np.zeros_like(face[0]))
    for rate, weight, j, source in ((got.rest, mass, 0, q_rest), (got.energy_t, mass, 1, source_e + q_e),
                                    (got.momentum_r, momentum, 2, source_s + q_s)):
        cut = np.cumsum(weight * rate) + face[1:, j] - np.cumsum(weight * source)
        assert np.max(np.abs(cut)) < 1e-13 * (np.sum(np.abs(weight * rate)) + np.max(np.abs(face[:, j])))

    grid = st.grid if edge == lw.OPEN_EDGE else lw.bind(st.grid, st.geometry)
    f, rho = st.scalars, pk.dm_density(metric, st.matter)
    beta = scalar_system.dark_matter_coupling(f.phi, pk.BETA_DM)
    reference = scalar_system.scalar_rhs_arrays(grid, st.geometry, f, beta_dm=beta, rho_dm=rho).Pi
    np.testing.assert_array_equal(consumed.Pi, reference)
    pull = (consumed.Pi
            - scalar_system.scalar_rhs_arrays(grid, st.geometry, f, beta_dm=np.zeros_like(beta), rho_dm=rho).Pi)
    sqrt_gamma = np.array([m.sqrt_gamma for m in _metric_arrays(metric)])
    assert np.max(np.abs(q_s)) > 0 and (np.max(np.abs(q_e)) == 0) == still
    np.testing.assert_allclose(q_s, sqrt_gamma * kw["dphi_r"] * pull, atol=1e-10 * np.max(np.abs(q_s)))
    for q, scalar_side, weight in ((q_e, sqrt_gamma * f.Pi * pull, mass),
                                   (q_s, -sqrt_gamma * kw["dphi_r"] * pull, momentum)):
        np.testing.assert_allclose(q + scalar_side, 0., rtol=0, atol=1e-10 * np.max(np.abs(q)))
        total = np.cumsum(weight * (q + scalar_side))
        assert np.max(np.abs(total)) <= 1e-10 * np.sum(np.abs(weight * q))
        # With the scalar weighed by dr instead, every signed cut stays inside the module's stated bound.
        own = np.cumsum(weight * q + dr * scalar_side)
        assert np.max(np.abs(own)) <= (1 + 1e-9) * np.sum((weight - dr) * np.abs(q))


_RESTART = '''
import json, sys, numpy as np
from pathlib import Path
import engine.production_kernel as pk
from engine.cmc_gauge import _proper_volume_weights
from engine.handoff import CycleEvent, HandoffPoint
from engine.dust_shell import restart_dust_arrays
from engine.matter_system import ConservedSpecies
from engine.radial_maxwell import RadialMaxwellState
from engine.scalar_system import ScalarFields
from engine.v55_matter import V55MatterState
from tests.test_dust_shell import RUNS, digest, ledger_digest
path, case, wanted, control = sys.argv[1:]
kernel = pk.V55ProductionKernel()
kernel.dust_measure = wanted
grid = kernel.initialize(**RUNS[case]).grid  # the grid only; every evolved array comes from the file
_, vacuum, _ = pk.adapter.vendor_modules()
with np.load(path) as z:
    dust = restart_dust_arrays(z, wanted)
    np.testing.assert_array_equal(z["r"], grid.centers)
    lane = lambda name, get: ConservedSpecies(*(get(f"{name}_{p}").copy() for p in ("rest", "energy_t", "momentum_r")))
    charged = "charged_dust_rest" in z.files
    state = pk.ProductionState(
        grid=grid,
        geometry=vacuum.VacuumState(**{k: z[k].copy() for k in ("a", "b", "X", "alpha", "beta", "Aa", "K", "Lambda", "B")}),
        scalars=ScalarFields(*(z[k].copy() for k in ("S", "PS", "D", "PD", "phi", "Pi"))),
        matter=V55MatterState(dark_matter=lane("dm", dust.__getitem__), baryons=lane("baryon", dust.__getitem__),
                              radiation=lane("radiation", z.__getitem__),
                              charged_dust=lane("charged_dust", z.__getitem__) if charged else None),
        electromagnetic=RadialMaxwellState(float(z["em_charge_to_rest_mass"]), z["em_enclosed_charge_faces"].copy())
        if charged else None,
        t=float(z["t"]), tau=float(z["tau"]), e_folds=float(z["e_folds"]), dust_measure=wanted)
record = json.loads((Path(path).parent / "ledgers.json").read_text())  # the standard run receipt
state.history = record["history"]
state.handoffs = [HandoffPoint(**row) for row in record["handoffs"]]
state.cycle.events = [CycleEvent(**row) for row in record["cycle_events"]]
state.ln_proper_volume_initial = record["volume_reference"]["ln_proper_volume_initial"]
if control == "zeroed exchange":  # both owners to zero: the net exchange is unchanged
    for row in state.history:
        for stage in ("start", "predictor", "step"):
            for name in ("energy", "momentum"):
                row["dust_exchange"][stage][name].update(dust=0.0, scalar=0.0)
elif control == "current volume":
    state.ln_proper_volume_initial = float(np.log(_proper_volume_weights(grid, state.geometry)[1]))
after = kernel.step(state, 0.06 * float(grid.dr))
print(digest(after), ledger_digest(after))
'''
_POCKET = dict(resolution=24, r_max=24.0, initial_structure="rescaled_pocket", pocket_x=0.3)
RUNS = {
    "open": dict(_POCKET, outer_edge=lw.OPEN_EDGE),
    "wall": dict(_POCKET, outer_edge=lw.LATTICE_WALL),
    "charged": dict(resolution=16, r_max=8.0, outer_edge="open_edge", initial_structure="none",
                    radial_maxwell_charge_to_mass=1e-3, charged_dust_density=np.full(16, 1e-6)),
}


def digest(state):
    """Every evolved array and clock of a state."""
    parts = [state.geometry, state.scalars, state.matter.dark_matter, state.matter.baryons, state.matter.radiation,
             state.matter.charged_dust, state.electromagnetic]
    h = hashlib.sha256(repr((state.t, state.tau, state.e_folds)).encode())
    for part in parts:
        for name, value in sorted(vars(part).items()) if part is not None else ():
            h.update(name.encode() + np.asarray(value).tobytes())
    return h.hexdigest()


def ledger_digest(state):
    """History rows, handoffs, cycle events and the volume reference, as the run receipt writes them."""
    record = [state.history, [asdict(x) for x in state.handoffs], [asdict(x) for x in state.cycle.events],
              state.ln_proper_volume_initial]
    return hashlib.sha256(json.dumps(run_production._json_safe(record), sort_keys=True).encode()).hexdigest()


def write_receipt(state, folder):
    result = run_production.ResolutionResult(24, "completed", state.t, state.tau, 3, 0, 0, 0, 0, 0, 0, None, None, {})
    run_production._write_ledgers(state, folder, result)


@pytest.mark.parametrize("case", sorted(RUNS))
@pytest.mark.parametrize("measure", ("shell", "midpoint"))
def test_a_fresh_process_restart_gives_the_uninterrupted_next_step(tmp_path, case, measure):
    k = pk.V55ProductionKernel()
    k.dust_measure = measure
    st = k.initialize(**RUNS[case])
    dt = 0.06 * float(st.grid.dr)
    for _ in range(3):
        st = k.step(st, dt)
    k.checkpoint(st, tmp_path / "c.npz")
    write_receipt(st, tmp_path)
    root = str(Path(__file__).resolve().parents[1])

    def restart(wanted, control="none"):
        return subprocess.run([sys.executable, "-c", _RESTART, str(tmp_path / "c.npz"), case, wanted, control],
                              cwd=root, env={**os.environ, "PYTHONPATH": root}, capture_output=True, text=True)

    run = restart(measure)
    assert run.returncode == 0, run.stderr[-2000:]
    volume_now = float(np.log(_proper_volume_weights(st.grid, st.geometry)[1]))
    after = k.step(st, dt)
    arrays, ledger = digest(after), ledger_digest(after)
    assert run.stdout.split() == [arrays, ledger]
    # Controls: the arrays still match, and only the ledger shows what was lost.
    if measure == "shell" and case != "charged":
        assert all(abs(row["dust_exchange"]["step"][name][side]) > 0 for row in st.history
                   for name in ("energy", "momentum") for side in ("dust", "scalar"))
        lost = restart(measure, "zeroed exchange").stdout.split()
        assert lost[0] == arrays and lost[1] != ledger
    if case != "charged":
        assert volume_now != st.ln_proper_volume_initial
        lost = restart(measure, "current volume").stdout.split()
        assert lost[0] == arrays and lost[1] != ledger
    refused = restart("midpoint" if measure == "shell" else "shell")
    assert refused.returncode != 0 and "dust measure mismatch" in refused.stderr


@pytest.mark.parametrize("edge", (lw.OPEN_EDGE, lw.LATTICE_WALL))
def test_every_stage_books_the_paired_exchange_into_the_run_ledger(tmp_path, edge):
    k, st = evolved(edge, steps=3)
    for row in st.history:
        booked = row["dust_exchange"]
        assert booked["dt"] == 0.06 * float(st.grid.dr)
        for stage in ("start", "predictor"):
            for name in ("energy", "momentum"):
                b = booked[stage][name]
                assert b["size"] > 0 and b["residual"] <= b["allowed"] < 1e-9 * b["size"]
                assert abs(b["dust"] + b["scalar"]) <= b["allowed"] and abs(b["dust"]) <= b["size"]
                assert 0 < b["dr_weight_bound"] < b["size"] / 3
                assert abs(b["worst_cut_signed"]) == b["residual"] and 1 <= b["worst_cut"] <= 24
        for name in ("energy", "momentum"):
            for key in ("dust", "scalar", "size", "dr_weight_bound"):
                assert booked["step"][name][key] == 0.5 * booked["dt"] * (
                    booked["start"][name][key] + booked["predictor"][name][key])
    # The row is the paired booking of the stage the kernel evaluated, on that stage's own arrays.
    k._rhs(st)
    metric = pk.metric_slice_from_q(st.grid if edge == lw.OPEN_EDGE else lw.bind(st.grid, st.geometry), st.geometry)
    captured = {}
    beta = scalar_system.dark_matter_coupling(st.scalars.phi, pk.BETA_DM)
    grid = st.grid if edge == lw.OPEN_EDGE else lw.bind(st.grid, st.geometry)
    md = pk.geometry_metric_derivatives(metric, lambda v, parity: grid.cell_derivative_fourth(v, parity=parity))
    dust_rhs(metric, md, st.matter.dark_matter, Species.DARK_MATTER,
             dphi_t=scalar_system.scalar_rhs_arrays(grid, st.geometry, st.scalars).phi,
             dphi_r=grid.cell_derivative_fourth(st.scalars.phi, parity=1), beta_dm=beta, exchange=captured)
    dr = metric.r[1] - metric.r[0]
    for name, q, w in zip(("energy", "momentum"), captured["dust"], shell_factors(metric.r)):
        assert k._dust_exchange[name]["dust"] == pytest.approx(float(np.sum(dr * w * q)), rel=1e-12)
    write_receipt(st, tmp_path)
    saved = json.loads((tmp_path / "ledgers.json").read_text())["history"]
    assert [row["dust_exchange"] for row in saved] == [row["dust_exchange"] for row in st.history]


@pytest.mark.parametrize("edge", (lw.OPEN_EDGE, lw.LATTICE_WALL))
@pytest.mark.parametrize("side", ("energy", "momentum", "scalar"))
def test_a_stage_whose_exchange_does_not_cancel_is_refused(monkeypatch, edge, side):
    """One part in a million on either side, or on the scalar's coupling alone, stops the step."""
    k, st = evolved(edge, steps=1)
    if side == "scalar":
        original = pk.scalar_rhs_arrays
        monkeypatch.setattr(pk, "scalar_rhs_arrays", lambda *a, **kw: original(
            *a, **({**kw, "beta_dm": kw["beta_dm"] * (1 + 1e-6)} if "beta_dm" in kw else kw)))
    else:
        inner, j = matter_rhs._species_rhs_components, {"energy": 3, "momentum": 4}[side]

        def shifted(*a, **kw):
            out = list(inner(*a, **kw))
            if a[3] is Species.DARK_MATTER:
                out[j] = out[j] * (1 + 1e-6)
            return tuple(out)

        monkeypatch.setattr(matter_rhs, "_species_rhs_components", shifted)
    with pytest.raises(FloatingPointError, match="exchange does not cancel"):
        k.step(st, 0.06 * float(st.grid.dr))


def test_the_default_run_books_nothing(monkeypatch):
    monkeypatch.setattr(pk, "book_exchange", lambda *a: pytest.fail("not opted in"))
    k = pk.V55ProductionKernel()
    st = k.initialize(**RUNS["open"])
    st = k.step(st, 0.06 * float(st.grid.dr))
    assert k._dust_exchange is None and "dust_exchange" not in st.history[-1]


@pytest.mark.parametrize("late", (None, "predictor stage", "step entry"))
def test_a_refusal_on_a_cycle_crossing_leaves_the_input_untouched(monkeypatch, late):
    """A shell crossing is committed only by accepting the returned candidate."""
    k, st = evolved(lw.OPEN_EDGE, steps=2)
    signs = iter((1.0, -1.0, -1.0, -1.0))
    monkeypatch.setattr(pk, "effective_hubble", lambda *a: next(signs))
    calls, book = [], pk.book_exchange

    def second_fails(*a):
        calls.append(1)
        if len(calls) == 2:
            raise FloatingPointError("late refusal")
        return book(*a)

    def entry_fails(*a):
        raise FloatingPointError("late refusal")

    if late == "predictor stage":
        monkeypatch.setattr(pk, "book_exchange", second_fails)
    elif late == "step entry":
        monkeypatch.setattr(pk, "step_exchange", entry_fails)
    before = digest(st), ledger_digest(st)
    if late is None:
        candidate = k.step(st, 0.06 * float(st.grid.dr))
        assert candidate.cycle is not st.cycle
        assert [e.kind for e in candidate.cycle.events] == ["turnaround"]
        assert (digest(st), ledger_digest(st)) == before and st.cycle.events == []
        # Exercise the outer campaign refusal after the observer has appended.
        run_production._assert_finite_payload(candidate.history[-1], "clean")
        candidate.history[-1]["dust_exchange"]["start"]["energy"]["allowed"] = float("inf")
        with pytest.raises(FloatingPointError):
            run_production._assert_finite_payload(candidate.history[-1], "discarded")
        assert (digest(st), ledger_digest(st)) == before and st.cycle.events == []
        return
    with pytest.raises(FloatingPointError, match="late refusal"):
        k.step(st, 0.06 * float(st.grid.dr))
    assert (digest(st), ledger_digest(st)) == before and st.cycle.events == []


def test_nonfinite_shell_scale_cannot_disable_the_cut_check():
    r = np.arange(4, dtype=float) + 0.5
    q = np.ones(4)
    with pytest.raises(FloatingPointError, match="nonfinite shell exchange input"):
        pk.book_exchange(r, (q, q), (-q, -q), (np.full_like(q, np.inf), q))


def test_nonfinite_stage_metadata_is_refused_before_observe():
    q = np.ones(4)
    row = pk.book_exchange(np.arange(4, dtype=float) + 0.5, (q, q), (-q, -q), (q, q))
    row["momentum"]["allowed"] = float("inf")
    with pytest.raises(FloatingPointError, match="nonfinite shell stage"):
        pk.step_exchange(0.01, row, row)


@pytest.mark.parametrize("side", (0, 1))
def test_finite_imbalanced_channel_refuses_overflowing_scale_sum(side):
    r = np.arange(4, dtype=float) + 0.5
    q = np.ones(4)
    partners = [-q, -q]
    partners[side] = -0.5 * q  # finite nonzero signed residual
    scales = [q, q]
    # Each weighted term is finite even with first-cell momentum factor two.
    # Four terms exceed float64 range in the reduction, on either channel.
    scales[side] = np.full_like(q, np.finfo(float).max / 3)
    with np.errstate(over="ignore"):
        with pytest.raises(FloatingPointError, match="overflow|nonfinite shell scale sum"):
            pk.book_exchange(r, (q, q), partners, scales)
