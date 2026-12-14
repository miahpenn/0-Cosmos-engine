"""Candidate controls from the Dec 14 P3 r2 handoff; no campaign tests.

Run only when numerical checks are authorized. The segmented comparison
resets DOP853 on both arms. It is not a bitwise comparison against an
uninterrupted adaptive solve. No archived scripts are executed.
"""
from dataclasses import replace
from itertools import product
from math import exp, fsum, isfinite, log, nextafter, sqrt
from pathlib import Path
from unittest.mock import patch
import json
import os
import struct
import subprocess
import sys
import unittest

import numpy as np
from scipy.integrate import DOP853

from engine import cosmos, sd_populations as sd


SPEC = sd.SolverSpec(rtol=1e-11, atol=1e-18, max_step=.125)
J0 = 90.42731203321492
A3_ROWS = tuple(product((.5, 1., 2.), (-1, 0, 1), (-.3, "phi_today", .6), (-1, 1)))
ATOL, RTOL = 1e-18, 1e-10


def _active():
    return sd.Adapter(enabled=True, solver=SPEC)


def _today(adapter, fraction):
    p = adapter.params
    y = cosmos.state_vector(cosmos.construct_present_day(p), p)
    return adapter.initialize(y, held_share=fraction, J=J0 if fraction else None)


def _project(adapter, state, stage):
    # Independent projection of the cold free-S/D population moments. The
    # contribution to each slot contains the derivative of the moving g.
    a, H, phi, pi, b, r, z = state.background
    u = exp(-2*adapter.params.beta_D*phi)
    g = 3*u/(1+3*u)
    g_dot = -2*adapter.params.beta_D*g*(1-g)*pi
    sectors = dict(stage.sectors)
    s, d = sectors["free_s"], sectors["cold_d"]
    s_dot = -3*H*s.rho-pi*s.charge
    d_dot = -3*H*d.rho-pi*d.charge
    ap, Hp, phip, pip, bp, rp, zp = stage.rhs
    y = (a, H, phi, pi, d.rho+g*s.rho, b, r, z, (1-g)*s.rho)
    rhs = (ap, Hp, phip, pip, d_dot+g*s_dot+g_dot*s.rho, bp, rp, zp,
           (1-g)*s_dot-g_dot*s.rho)
    return y, rhs


def _stop_record(exc, phase, time, rhs_index, accepted_bytes):
    # An attempted stage is not a measured exit time or evidence of release.
    return dict(kind="held_table_coverage", phase=phase, stage=exc.stage,
                J=exc.J, u=exc.u, bounds=exc.bounds, bin_index=exc.bin_index,
                attempted_time=exc.time if exc.time is not None else time,
                rhs_index=rhs_index, accepted=accepted_bytes)


def _segment(adapter, checkpoint, end, sample_times):
    """Public DOP853 with an external transaction for each accepted step."""
    accepted, accepted_bytes = None, None
    calls, samples = 0, {}
    initial = checkpoint.state
    phase, attempted = "start", checkpoint.time
    sample_times = tuple(sorted(sample_times))

    def counted_rhs(t, y):
        nonlocal calls
        calls += 1
        return rhs(t, y)

    try:
        accepted_bytes = adapter.encode(checkpoint)
        accepted = checkpoint
        rhs = adapter.rhs(initial)
        phase = "constructor"
        solver = DOP853(counted_rhs, checkpoint.time, initial.background, end,
                        **adapter.solver.options())
        while solver.status == "running":
            phase, attempted = "step", accepted.time
            message = solver.step()
            if solver.status == "failed":
                raise AssertionError(f"DOP853 failed: {message}")
            phase, attempted = "endpoint", float(solver.t)
            state = replace(initial, background=tuple(solver.y))
            nxt = adapter.checkpoint(solver.t, accepted.steps+1, state)
            next_bytes = adapter.encode(nxt)
            lower, upper = accepted.time, nxt.time
            staged, dense = {}, None
            for t in sample_times:
                if not lower <= t <= upper or t in samples:
                    continue
                if t == upper:
                    bg = nxt.state.background
                elif t == lower:
                    bg = accepted.state.background
                else:
                    if dense is None:
                        phase, attempted = "dense_output", t
                        # DOP853 may call the RHS again here to form the interpolant.
                        dense = solver.dense_output()
                    bg = tuple(dense(t))
                phase, attempted = "report", t
                x = replace(initial, background=bg)
                g = adapter.evaluate(x, stage="report", time=t)
                staged[t] = (*x.background, g.rho, g.pressure)
            # Publish neither the endpoint nor any partial rows until every
            # evaluation associated with this candidate has succeeded.
            accepted, accepted_bytes = nxt, next_bytes
            samples.update(staged)
    except sd.CoverageStop as exc:
        return accepted, samples, _stop_record(exc, phase, attempted, calls, accepted_bytes)
    return accepted, samples, None


def _resume():
    adapter = _active()
    accepted = adapter.decode(sys.stdin.buffer.read())
    final, samples, stop = _segment(adapter, accepted, 1., (.5, .75, 1.))
    if stop is not None:
        raise AssertionError(stop)
    if set(samples) != {.5, .75, 1.}:
        raise AssertionError("missing fresh-process restart stations")
    print(json.dumps(dict(restored=adapter.encode(accepted).decode(),
                          final=adapter.encode(final).decode(), samples=samples),
                     sort_keys=True, allow_nan=False))


class PopulationAdapterTest(unittest.TestCase):
    def close(self, got, expected, atol=ATOL, rtol=RTOL):
        self.assertTrue(isfinite(got) and isfinite(expected), (got, expected))
        self.assertLessEqual(abs(got-expected), atol+rtol*abs(expected), (got, expected))

    def near(self, got, expected):
        for x, y in zip(got, expected, strict=True):
            self.close(x, y)

    def test_A3_all_54_ordered_cases_never_read_held_law(self):
        active, off = _active(), sd.Adapter()
        p = active.params
        _, H, f, pi, m, b, r, z, s = cosmos.state_vector(cosmos.construct_present_day(p), p)
        cases = 0
        with patch.object(sd, "family", side_effect=AssertionError("zero held queried law")) as law:
            for a, h, phi, sign in A3_ROWS:
                phi = f if phi == "phi_today" else phi
                with self.subTest(a=a, h=h, phi=phi, sign=sign):
                    frac = cosmos.coupled_fraction(phi, p)
                    y = (a, h*H, phi, sign*pi, frac*(m+s), b, r, z, (1-frac)*(m+s))
                    expected = cosmos.cosmos_rhs(y, p)
                    off_bytes = np.asarray(off.evaluate(y), dtype="<f8").tobytes()
                    self.assertEqual(off_bytes, np.asarray(expected, dtype="<f8").tobytes())
                    state = active.initialize(y, held_share=0)
                    stage = active.evaluate(state)
                    _, projected = _project(active, state, stage)
                    self.near((*projected, stage.rho, stage.pressure),
                              (*expected, *cosmos.cosmos_rho_p(y, p)))
                    cases += 1
            law.assert_not_called()
        self.assertEqual(cases, 54)

    def test_family_matches_pinned_oracle_and_edges(self):
        # Import direction is deliberately tests -> research, never engine -> research.
        from research.sd_track_a_join1.table import family as reference

        old = product(np.linspace(83.65972790457793, 98.72138411759661, 41),
                      np.linspace(.98, 1.02, 81))
        join = product(np.linspace(90.38, 90.43, 41), np.linspace(1.02, 1.03, 81))
        for points in (old, join):
            for j, u in points:
                j, u = float(j), float(u)
                self.assertEqual(struct.pack("<4d", *sd.family(j, u)),
                                 struct.pack("<4d", *reference(j, u)))
        legacy_only = nextafter(90.43, float("inf"))
        self.assertEqual(sd.family(legacy_only, 1.02), reference(legacy_only, 1.02))
        for j, u in ((legacy_only, nextafter(1.02, 2.)), (nextafter(90.38, 0.), 1.025),
                     (90.405, nextafter(1.03, 2.)), (90.405, nextafter(.98, 0.))):
            with self.subTest(j=j, u=u), self.assertRaises(sd.CoverageStop):
                sd.family(j, u)
        with self.assertRaises(sd.CoverageStop) as got:
            sd.family(91., nextafter(1.03, 2.))
        self.assertEqual({axis for axis, _, _ in got.exception.bounds}, {"J", "u"})
        for j in (True, np.bool_(True), complex(90., 0.), float("nan"), np.array(90.4)):
            with self.subTest(j=j), self.assertRaises(sd.PopulationError) as got:
                sd.family(j, 1.)
            self.assertNotIsInstance(got.exception, sd.CoverageStop)

    def test_active_medium_and_restore_refusals(self):
        a = _active()
        c = a.checkpoint(0., 0, _today(a, .5))
        raw = a.encode(c)
        self.assertEqual(a.encode(a.decode(raw)), raw)
        with self.assertRaises(sd.PopulationError):
            sd.Adapter().evaluate(c)
        with self.assertRaises(sd.PopulationError):
            sd.Adapter().decode(raw)
        for phi in (-10000., 10000.):
            no_held = _today(a, 0.)
            x = replace(no_held, background=(*no_held.background[:2], phi, *no_held.background[3:]))
            with self.assertRaises(sd.PopulationError) as got:
                a.evaluate(x)
            self.assertNotIsInstance(got.exception, sd.CoverageStop)
        for corrupt in (b"{}", raw.replace(b'"steps":0', b'"steps":0,"steps":0')):
            with self.assertRaises(sd.PopulationError):
                a.decode(corrupt)
        wrong_solver = replace(a, solver=replace(SPEC, max_step=.25))
        wrong_params = replace(a, params=replace(a.params, V0=a.params.V0*1.01))
        for wrong in (wrong_solver, wrong_params):
            with self.assertRaisesRegex(sd.PopulationError, "binding mismatch"):
                wrong.decode(raw)
        for binding in ([], {"mode": "legacy"},
                        json.loads(raw)["body"]["binding"] | {"family_data_sha256": "0"*64}):
            body = json.loads(raw)["body"]
            body["binding"] = binding
            altered = sd._canonical(dict(body=body, sha256=sd._digest(body)))
            with self.subTest(binding=binding), self.assertRaisesRegex(sd.PopulationError, "binding mismatch"):
                a.decode(altered)
        for field, bad in (("steps", True), ("background", [False]*7), ("held", [[1., 99.]])):
            body = json.loads(raw)["body"]
            body[field] = bad
            altered = sd._canonical(dict(body=body, sha256=sd._digest(body)))
            with self.subTest(field=field), self.assertRaises(sd.PopulationError) as got:
                a.decode(altered)
            if field == "held":
                self.assertIsInstance(got.exception, sd.CoverageStop)
                self.assertEqual(got.exception.stage, "restore")

    def test_checkpoint_encoder_rejects_different_solver_settings(self):
        original = _active()
        wrong = replace(original, solver=replace(SPEC, max_step=.25))
        c = original.checkpoint(0., 0, _today(original, .5))
        raw = original.encode(c)
        self.assertEqual(replace(original).encode(c), raw)
        # The same state is valid under either solver. That does not allow
        # encode to relabel an accepted checkpoint from the first solver.
        wrong.evaluate(c.state)
        with self.assertRaisesRegex(sd.PopulationError, "encoder binding mismatch"):
            wrong.encode(c)
        self.assertIs(type(c.binding), bytes)
        self.assertEqual(original.encode(c), raw)
        explicit = wrong.checkpoint(c.time, 0, c.state)
        self.assertNotEqual(explicit.binding, c.binding)
        self.assertEqual(wrong.decode(wrong.encode(explicit)), explicit)
        with self.assertRaisesRegex(sd.PopulationError, "encoder binding mismatch"):
            original.encode(explicit)

    def test_checkpoint_encoder_rejects_different_cosmos_params(self):
        original = _active()
        c = original.checkpoint(0., 0, _today(original, .5))
        raw = original.encode(c)
        wrong = replace(original, params=replace(original.params, V0=original.params.V0*1.01))
        wrong.evaluate(c.state)
        with self.assertRaisesRegex(sd.PopulationError, "encoder binding mismatch"):
            wrong.encode(c)
        self.assertEqual(original.decode(raw), c)
        self.assertEqual(original.encode(c), raw)

    def test_initial_energy_and_independent_signed_ownership(self):
        a = _active()
        y = cosmos.state_vector(cosmos.construct_present_day(a.params), a.params)
        expected_rho, expected_p = cosmos.cosmos_rho_p(y, a.params)
        zero = a.evaluate(_today(a, 0))
        for fraction in (.5, 1.):
            state = _today(a, fraction)
            stage = a.evaluate(state)
            self.near((stage.rho, stage.pressure), (expected_rho, expected_p))
            self.assertNotEqual(stage.scalar_credit, zero.scalar_credit)
        state = replace(_today(a, .5), hot_d=(sd.Cohort(.02, .8), sd.Cohort(.01, .9)))
        a0, _, phi, pi, *_ = state.background
        beta = a.params.beta_D
        st = a.evaluate(state)

        def finite_charge(rows, energy):
            h = 1e-5
            return -(fsum(c.weight*energy(c, phi+h) for c in rows)
                     -fsum(c.weight*energy(c, phi-h) for c in rows))/(2*h*a0**3)

        def energy_d(c, f):
            return sqrt(2*exp(-2*beta*f)+(c.q/a0)**2)

        def energy_s(c, f):
            return sqrt(1+3*exp(-2*beta*f))

        from research.sd_track_a_join1.table import family as oracle
        expected = {
            "held": finite_charge(state.held, lambda h, f: oracle(h.J, exp(-2*beta*f))[0]),
            "free_s": finite_charge(state.free_s, energy_s),
            "cold_d": finite_charge(state.cold_d, energy_d),
            "hot_d": finite_charge(state.hot_d, energy_d),
        }
        got_work = dict(st.medium_work) | {"scalar_credit": st.scalar_credit}
        work = {name: -pi*charge for name, charge in expected.items()}
        work["scalar_credit"] = pi*fsum(expected.values())

        def check_legs(got):
            for key, expected_value in work.items():
                self.close(got[key], expected_value, atol=1e-16, rtol=1e-6)

        check_legs(got_work)
        for name in work:
            for replacement in (0., -got_work[name], 2*got_work[name]):
                with self.assertRaises(AssertionError):
                    check_legs(got_work | {name: replacement})
        with self.assertRaises(AssertionError):
            check_legs({name: 2*value for name, value in got_work.items()})
        self.close(fsum(got_work.values()), 0.)

        split = lambda rows: tuple(replace(row, weight=row.weight/2) for row in rows for _ in range(2))
        variant = replace(state, **{name: split(getattr(state, name))
                                    for name in ("held", "free_s", "cold_d", "hot_d")})
        more = a.evaluate(variant)
        self.near((more.rho, more.pressure, more.scalar_credit),
                  (st.rho, st.pressure, st.scalar_credit))
        for (name, s0), (other, s1) in zip(st.sectors, more.sectors, strict=True):
            self.assertEqual(name, other)
            self.near((s0.rho, s0.pressure, s0.charge), (s1.rho, s1.pressure, s1.charge))
        self.near(tuple(dict(st.medium_work).values()), tuple(dict(more.medium_work).values()))

    def test_reversible_fixed_J_work_with_separate_seam_panels(self):
        j = 90.405
        nodes = (1.015, 1.02, 1.025, 1.03, 1.025, 1.02, 1.015)
        initial = sd.family(j, nodes[0])[0]
        total, scale = 0., 0.
        eps128 = 128*np.finfo(np.float64).eps
        for a, b in zip(nodes, nodes[1:]):
            mid, half = (a+b)/2, (b-a)/2
            left, right = sd.family(j, a)[0], sd.family(j, b)[0]
            weight = abs(left)+abs(right)
            work = half*fsum(sd.family(j, mid+sign*half/sqrt(3))[2] for sign in (-1, 1))
            self.close(work, right-left, atol=eps128*weight, rtol=0.)
            total, scale = total+work, scale+weight
            self.close(total, right-initial, atol=eps128*scale, rtol=0.)
        self.assertEqual(sd.family(j, nodes[-1])[0], initial)

    def test_DOP853_guard_retains_accepted_state_and_reports_axes(self):
        a = replace(_active(), solver=replace(SPEC, first_step=.125))
        x = _today(a, 1.)
        phi = log(1.03-.00002)/.08
        x = replace(x, background=(*x.background[:2], phi, .004, *x.background[4:]))
        c = a.checkpoint(0., 0, x)
        last, _, stop = _segment(a, c, 1., ())
        self.assertIsNotNone(stop)
        self.assertEqual((stop["phase"], stop["stage"]), ("step", "rhs_trial"))
        self.assertEqual((stop["J"], stop["bin_index"]), (J0, 0))
        self.assertGreater(stop["u"], 1.03)
        self.assertEqual(stop["accepted"], a.encode(last))
        self.assertEqual(a.decode(stop["accepted"]), last)
        self.assertGreaterEqual(last.time, c.time)
        self.assertGreater(stop["attempted_time"], last.time)
    def test_injected_refusals_are_transactional_at_each_caller_boundary(self):
        a = _active()
        c = a.checkpoint(0., 0, _today(a, 1.))
        raw = a.encode(c)
        y = c.state.background
        outside = (*y[:2], .5, *y[3:])
        expected = {
            "start": ("integrator_start", 0., 0),
            "constructor": ("rhs_trial", .0625, 1),
            "endpoint": ("endpoint", .125, 0),
            "dense_output": ("rhs_trial", .09375, 1),
            "report": ("report", .0625, 0),
        }

        def start_refusal(_self, _population):
            raise sd.CoverageStop(J0, 1.031, (("u", .98, 1.03),),
                                  stage="integrator_start", bin_index=0)

        for phase, (stage, time, calls) in expected.items():
            with self.subTest(phase=phase):
                class InjectedSolver:
                    def __init__(self, fun, t, active_y, bound, **options):
                        self.fun = fun
                        self.t, self.y, self.status = t, active_y, "running"
                        self.options = options
                        if phase == "constructor":
                            fun(.0625, outside)

                    def step(self):
                        self.t, self.status = .125, "finished"
                        if phase == "endpoint":
                            self.y = outside

                    def dense_output(self):
                        if phase == "dense_output":
                            self.fun(.09375, outside)
                        return lambda _t: outside

                with patch(f"{__name__}.DOP853", side_effect=InjectedSolver) as factory:
                    if phase == "start":
                        with patch.object(sd.Adapter, "rhs", start_refusal):
                            last, samples, stop = _segment(a, c, .125, (0., .0625, .125))
                        factory.assert_not_called()
                    else:
                        last, samples, stop = _segment(a, c, .125, (0., .0625, .125))
                        self.assertEqual(factory.call_args.kwargs, a.solver.options())
                self.assertEqual(last, c)
                self.assertEqual(samples, {})
                self.assertEqual((stop["phase"], stop["stage"]), (phase, stage))
                self.assertEqual((stop["attempted_time"], stop["rhs_index"]), (time, calls))
                self.assertEqual((stop["J"], stop["bin_index"]), (J0, 0))
                self.assertGreater(stop["u"], 1.03)
                self.assertEqual(stop["accepted"], raw)

    def test_DOP853_segmented_fresh_process_then_uninterrupted(self):
        a = _active()
        root = Path(__file__).resolve().parents[1]
        env = dict(os.environ, PYTHONPATH=str(root), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        for fraction in (0., .5, 1.):
            with self.subTest(fraction=fraction):
                initial = a.checkpoint(0., 0, _today(a, fraction))
                first, pre, stop = _segment(a, initial, .5, (0., .25, .5))
                self.assertIsNone(stop)
                final, post, stop = _segment(a, first, 1., (.5, .75, 1.))
                self.assertIsNone(stop)
                child = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--resume"],
                                       input=a.encode(first), capture_output=True, cwd=root,
                                       env=env, check=True, timeout=30)
                got = json.loads(child.stdout)
                self.assertEqual(got["restored"].encode(), a.encode(first))
                self.assertEqual(got["final"].encode(), a.encode(final))
                self.assertEqual(set(pre), {0., .25, .5})
                self.assertEqual(set(post), {.5, .75, 1.})
                self.assertEqual({float(k): tuple(v) for k, v in got["samples"].items()}, post)
                unbroken, uninterrupted, stop = _segment(a, initial, 1., (0., .25, .5, .75, 1.))
                self.assertIsNone(stop)
                self.assertEqual(set(uninterrupted), {0., .25, .5, .75, 1.})
                self.assertEqual(set(pre | post), set(uninterrupted))
                for t, row in (pre | post).items():
                    self.near(row, uninterrupted[t])
                self.assertEqual(replace(final.state, background=initial.state.background),
                                 initial.state)
                if fraction == 0:
                    start, _ = _project(a, initial.state, a.evaluate(initial.state))
                    legacy = DOP853(lambda t, y: cosmos.cosmos_rhs(y, a.params), 0., start, 1.,
                                    **a.solver.options())
                    pending = list(uninterrupted)
                    while legacy.status == "running":
                        lower = legacy.t
                        legacy.step()
                        self.assertNotEqual(legacy.status, "failed")
                        for t in pending[:]:
                            if lower <= t <= legacy.t:
                                y = legacy.y if t == legacy.t else legacy.dense_output()(t)
                                x = replace(initial.state, background=uninterrupted[t][:7])
                                projected, _ = _project(a, x, a.evaluate(x))
                                self.near(projected, y)
                                pending.remove(t)
                    self.assertEqual(pending, [])
                    self.near(unbroken.state.background, final.state.background)


if __name__ == "__main__":
    if sys.argv[1:] == ["--resume"]:
        _resume()
    else:
        unittest.main()
