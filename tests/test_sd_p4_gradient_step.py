"""Independent analytic landmarks and evaluated Hamiltonian force checks."""
from dataclasses import replace
from fractions import Fraction as Q
from math import exp, log, sqrt, ulp
from pathlib import Path
import subprocess
import sys
import unittest

from engine.sd_p4_gradient_step import FrozenGradientStepper, Seed, StepRefused
from engine.sd_p4_zero_step import Stream, _mass, radial_force

ROOT = Path(__file__).resolve().parents[1]
RAMP = ((-1, 1), (0, 1), (Q(4, 5), Q(7, 5)), (3, Q(7, 5)))


def local_hamiltonian(species, p, u, du):
    m2, dm2 = (2*u, 2*du) if species == "D" else (1+3*u, 3*du)
    h = sqrt(m2 + p*p)
    return m2, p/h, -dm2/(2*h)


def ode(species, t, n):
    """RK4 on independently evaluated local H. Sum force stages separately."""
    def rhs(x, p):
        u = 1 + min(max(x, 0), .8) / 2
        du = .5 if 0 <= x < .8 else 0
        return local_hamiltonian(species, p, u, du)[1:]

    h = t/n
    x, p, impulse = 0.0, 1.0, 0.0
    for _ in range(n):
        x1, f1 = rhs(x, p)
        x2, f2 = rhs(x+h*x1/2, p+h*f1/2)
        x3, f3 = rhs(x+h*x2/2, p+h*f2/2)
        x4, f4 = rhs(x+h*x3, p+h*f3)
        x, p = x+h*(x1+2*x2+2*x3+x4)/6, p+h*(f1+2*f2+2*f3+f4)/6
        impulse += h*f1/6 + h*f2/3 + h*f3/3 + h*f4/6
    return x, p, impulse


def ramp(dt=Q(31, 5), mirror=False):
    profile = tuple((-x, u) for x, u in reversed(RAMP)) if mirror else RAMP
    return FrozenGradientStepper(
        profile, (Seed("D1", "D", 0, -1 if mirror else 1),
                  Seed("S1", "free_S", 0, -1 if mirror else 1)), dt=dt, enabled=True)


def dyadic():
    x_knot = Q(1, 2) / Q(sqrt(3.0))
    return FrozenGradientStepper(((-1, 1), (x_knot, 1), (2, 2)),
                                 (Seed("D1", "D", 0, 1),), dt=Q(1, 2), enabled=True)


class GradientTests(unittest.TestCase):
    def assertImpulseClosure(self, initial, state):
        launches = {p.packet_id: p.p for p in initial.packets}
        rows = [*state.packets, *(e for batch in state.history for e in batch)]
        for r in rows:
            with self.subTest(packet=r.packet_id, kind=getattr(r, "kind", "endpoint")):
                p0 = launches[r.packet_id]
                limit = 32 * ulp(max(1.0, abs(r.p), abs(p0), abs(r.force_impulse)))
                self.assertLessEqual(abs((r.p-p0) - r.force_impulse), limit)

    def test_native_mass_and_force_binding(self):
        beta = 0.7
        h = Q(1, 16)
        for species, native in (("D", "d"), ("free_S", "free_s")):
            for u_exact, slope in ((Q(3, 4), Q(1, 4)), (Q(7, 5), Q(-2, 5))):
                for p in (-0.8, 0.6):
                    with self.subTest(species=species, u=u_exact, slope=slope, p=p):
                        phi = -log(float(u_exact))/(2*beta)
                        u = exp(-2*beta*phi)
                        dr_phi = -float(slope)/(2*beta*u)
                        m, _ = _mass(native, u, beta)
                        native_force = radial_force(
                            Stream(1, "pin", native, 1.0, p, 0.0),
                            G=1.0, H=1.0, alpha=1.0, u=u, beta=beta,
                            dr_alpha=0.0, dr_shift=0.0, dr_G=0.0, dr_H=0.0, dr_phi=dr_phi,
                        ).total
                        m2, _, force = local_hamiltonian(species, p, float(u_exact), float(slope))
                        m_limit = 32 * ulp(max(1.0, m2))
                        f_limit = 32 * ulp(max(1.0, abs(force)))
                        self.assertLessEqual(abs(m2-m*m), m_limit)
                        self.assertLessEqual(abs(force-native_force), f_limit)
                        route = FrozenGradientStepper(
                            ((-1, u_exact-slope), (1, u_exact+slope)),
                            (Seed("pin", species, 0, p),), dt=h, enabled=True,
                        )
                        initial = route.initial()
                        advanced = route.step(initial)
                        q = advanced.packets[0]
                        self.assertEqual(advanced.history, ((),))
                        self.assertLessEqual(abs(q.energy*q.energy-p*p-m*m), m_limit)
                        self.assertLessEqual(abs(q.force_impulse/float(h)-native_force), f_limit)
                        self.assertImpulseClosure(initial, advanced)

    def test_ramp_has_distinct_d_and_free_s_outcomes(self):
        model = ramp()
        initial = model.initial()
        after = model.step(initial)
        self.assertImpulseClosure(initial, after)
        d, s = after.packets
        events = after.history[0]
        self.assertEqual([(e.packet_id, e.kind) for e in events],
                         [("D1", "knot"), ("S1", "turn"), ("S1", "knot")])
        enter, turn, back = events
        self.assertEqual((enter.x, turn.x, back.x), (Q(4, 5), Q(2, 3), 0))
        self.assertAlmostEqual(enter.p, 1/sqrt(5), places=14)
        self.assertEqual((turn.p, back.p), (0.0, -1.0))
        self.assertAlmostEqual(float(enter.time), 2*sqrt(3)*(1-1/sqrt(5)), places=14)
        self.assertAlmostEqual(float(turn.time), 4*sqrt(5)/3, places=14)
        self.assertAlmostEqual(float(back.time), 8*sqrt(5)/3, places=14)
        self.assertGreater(d.x, enter.x)
        self.assertLess(s.x, back.x)
        self.assertEqual((d.energy, s.energy), (sqrt(3), sqrt(5)))
        self.assertEqual(d.force_impulse, enter.force_impulse)
        self.assertEqual(s.force_impulse, back.force_impulse)

    def test_independent_hamiltonian_ode_and_force_quadrature(self):
        for horizon in (1.0, 6.2):
            model = ramp(Q(str(horizon)))
            initial = model.initial()
            advanced = model.step(initial)
            self.assertImpulseClosure(initial, advanced)
            for p in advanced.packets:
                with self.subTest(species=p.species, horizon=horizon):
                    coarse = ode(p.species, horizon, 8192)
                    fine = ode(p.species, horizon, 32768)
                    want = (p.x, p.p, p.force_impulse)
                    for observed, previous, value in zip(fine, coarse, want, strict=True):
                        if horizon == 1.0:  # Smooth interior, before the first event.
                            self.assertLess(abs(observed-float(value)), 2e-11)
                        else:  # A fixed RK4 reference samples a discontinuous gradient.
                            self.assertLess(abs(observed-float(value)), 2e-4)
                            self.assertLess(abs(observed-previous), 5e-4)
                    u = 1 + min(max(float(p.x), 0), .8) / 2
                    h = sqrt(p.p**2 + (2*u if p.species == "D" else 1+3*u))
                    self.assertAlmostEqual(h, p.energy, places=14)

    def test_mirror_profile_keeps_energy_and_reverses_impulse(self):
        f, m = ramp(), ramp(mirror=True)
        f0, m0 = f.initial(), m.initial()
        a, b = f.step(f0), m.step(m0)
        self.assertImpulseClosure(f0, a)
        self.assertImpulseClosure(m0, b)
        for p, q in zip(a.packets, b.packets, strict=True):
            self.assertEqual((p.x, p.p, p.energy, p.force_impulse),
                             (-q.x, -q.p, q.energy, -q.force_impulse))
        for p, q in zip(a.history[0], b.history[0], strict=True):
            self.assertEqual((p.time, p.kind, p.x, p.p, p.force_impulse),
                             (q.time, q.kind, -q.x, -q.p, -q.force_impulse))

    def test_slope_reversal_and_zero_gradient(self):
        model = FrozenGradientStepper(
            ((-1, 1), (0, 1), (Q(2, 5), Q(6, 5)), (Q(4, 5), Q(11, 10)), (3, Q(11, 10))),
            (Seed("D1", "D", 0, 1),), dt=Q(5, 2), enabled=True)
        initial = model.initial()
        got = model.step(initial)
        self.assertImpulseClosure(initial, got)
        first, second = got.history[0]
        self.assertEqual((first.kind, second.kind, first.x, second.x),
                         ("knot", "knot", Q(2, 5), Q(4, 5)))
        self.assertAlmostEqual(first.p, sqrt(.6), places=14)
        self.assertAlmostEqual(second.p, sqrt(.8), places=14)
        self.assertLess(first.force_impulse, 0)
        self.assertGreater(second.force_impulse - first.force_impulse, 0)
        self.assertEqual(second.force_impulse, got.packets[0].force_impulse)
        flat = FrozenGradientStepper(((-1, 1), (1, 1)), (Seed("S", "free_S", 0, -1),),
                                     dt=1, enabled=True)
        flat_initial = flat.initial()
        after = flat.step(flat_initial)
        self.assertImpulseClosure(flat_initial, after)
        self.assertEqual(after.history, ((),))
        self.assertEqual((after.packets[0].p, after.packets[0].force_impulse), (-1, 0))
        self.assertAlmostEqual(float(after.packets[0].x), -1/sqrt(5), places=14)

    def test_partition_invariance(self):
        whole, split = ramp(), ramp(Q(31, 20))
        a0, b0 = whole.initial(), split.initial()
        a = whole.step(a0)
        self.assertImpulseClosure(a0, a)
        b = b0
        for _ in range(4):
            b = split.step(b)
            self.assertImpulseClosure(b0, b)
        self.assertEqual((a.time, a.packets), (b.time, b.packets))
        self.assertEqual(a.history[0], tuple(e for batch in b.history for e in batch))

    def test_exact_knot_endpoint_and_fresh_process_restart(self):
        model = dyadic()
        initial = model.initial()
        at = model.step(initial)
        self.assertImpulseClosure(initial, at)
        (crossing,) = at.history[0]
        self.assertEqual((crossing.time, crossing.p, crossing.segment), (Q(1, 2), 1, 1))
        self.assertEqual(at.packets[0].x, crossing.x)
        later = model.step(at)
        self.assertImpulseClosure(initial, later)
        self.assertEqual(later.history, (at.history[0], ()))
        with self.assertRaisesRegex(StepRefused, "requested step"):
            model.restore(model.encode(at), expected_step=2)
        with self.assertRaisesRegex(StepRefused, "expected_step"):
            model.restore(model.encode(at), expected_step=True)
        script = """
from fractions import Fraction as Q
from math import sqrt
import sys
from engine.sd_p4_gradient_step import FrozenGradientStepper, Seed
m = FrozenGradientStepper(((-1,1),(Q(1,2)/Q(sqrt(3.0)),1),(2,2)),
                          (Seed('D1','D',0,1),),dt=Q(1,2),enabled=True)
p = m.restore(sys.stdin.buffer.read(),expected_step=1)
sys.stdout.buffer.write(m.encode(m.step(p)))
"""
        result = subprocess.run([sys.executable, "-B", "-c", script], cwd=ROOT,
                                input=model.encode(at), capture_output=True, check=True)
        self.assertEqual(result.stdout, model.encode(later))

    def test_transaction_veto_and_corrupt_history_refusal(self):
        model = dyadic()
        initial = model.initial()
        raw = model.encode(initial)
        candidates = []
        def veto(stage):
            self.assertEqual(len(stage.history[-1]), 1)
            candidates.append(stage)
            return False
        with self.assertRaisesRegex(StepRefused, "late veto"):
            model.step(initial, veto=veto)
        self.assertEqual(model.encode(initial), raw)
        after = model.step(initial, veto=lambda _: None)
        self.assertImpulseClosure(initial, after)
        self.assertEqual(candidates, [after])
        broken = replace(model.step(after), history=((), ()))
        for action in (model.step, model.encode):
            with self.assertRaisesRegex(StepRefused, "full event history"):
                action(broken)

    def test_refuses_outer_touch_zero_speed_knot_and_invalid_inputs(self):
        for profile, seed, message in (
            (((-1, 1), (Q(1, 2)/Q(sqrt(3)), 1)), Seed("D", "D", 0, 1), "outer profile"),
            (((-1, 1), (0, 1), (1, Q(3, 2)), (2, Q(3, 2))), Seed("D", "D", 0, 1), "zero-speed"),
        ):
            h = Q(1, 2) if message == "outer profile" else 4
            model = FrozenGradientStepper(profile, (seed,), dt=h, enabled=True)
            accepted = model.initial()
            raw = model.encode(accepted)
            with self.assertRaisesRegex(StepRefused, message):
                model.step(accepted)
            self.assertEqual(model.encode(accepted), raw)
        with self.assertRaisesRegex(StepRefused, "zero-speed"):
            FrozenGradientStepper(RAMP, (Seed("D", "D", 0, 0),), dt=1, enabled=True)
        with self.assertRaisesRegex(StepRefused, "positive"):
            FrozenGradientStepper(((0, 1), (1, 0)), (), dt=1, enabled=True)
        with self.assertRaisesRegex(StepRefused, "increasing"):
            FrozenGradientStepper(((0, 1), (0, 1)), (), dt=1, enabled=True)
        with self.assertRaisesRegex(StepRefused, "species"):
            FrozenGradientStepper(RAMP, (Seed("S", "held_S", 0, 1),), dt=1, enabled=True)
        with self.assertRaisesRegex(StepRefused, "explicit opt-in"):
            FrozenGradientStepper(RAMP, (), dt=1)


if __name__ == "__main__":
    unittest.main()
