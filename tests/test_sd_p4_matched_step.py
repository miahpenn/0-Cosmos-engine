"""Manufactured common-frame witnesses, not physical wall or geometry tests."""
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
import json
from math import fsum, hypot, sqrt
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

from engine.sd_p4_matched_step import FrozenMatchedStepper, Seed, StepRefused

P0 = 3 * sqrt(2) / 4
EPS = 5 * sqrt(2) / 4
V = Fraction(P0 / hypot(sqrt(2), P0))
H = Fraction(1, 2)
ROOT = Path(__file__).resolve().parents[1]


def pair(weight=2, *, dt=1):
    return FrozenMatchedStepper(
        (Seed("A1", -3 / 8, P0, weight), Seed("B1", 3 / 16, -P0, 1)),
        dt=dt, enabled=True,
    )


def endpoint():
    return FrozenMatchedStepper((Seed("A1", -H * V, P0, 1), Seed("B1", H * V, -P0, 1)),
                                dt=H, enabled=True)


def canonical(record):
    return json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def rehash(record):
    return canonical({"record": record, "sha256": sha256(canonical(record)).hexdigest()})


class MatchedTests(unittest.TestCase):
    def assertClose(self, a, b):
        self.assertAlmostEqual(float(a), float(b), places=14)

    def test_unequal_pair_and_two_local_charts(self):
        model = pair()
        before = model.initial()
        after = model.step(before)
        first, second = after.history[0]
        self.assertEqual([(e.packet_id, e.donor, e.receiver) for e in (first, second)],
                         [("B1", "B", "A"), ("A1", "A", "B")])
        self.assertClose(first.time, Fraction(5, 16))
        self.assertClose(second.time, Fraction(5, 8))
        a, b = after.packets
        self.assertEqual((a.owner, b.owner, a.p_x, b.p_x), ("B", "A", P0, -P0))
        self.assertClose(a.x, Fraction(9, 40))
        self.assertClose(b.x, Fraction(-33, 80))
        self.assertEqual((a.p_r, b.p_r), (-P0, -P0))
        for e in (first, second):
            self.assertEqual(e.debit, -e.credit)
        self.assertEqual(model.stock(before), model.stock(after))
        self.assertClose(model.stock(after).common_p, P0)
        self.assertClose(fsum(e.oriented.number for e in (first, second)), 1)
        self.assertClose(fsum(e.oriented.rest_mass for e in (first, second)), sqrt(2))
        self.assertClose(fsum(e.oriented.energy for e in (first, second)), EPS)
        self.assertClose(fsum(e.oriented.common_p for e in (first, second)), 3 * P0)
        for owner, sign in (("A", -1), ("B", 1)):
            self.assertClose(model.stock(after, owner).common_p
                             - model.stock(before, owner).common_p, sign * 3 * P0)
            self.assertClose(model.stock(after, owner, local=True).radial_p
                             - model.stock(before, owner, local=True).radial_p, -3 * P0)
            self.assertFalse(hasattr(model.stock(after, owner, local=True), "common_p"))
        with self.assertRaisesRegex(StepRefused, "one named owner"):
            model.stock(after, local=True)

    def test_equal_weight_two_passages_at_zero_number_and_energy_flux(self):
        model = pair(weight=1)
        before = model.initial()
        after = model.step(before)
        events = after.history[0]
        self.assertEqual([e.packet_id for e in events], ["B1", "A1"])
        self.assertEqual(fsum(e.oriented.number for e in events), 0)
        self.assertEqual(fsum(e.oriented.rest_mass for e in events), 0)
        self.assertEqual(fsum(e.oriented.energy for e in events), 0)
        self.assertClose(fsum(e.oriented.common_p for e in events), 2 * P0)
        self.assertEqual(model.stock(after), model.stock(before))

    def test_exact_endpoint_tie_and_fresh_process_restart(self):
        model = endpoint()
        at = model.step(model.initial())
        self.assertEqual([(e.time, e.packet_id, e.receiver) for e in at.history[0]],
                         [(H, "A1", "B"), (H, "B1", "A")])
        self.assertEqual([(p.x, p.owner) for p in at.packets], [(0, "B"), (0, "A")])
        second = model.step(at)
        self.assertEqual(second.history, (at.history[0], ()))
        self.assertEqual([p.x for p in second.packets], [H * V, -H * V])
        worker = """
import sys
from fractions import Fraction
from math import hypot, sqrt
from engine.sd_p4_matched_step import FrozenMatchedStepper, Seed
p=3*sqrt(2)/4
h=Fraction(1,2)
v=Fraction(p/hypot(sqrt(2),p))
m=FrozenMatchedStepper((Seed('B1',h*v,-p,1),Seed('A1',-h*v,p,1)),dt=h,enabled=True)
s=m.restore(sys.stdin.buffer.read(),expected_step=1)
sys.stdout.buffer.write(m.encode(m.step(s)))
"""
        actual = subprocess.run([sys.executable, "-B", "-c", worker], cwd=ROOT,
                                input=model.encode(at), capture_output=True, check=True)
        self.assertEqual(actual.stdout, model.encode(second))

    def test_veto_after_both_postings_rolls_back(self):
        model = pair()
        accepted = model.initial()
        raw = model.encode(accepted)
        staged = []

        def callback(result):
            def after_postings(candidate):
                staged.append(candidate)
                self.assertEqual(len(candidate.history[-1]), 2)
                for e in candidate.history[-1]:
                    self.assertEqual(e.credit, -e.debit)
                return result
            return after_postings

        for result in (False, True, 0):
            with self.subTest(result=result):
                with self.assertRaisesRegex(StepRefused, "late veto"):
                    model.step(accepted, veto=callback(result))
                self.assertEqual(raw, model.encode(accepted))
        success = model.step(accepted, veto=callback(None))
        self.assertEqual(staged, [success] * 4)
        self.assertEqual(success, model.step(accepted))

    def test_refuses_source_drift_after_successful_callback(self):
        model = pair()
        accepted = model.initial()
        raw = model.encode(accepted)
        import engine.sd_p4_matched_step as route
        original = route._source()
        staged = []
        digest = [original]

        def drift(candidate):
            staged.append(candidate)
            self.assertEqual(len(candidate.history[-1]), 2)
            digest[0] = "0" * 64
            return None

        with patch.object(route, "_source", side_effect=lambda: digest[0]):
            with self.assertRaisesRegex(StepRefused, "bound source changed"):
                model.step(accepted, veto=drift)
        self.assertEqual(raw, model.encode(accepted))
        self.assertEqual(staged, [model.step(accepted)])

    def test_restore_rejects_stale_checkpoint_and_bool_expected_step(self):
        model = endpoint()
        at = model.step(model.initial())
        raw = model.encode(at)
        self.assertEqual(model.restore(raw, expected_step=1), at)
        with self.assertRaisesRegex(StepRefused, "differs from expected_step"):
            model.restore(raw, expected_step=2)
        for wrong in (True, False, 1.0, None, -1):
            with self.subTest(wrong=wrong):
                with self.assertRaisesRegex(StepRefused, "nonnegative integer"):
                    model.restore(raw, expected_step=wrong)

    def test_erased_old_event_and_rehashed_false_owner_or_momentum(self):
        model = endpoint()
        at = model.step(model.initial())
        second = model.step(at)
        third = model.step(second)
        self.assertEqual(len(third.history), 3)
        self.assertEqual(third.history[-1], ())
        erased = replace(second, history=((), ()))
        for op in (model.step, model.encode):
            with self.assertRaisesRegex(StepRefused, "history"):
                op(erased)
        for corrupt in (
            lambda r: r["history"].__setitem__(0, []),
            lambda r: r["packets"][0].__setitem__("owner", "A"),
            lambda r: r["packets"][0].__setitem__("p_x", -P0),
            lambda r: r["packets"][1].__setitem__("packet_id", "A1"),
        ):
            record = json.loads(model.encode(second))["record"]
            corrupt(record)
            with self.assertRaisesRegex(StepRefused, "history"):
                model.restore(rehash(record), expected_step=2)
        other = FrozenMatchedStepper((Seed("A1", -H * V, P0, 1), Seed("B1", H * V, -P0, 1)),
                                     dt=Fraction(1, 4), enabled=True)
        with self.assertRaisesRegex(StepRefused, "identity"):
            other.restore(model.encode(at), expected_step=1)

    def test_unsupported_outer_face_refuses_entire_transaction(self):
        for sign in (-1, 1):
            model = FrozenMatchedStepper(
                (Seed("cross", -H * V, P0, 1), Seed("outer", sign * (1 - H * V), sign * P0, 1)),
                enabled=True, dt=H,
            )
            initial = model.initial()
            raw = model.encode(initial)
            seen = []
            with self.assertRaisesRegex(StepRefused, "exterior face"):
                model.step(initial, veto=seen.append)
            self.assertEqual(seen, [])
            self.assertEqual(model.encode(initial), raw)
            survivor = FrozenMatchedStepper((Seed("cross", -H * V, P0, 1),), enabled=True, dt=H)
            self.assertEqual(survivor.step(survivor.initial()).history[0][0].receiver, "B")

    def test_requires_opt_in_unambiguous_seeds_and_one_common_frame(self):
        good = Seed("row", -0.25, P0, 1)
        with self.assertRaisesRegex(StepRefused, "explicit opt-in"):
            FrozenMatchedStepper((good,), dt=H)
        with self.assertRaisesRegex(StepRefused, "common flat frame"):
            FrozenMatchedStepper((good,), dt=H, enabled=True, frame=("Minkowski", "rescaled"))
        with self.assertRaisesRegex(StepRefused, "duplicate packet ID"):
            FrozenMatchedStepper((good, replace(good, x=0.25)), dt=H, enabled=True)
        for x in (0, -1, 1):
            with self.assertRaisesRegex(StepRefused, "seed on shared face or outside"):
                FrozenMatchedStepper((replace(good, x=x),), dt=H, enabled=True)
        still = FrozenMatchedStepper((replace(good, p_x=0),), dt=H, enabled=True)
        self.assertEqual(still.step(still.initial()).history, ((),))


if __name__ == "__main__":
    unittest.main()
