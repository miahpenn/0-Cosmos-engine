import importlib.util
from pathlib import Path
import unittest


path = Path(__file__).with_name("pre-reservation.py")
spec = importlib.util.spec_from_file_location("pre_reservation", path)
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)

IDENTITY = dict(repository="example/q3a", workflow=".github/workflows/live.yml",
                ref="refs/heads/review", commit="a" * 40, run="10", run_attempt="1",
                job="q3a_live", job_id="20", boot="mock-boot")
KEY = "b" * 64
PLAN = gate.encode(dict(schema="q3a-live-plan/1", identity=IDENTITY, finch_public_key=KEY))


class PreReservationTests(unittest.TestCase):
    def check_gate(self, *, current=IDENTITY, author=123, owner_body=None, signed=b"signed pre-go"):
        pre_go, owner = gate.expected_decisions(PLAN, IDENTITY, KEY)
        invoked = []

        def verify(raw, expected, enrolled_key):
            invoked.append(expected)
            return raw == b"signed pre-go" and expected == pre_go and enrolled_key == KEY

        result = gate.check_pre_reservation(PLAN, current, KEY, signed,
                                            gate.encode(owner) if owner_body is None else owner_body,
                                            author, 123, verify)
        self.assertEqual(invoked, [pre_go])
        return result

    def test_exact_plan_with_distinct_owner_and_pre_go_records(self):
        self.assertEqual(self.check_gate()["plan"], gate.sha(PLAN))

    def test_wrong_numeric_job_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "waiting job"):
            self.check_gate(current=dict(IDENTITY, job_id="21"))

    def test_truthy_non_boolean_does_not_authorize(self):
        _, owner = gate.expected_decisions(PLAN, IDENTITY, KEY)
        with self.assertRaisesRegex(ValueError, "independent pre-go"):
            gate.check_pre_reservation(PLAN, IDENTITY, KEY, b"signed", gate.encode(owner),
                                       123, 123, lambda *args: 1)

    def test_owner_identity_and_plan_are_both_required(self):
        with self.assertRaisesRegex(ValueError, "author identity"):
            self.check_gate(author=456)
        _, owner = gate.expected_decisions(PLAN, IDENTITY, KEY)
        with self.assertRaisesRegex(ValueError, "plan binding"):
            self.check_gate(owner_body=gate.encode(dict(owner, plan="0" * 64)))

    def test_observation_signature_does_not_substitute_for_pre_go(self):
        with self.assertRaisesRegex(ValueError, "independent pre-go"):
            self.check_gate(signed=b"signed observation")


if __name__ == "__main__":
    unittest.main(verbosity=2)
