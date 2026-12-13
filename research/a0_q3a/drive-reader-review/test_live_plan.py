import json
from pathlib import Path
import tempfile
import unittest

import live_plan as lp


class PlanTest(unittest.TestCase):
    def setUp(self):
        root = Path(__file__).parent
        self.template = json.loads((root / "q3a-live-plan-template.json").read_bytes())
        self.scope = (root / "q3a-r2-independent-scopes.json").read_bytes()
        self.template["request"]["scope_evidence_sha256"] = lp.SCOPE_PIN
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.stage = Path(tmp.name)
        for field, name in lp.READER_FILES.items():
            data = name.encode("ascii")
            (self.stage / name).write_bytes(data)
            self.template["reader"][field] = lp.sha(data)
        wf = self.template["workflow"]
        self.identity = dict(repository=wf["repository"], workflow=wf["path"], job=wf["job_key"],
                             run_attempt="1", ref="refs/heads/example", job_id="12", run="3",
                             commit="a" * 40, boot=Path("/proc/sys/kernel/random/boot_id").read_text().strip())
        self.runtime = {k: v or "1" * 64 for k, v in self.template["runtime"].items()}
        self.runtime.update(numpy_binary_sha256=lp.NUMPY_PIN, ab_reference_sha256="2" * 64)
        self.frozen = {k: v for k, v in self.runtime.items()
                       if k not in {"python_binary_sha256", "node_binary_sha256"}}
        self.dest = {"80": "3" * 64, "90": "4" * 64}
        spec = self.template["request"]
        self.raw = lp.encode(dict(schema="q3a-read-request/4", attempt="5" * 64, rows=spec["rows"],
                                  completions=spec["completion_sha256"], directory_ids=self.dest))
        self.pin = lp.sha(self.raw)

    def build(self):
        return lp.build_plan(self.template, self.identity, "6" * 64, self.raw, self.pin, self.dest,
                             self.runtime, self.frozen, self.scope, self.stage)

    def test_exact_plan(self):
        raw = self.build()
        plan = json.loads(raw)
        self.assertEqual(raw, lp.encode(plan))
        self.assertEqual(plan["request"]["request_sha256"], self.pin)
        self.assertEqual(plan["identity"], self.identity)

    def test_wrong_template_scope(self):
        self.template["request"]["scope_evidence_sha256"] = "0" * 64
        with self.assertRaises(ValueError):
            self.build()

    def test_wrong_runtime(self):
        self.runtime["launcher_sha256"] = "0" * 64
        with self.assertRaises(ValueError):
            self.build()

    def test_missing_runtime(self):
        del self.runtime["ab_reference_sha256"]
        with self.assertRaises(ValueError):
            self.build()

    def test_changed_request(self):
        self.raw += b" "
        with self.assertRaises(ValueError):
            self.build()

    def test_destination_swap(self):
        self.dest["80"], self.dest["90"] = self.dest["90"], self.dest["80"]
        with self.assertRaises(ValueError):
            self.build()

    def test_changed_loader(self):
        (self.stage / "drive_source.py").write_bytes(b"changed")
        with self.assertRaises(ValueError):
            self.build()

    def test_changed_scope(self):
        self.scope += b" "
        with self.assertRaises(ValueError):
            self.build()


if __name__ == "__main__":
    unittest.main()

