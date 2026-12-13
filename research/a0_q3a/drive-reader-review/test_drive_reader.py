import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from drive_source import COMPLETION, load_sources


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii")


RECORDS = ("trajectory", "q3_cache", "q3_drift")
MEMBERS = frozenset(
    ("r.npy", "sig.npy", "run_record.json", "tick_row_sha256.txt", "SHA256SUMS")
    + tuple(f"chunks/{name}.manifest.json" for name in RECORDS)
    + tuple(f"chunks/{name}.chunk{i:04d}.bin" for name in RECORDS for i in range(64))
)


def fixture():
    bundles, bytes_by_id, pins = [], {}, {}
    for onset in (80, 90):
        entries, locations = [], []
        for i, name in enumerate(sorted(MEMBERS)):
            raw = f"inert {onset} {name}".encode("ascii")
            drive_id = f"inert-{onset}-{i}"
            bytes_by_id[drive_id] = raw
            entries.append({"path": name, "bytes": len(raw), "sha256": sha(raw)})
            locations.append({"path": name, "drive_id": drive_id, "size_bytes": len(raw)})
        completion = encode({"schema": "a0-completion-manifest/1", "kind": "capture",
                             "onset": onset, "files": entries})
        drive_id = f"inert-{onset}-completion"
        bytes_by_id[drive_id] = completion
        locations.append({"path": COMPLETION, "drive_id": drive_id, "size_bytes": len(completion)})
        pins[str(onset)] = sha(completion)
        bundles.append({"onset": onset, "completion_sha256": pins[str(onset)], "files": locations,
                        "total_bytes": sum(loc["size_bytes"] for loc in locations)})
    raw = encode({"schema": "q3a-drive-locators/1", "bundles": bundles})
    return raw, bytes_by_id, pins


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


class InertReaderTest(unittest.TestCase):
    def run_reader(self, accept, gate=None):
        map_bytes, files, pins = fixture()
        events = []
        pid = os.getpid()

        def fetch(drive_id, size):
            self.assertEqual(events[0], ("released", pid))
            events.append((drive_id, os.getpid()))
            return files[drive_id]

        def release(observation):
            self.assertEqual(observation, b"inert A/B")
            self.assertEqual(events, [])
            if gate is not None:
                gate(observation)
            if not accept:
                raise PermissionError("synthetic refusal")
            events.append(("released", os.getpid()))

        sources = load_sources(map_bytes, sha(map_bytes), pins, MEMBERS, fetch)
        self.assertEqual(events, [])
        preopen = SimpleNamespace(preopen4=lambda *args: b"inert A/B",
                                  ROWS=[[80, 300], [80, 800], [90, 300], [90, 800]])
        candidate = SimpleNamespace(digest=sha, encode=encode, need=require)
        spec = importlib.util.spec_from_file_location("held_dummy_reader", HERE / "worker4-drive.py")
        worker = importlib.util.module_from_spec(spec)

        def joined_inputs(path, onset, pin):
            self.assertEqual(sha((Path(path) / COMPLETION).read_bytes()), pin)
            self.assertEqual({item.relative_to(path).as_posix() for item in Path(path).rglob("*") if item.is_file()},
                             MEMBERS | {COMPLETION})
            raise ValueError("inert fixture has no numerical rows")

        importer = SimpleNamespace(COMPLETION=COMPLETION, MEMBERS=MEMBERS, parse=json.loads,
                                   joined_inputs=joined_inputs)
        oracle = SimpleNamespace(review=object(), scan=object())
        joined = SimpleNamespace(oracle=oracle, candidate=object())
        receipt = SimpleNamespace(oracle=oracle)
        funcs = (oracle.review, oracle.scan, joined.candidate, importer.joined_inputs)
        with patch.dict(sys.modules, {"candidate": candidate, "held4": preopen, "oracle": oracle}):
            spec.loader.exec_module(worker)
            with tempfile.TemporaryDirectory() as parent:
                destinations = {onset: str(Path(parent) / onset) for onset in ("80", "90")}
                fds = []
                try:
                    held = {}
                    for onset, path in destinations.items():
                        Path(path).mkdir()
                        fd = os.open(path, os.O_DIRECTORY | os.O_RDONLY)
                        fds.append(fd)
                        held[onset] = fd, None
                    request = {"attempt": "inert", "directory_ids": {"80": "80", "90": "90"}, "completions": pins}
                    args = (None, None, None, None, None, request, "request", None, release,
                            {"80": "/unused/inert80", "90": "/unused/inert90"}, destinations,
                            "source", held, joined, oracle, receipt, importer, {}, funcs, {}, pid, sources)
                    with patch.object(worker, "same_directory", return_value=True):
                        if accept:
                            _, actual = worker._review(*args)
                            self.assertEqual([row["disposition"] for row in actual], ["BLOCKED"] * 4)
                        else:
                            with self.assertRaises(PermissionError):
                                worker._review(*args)
                            self.assertEqual(events, [])
                            self.assertTrue(all(not list(Path(path).iterdir()) for path in destinations.values()))
                finally:
                    for fd in fds:
                        os.close(fd)
        return events

    def test_refused_release_leaves_both_destinations_and_download_spies_untouched(self):
        self.assertEqual(self.run_reader(False), [])

    def test_same_reader_pid_fetches_both_completions_first_after_release(self):
        events = self.run_reader(True)
        self.assertEqual(len(events), 403)
        self.assertEqual(events[1][0], "inert-80-completion")
        self.assertEqual(events[202][0], "inert-90-completion")
        self.assertEqual({pid for _, pid in events}, {os.getpid()})

    def test_mismatched_locator_digest_stops_before_fetch(self):
        raw, _, pins = fixture()
        calls = []
        with self.assertRaisesRegex(ValueError, "locator map pin"):
            load_sources(raw, "0" * 64, pins, MEMBERS, lambda *args: calls.append(args))
        self.assertEqual(calls, [])

    def test_member_size_mismatch_stops_before_any_member_request(self):
        raw, files, pins = fixture()
        locators = json.loads(raw)
        locators["bundles"][0]["files"][0]["size_bytes"] += 1
        locators["bundles"][0]["total_bytes"] += 1
        changed = encode(locators)
        calls = []

        def fetch(drive_id, size):
            calls.append(drive_id)
            return files[drive_id]

        sources = load_sources(changed, sha(changed), pins, MEMBERS, fetch)
        source = sources["80"]
        completion = source.read(COMPLETION)
        with self.assertRaisesRegex(ValueError, "member metadata"):
            source.bind_manifest(completion, json.loads(completion))
        with self.assertRaisesRegex(ValueError, "member requested"):
            source.read("r.npy")
        self.assertEqual(calls, ["inert-80-completion"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
