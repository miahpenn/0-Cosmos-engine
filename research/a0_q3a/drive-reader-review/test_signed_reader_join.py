import json
import multiprocessing
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from signed_supervisor import Verifier, await_and_release, expected_approval
from test_drive_reader import InertReaderTest, encode, sha


BOOT = "082e771c-6852-40ef-ae52-91974016683a"
CONTEXT = dict(launch="1" * 64, attempt="2" * 64, challenge="3" * 64, boot_id=BOOT)
IDENTITY = dict(repository="example/q3a", job="inert", run="101", run_attempt="1")
REQUEST = "4" * 64


def test_child(pipe, journal_path):
    def gate(observation):
        pipe.send_bytes(observation)
        if not pipe.poll(15):
            raise TimeoutError("missing supervisor response")
        frame = json.loads(pipe.recv_bytes(4096))
        if frame == {"stop": True}:
            raise PermissionError("synthetic refusal")
        with sqlite3.connect(journal_path) as db:
            row = db.execute("SELECT state,obs,acc FROM runs WHERE id=?", (CONTEXT["launch"],)).fetchone()
        if not row or row[:2] != ("RELEASING", observation) or not row[2]:
            raise PermissionError("journal did not authorize release")
        if frame != {"release": sha(observation), "acceptance": sha(row[2])}:
            raise PermissionError("release binding")

    fixture = InertReaderTest()
    try:
        events = fixture.run_reader(True, gate=gate)
    except PermissionError:
        pipe.send_bytes(encode({"state": "REFUSED", "pid": os.getpid()}))
    else:
        pipe.send_bytes(encode({"state": "FINISHED", "pid": os.getpid(), "events": events}))
    finally:
        pipe.close()


def create_envelope(expected, node):
    program = """
import { generateKeyPairSync, sign } from "node:crypto";
import { readFileSync } from "node:fs";
const record = JSON.parse(readFileSync(0));
const bytes = Buffer.from(JSON.stringify(Object.fromEntries(Object.keys(record).sort().map(k=>[k,record[k]]))));
const pair = generateKeyPairSync("ed25519");
const key=pair.publicKey.export({format:"der",type:"spki"}).subarray(-32).toString("hex");
console.log(JSON.stringify({key,envelope:'{"record":'+bytes+',"signature":"'+sign(null,bytes,pair.privateKey).toString("hex")+'"}'}));
"""
    output = subprocess.run([node, "--input-type=module", "-e", program], input=encode(expected),
                            capture_output=True, check=True, timeout=10)
    result = json.loads(output.stdout)
    return result["key"], result["envelope"].encode("ascii")


class SignedReaderJoinTest(unittest.TestCase):
    def run_join(self, changed_binding=None, tamper_release=False, replace_verifier=False):
        node = str(Path(shutil.which("node")).resolve())
        cli = HERE / "check-approval-cli.mjs"
        root = HERE / "approval.mjs"
        pins = {name: sha(path.read_bytes()) for name, path in
                (("node", Path(node)), ("cli", cli), ("verifier", root))}

        def read_pin(path, expected):
            raw = Path(path).read_bytes()
            self.assertEqual(sha(raw), expected)
            return raw

        with tempfile.TemporaryDirectory() as tmp:
            journal_path = Path(tmp) / "runs.sqlite"
            db = sqlite3.connect(journal_path)
            db.execute("PRAGMA synchronous=FULL")
            db.execute("CREATE TABLE runs(id TEXT PRIMARY KEY,state TEXT,obs BLOB,acc BLOB)")
            with db:
                db.execute("INSERT INTO runs VALUES (?, 'RESERVED', NULL, NULL)", (CONTEXT["launch"],))
            context = multiprocessing.get_context("spawn")
            pipe, endpoint = context.Pipe()
            child = context.Process(target=test_child, args=(endpoint, str(journal_path)))
            child.start()
            endpoint.close()
            try:
                self.assertTrue(pipe.poll(15))
                obs = pipe.recv_bytes(4096)
                self.assertEqual(obs, b"inert A/B")
                with db:
                    db.execute("UPDATE runs SET state='OBSERVED',obs=? WHERE id=?", (obs, CONTEXT["launch"]))
                signed_record = expected_approval(IDENTITY, CONTEXT, REQUEST, obs)
                if changed_binding is not None:
                    field, value = changed_binding
                    signed_record[field] = value
                key, envelope = create_envelope(signed_record, node)
                cli_copy = Path(tmp) / cli.name
                shutil.copyfile(cli, cli_copy)
                shutil.copyfile(root, cli_copy.with_name(root.name))

                class ReleasePipe:
                    def send_bytes(self, message):
                        frame = json.loads(message)
                        frame["acceptance"] = "0" * 64
                        pipe.send_bytes(encode(frame))

                with Verifier(node, cli_copy, pins, key, read_pin) as verify:
                    if replace_verifier:
                        cli_copy.write_text("throw Error('replacement CLI executed');")
                        cli_copy.with_name(root.name).write_text("throw Error('replacement helper executed');")
                    result = await_and_release(
                        db=db, pipe=ReleasePipe() if tamper_release else pipe, child=child, ctx=CONTEXT,
                        identity=IDENTITY, request_pin=REQUEST, observation=obs, candidates=lambda: [envelope],
                        verify=verify, boot_id=lambda: BOOT, encode=encode, deadline=time.monotonic() + 2.0, poll=0.02,
                    )
                self.assertEqual(result, changed_binding is None)
                if not result:
                    pipe.send_bytes(encode({"stop": True}))
                self.assertTrue(pipe.poll(15))
                report = json.loads(pipe.recv_bytes(131072))
                child.join(10)
                self.assertEqual(child.exitcode, 0)
                self.assertEqual(report["pid"], child.pid)
                row = db.execute("SELECT state,acc FROM runs WHERE id=?", (CONTEXT["launch"],)).fetchone()
                if changed_binding is not None:
                    self.assertEqual(row, ("OBSERVED", None))
                    self.assertEqual(report["state"], "REFUSED")
                elif tamper_release:
                    self.assertEqual(row, ("RELEASING", envelope))
                    self.assertEqual(report["state"], "REFUSED")
                else:
                    self.assertEqual(row, ("RELEASING", envelope))
                    self.assertEqual(report["state"], "FINISHED")
                    self.assertEqual(len(report["events"]), 403)
                    self.assertEqual({event[1] for event in report["events"]}, {child.pid})
            finally:
                if child.is_alive():
                    child.kill()
                    child.join()
                pipe.close()
                db.close()

    def test_signature_releases_same_python_child(self):
        self.run_join()

    def test_signature_for_other_observation_never_opens_fixture(self):
        self.run_join(("observation", sha(b"other observation")))

    def test_valid_signature_for_other_run_attempt_never_opens_fixture(self):
        self.run_join(("run_attempt", "2"))

    def test_valid_signature_for_stale_child_challenge_never_opens_fixture(self):
        self.run_join(("challenge", "e" * 64))

    def test_child_refuses_release_with_wrong_journaled_acceptance_digest(self):
        self.run_join(tamper_release=True)

    def test_replacing_helper_paths_does_not_change_verified_program_bytes(self):
        self.run_join(replace_verifier=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
