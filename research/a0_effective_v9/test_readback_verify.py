"""Unit tests for readback_verify.py on small synthetic bytes. No engine code.

Run: python3 -m unittest test_readback_verify (from this directory).
"""
import io
import json
import os
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

import numpy as np

import readback_verify as rv


def run(argv):
    buf = io.StringIO()
    with redirect_stdout(buf):
        code = rv.main(argv)
    return code, json.loads(buf.getvalue().strip().splitlines()[-1])


class Base(unittest.TestCase):
    shape = (4003, 4, 3)          # the declared tick count, narrow grid
    tick0 = 9999

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        rng = np.random.default_rng(7)
        self.arr = rng.standard_normal(self.shape)
        self.src = os.path.join(self.tmp, "trajectory.npy")
        np.save(self.src, self.arr)
        self.dest = os.path.join(self.tmp, "dest")
        code, out = run(["seal", self.src, "--dest", self.dest, "--tick-start", str(self.tick0),
                         "--shape", ",".join(map(str, self.shape))])
        self.assertEqual(code, 0, out)
        self.seal = out

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def verify(self, *extra, sha=None):
        return run(["verify", "--dest", self.dest, "--manifest", self.seal["manifest"],
                    "--expect-manifest-sha256", sha or self.seal["manifest_sha256"],
                    "--shape", ",".join(map(str, self.shape)), "--tick-start", str(self.tick0),
                    "--tick-end", str(self.tick0 + self.shape[0] - 1), "--rows", "64", *extra])


class TestSealVerify(Base):
    def test_layout_matches_contract_counts(self):
        self.assertEqual(self.seal["header_len"], 128)
        self.assertEqual(self.seal["chunks"], 1 + 63)        # header + 62x64 + one 35-row chunk
        m = json.load(open(os.path.join(self.dest, self.seal["manifest"])))
        last = m["chunks"][-1]
        self.assertEqual((last["tick_start"], last["tick_end"]), (13967, 14001))
        self.assertEqual(m["tick_end"], 14001)

    def test_full_size_plan(self):
        plan = rv.plan_chunks((4003, 4, 2400), 128, 64, 9999)
        self.assertEqual(len(plan), 64)
        self.assertEqual(sum(c["length"] for c in plan[1:]), 307_430_400)
        self.assertEqual(plan[-1]["length"], 35 * 76_800)
        self.assertEqual(plan[1]["length"], 4_915_200)

    def test_clean_readback_passes(self):
        code, out = self.verify("--original", self.src, "--shape", "4003,4,3",
                                "--tick-start", "9999", "--tick-end", "14001")
        self.assertEqual(code, 0, out)
        self.assertEqual(out["result"], "READBACK VERIFIED")
        self.assertEqual(out["whole_sha256"], rv.sha256_file(self.src))

    def test_flipped_byte_fails(self):
        p = os.path.join(self.dest, "trajectory.chunk0010.bin")
        b = bytearray(open(p, "rb").read()); b[5] ^= 1
        open(p, "wb").write(bytes(b))
        code, out = self.verify()
        self.assertEqual(code, 1)
        self.assertTrue(any("chunk 10 sha256" in f for f in out["findings"]))

    def test_missing_chunk_fails(self):
        os.remove(os.path.join(self.dest, "trajectory.chunk0063.bin"))
        code, out = self.verify()
        self.assertEqual(code, 1)

    def test_truncated_chunk_fails(self):
        p = os.path.join(self.dest, "trajectory.chunk0001.bin")
        b = open(p, "rb").read()
        open(p, "wb").write(b[:-8])
        code, out = self.verify()
        self.assertEqual(code, 1)

    def test_wrong_recorded_manifest_sha_fails(self):
        code, out = self.verify(sha="0" * 64)
        self.assertEqual(code, 1)

    def test_edited_manifest_fails_against_recorded_sha(self):
        p = os.path.join(self.dest, self.seal["manifest"])
        m = json.load(open(p))
        m["chunks"][2], m["chunks"][3] = m["chunks"][3], m["chunks"][2]
        open(p, "w").write(json.dumps(m))
        code, out = self.verify()
        self.assertEqual(code, 1)

    def test_reordered_manifest_rejected_even_if_resealed(self):
        p = os.path.join(self.dest, self.seal["manifest"])
        m = json.load(open(p))
        m["chunks"][2], m["chunks"][3] = m["chunks"][3], m["chunks"][2]
        mb = json.dumps(m).encode()
        open(p, "wb").write(mb)
        code, out = self.verify(sha=rv.sha256_bytes(mb))
        self.assertEqual(code, 1)
        self.assertTrue(any("layout implies" in f for f in out["findings"]))

    def test_declared_range_mismatch_fails(self):
        code, out = run(["verify", "--dest", self.dest, "--manifest", self.seal["manifest"], "--expect-manifest-sha256", self.seal["manifest_sha256"], "--shape", ",".join(map(str, self.shape)), "--tick-start", str(self.tick0), "--tick-end", "14000", "--rows", "64"])
        self.assertEqual(code, 1)

    def test_original_differs_fails(self):
        other = os.path.join(self.tmp, "other.npy")
        a = self.arr.copy(); a[4002, 3, 2] += 1.0
        np.save(other, a)
        code, out = self.verify("--original", other)
        self.assertEqual(code, 1)

    def test_contract_values_are_required(self):
        with self.assertRaises(SystemExit) as cm, redirect_stderr(io.StringIO()):
            rv.main(["verify", "--dest", self.dest, "--manifest", self.seal["manifest"],
                     "--expect-manifest-sha256", self.seal["manifest_sha256"]])
        self.assertEqual(cm.exception.code, 2)
        ok, bad, _ = rv.verify(self.dest, self.seal["manifest"], self.seal["manifest_sha256"],
                               None, None, None, None)
        self.assertFalse(ok)

    def test_contract_shape_mismatch_fails_on_an_honest_manifest(self):
        code, out = self.verify("--shape", "4003,4,4")
        self.assertEqual(code, 1)
        self.assertTrue(any("contract" in f for f in out["findings"]))

    def test_contract_rows_mismatch_fails(self):
        code, out = self.verify("--rows", "32")
        self.assertEqual(code, 1)

    def test_contract_tick_start_mismatch_fails(self):
        code, out = self.verify("--tick-start", "10000", "--tick-end", "14002")
        self.assertEqual(code, 1)


class TestBundle(Base):
    """verify-bundle on a hand-made ruler folder: one record, the contract names it."""

    def setUp(self):
        super().setUp()
        self.folder = os.path.join(self.tmp, "ruler")
        os.makedirs(os.path.join(self.folder, "chunks"))
        for fn in os.listdir(self.dest):
            shutil.copy(os.path.join(self.dest, fn), os.path.join(self.folder, "chunks", fn))
        with open(os.path.join(self.folder, "r.npy"), "wb") as f:
            f.write(b"small file")
        self.contract = os.path.join(self.tmp, "contract.json")
        json.dump({"schema": rv.CONTRACT_SCHEMA, "rows_per_chunk": 64,
                   "records": {"trajectory": {"shape": list(self.shape), "tick_start": 9999,
                                              "tick_end": 14001}}}, open(self.contract, "w"))
        self.write_completion()

    def write_completion(self, drop=None):
        files = []
        for root, _, fs in os.walk(self.folder):
            for fn in fs:
                rel = os.path.relpath(os.path.join(root, fn), self.folder)
                if rel in (rv.COMPLETION_NAME, drop):
                    continue
                p = os.path.join(root, fn)
                files.append(dict(path=rel, bytes=os.path.getsize(p), sha256=rv.sha256_file(p)))
        cm = dict(schema=rv.COMPLETION_SCHEMA, files=sorted(files, key=lambda e: e["path"]),
                  records={"trajectory": dict(manifest="chunks/" + self.seal["manifest"],
                                              manifest_sha256=self.seal["manifest_sha256"],
                                              whole_sha256=self.seal["whole_sha256"])})
        b = (json.dumps(cm, indent=1, sort_keys=True) + "\n").encode()
        with open(os.path.join(self.folder, rv.COMPLETION_NAME), "wb") as f:
            f.write(b)
        self.csha = rv.sha256_bytes(b)

    def bundle(self, sha=None):
        return run(["verify-bundle", "--dir", self.folder, "--expect-completion-sha256",
                    sha or self.csha, "--contract", self.contract])

    def test_clean_bundle_passes(self):
        code, out = self.bundle()
        self.assertEqual(code, 0, out)
        self.assertEqual(out["records"], {"trajectory": "READBACK VERIFIED"})

    def test_wrong_recorded_digest_fails(self):
        self.assertEqual(self.bundle(sha="1" * 64)[0], 1)

    def test_unlisted_file_fails(self):
        open(os.path.join(self.folder, "extra.txt"), "w").write("x")
        code, out = self.bundle()
        self.assertEqual(code, 1)
        self.assertTrue(any("unlisted" in f for f in out["findings"]))

    def test_missing_file_fails(self):
        os.remove(os.path.join(self.folder, "r.npy"))
        self.assertEqual(self.bundle()[0], 1)

    def test_flipped_chunk_byte_fails(self):
        p = os.path.join(self.folder, "chunks", "trajectory.chunk0005.bin")
        b = bytearray(open(p, "rb").read()); b[9] ^= 1; open(p, "wb").write(bytes(b))
        self.assertEqual(self.bundle()[0], 1)

    def test_contract_shape_differs_fails(self):
        c = json.load(open(self.contract)); c["records"]["trajectory"]["shape"] = [4003, 4, 4]
        c["records"]["trajectory"]["tick_end"] = 14001
        json.dump(c, open(self.contract, "w"))
        code, out = self.bundle()
        self.assertEqual(code, 1)

    def test_contract_names_an_absent_record_fails(self):
        c = json.load(open(self.contract))
        c["records"]["q3_cache"] = {"shape": [4001, 2, 802], "tick_start": 10000, "tick_end": 14000}
        json.dump(c, open(self.contract, "w"))
        self.assertEqual(self.bundle()[0], 1)


class TestOverwrite(Base):
    def test_seal_refuses_overwrite(self):
        code, out = run(["seal", self.src, "--dest", self.dest, "--tick-start", "9999"])
        self.assertEqual(code, 2)


class TestHeaderChecks(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def seal(self, arr, **kw):
        p = os.path.join(self.tmp, "x.npy")
        np.save(p, arr, **kw)
        return run(["seal", p, "--dest", os.path.join(self.tmp, "d"), "--tick-start", "0"])

    def test_rejects_float32(self):
        self.assertEqual(self.seal(np.zeros((5, 2), np.float32))[0], 2)

    def test_rejects_fortran_order(self):
        self.assertEqual(self.seal(np.asfortranarray(np.zeros((5, 3))))[0], 2)

    def test_rejects_big_endian(self):
        self.assertEqual(self.seal(np.zeros((5, 2), ">f8"))[0], 2)

    def test_rejects_declared_shape_mismatch(self):
        p = os.path.join(self.tmp, "y.npy")
        np.save(p, np.zeros((5, 2)))
        code, _ = run(["seal", p, "--dest", os.path.join(self.tmp, "e"),
                       "--tick-start", "0", "--shape", "6,2"])
        self.assertEqual(code, 2)

    def test_rejects_trailing_bytes(self):
        p = os.path.join(self.tmp, "z.npy")
        np.save(p, np.zeros((5, 2)))
        open(p, "ab").write(b"\0")
        code, _ = run(["seal", p, "--dest", os.path.join(self.tmp, "f"), "--tick-start", "0"])
        self.assertEqual(code, 2)


if __name__ == "__main__":
    unittest.main()
