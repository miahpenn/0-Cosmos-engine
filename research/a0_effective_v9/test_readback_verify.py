"""Unit tests for readback_verify.py on small synthetic bytes. No engine code.

Run: python3 -m unittest test_readback_verify (from this directory).
"""
import io
import json
import os
import shutil
import tempfile
import unittest
from contextlib import redirect_stdout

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
                    "--expect-manifest-sha256", sha or self.seal["manifest_sha256"], *extra])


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
        code, out = self.verify("--tick-end", "14000")
        self.assertEqual(code, 1)

    def test_original_differs_fails(self):
        other = os.path.join(self.tmp, "other.npy")
        a = self.arr.copy(); a[4002, 3, 2] += 1.0
        np.save(other, a)
        code, out = self.verify("--original", other)
        self.assertEqual(code, 1)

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
