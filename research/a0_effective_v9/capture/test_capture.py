"""Unit tests for the A0 capture build and driver. No engine run: effective_capture.py is only
built, hashed and compiled. The recorder is exercised with a small synthetic stand-in loop that
has the same call order and in-place updates as the capture source.

Run from this directory: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -m unittest test_capture
"""
import difflib
import hashlib
import io
import json
import os
import shutil
import tempfile
import unittest

import numpy as np

import build_capture as bc
import capture_driver as cd

HERE = os.path.dirname(os.path.abspath(__file__))
EFFECTIVE = os.path.join(HERE, "..", "effective.py")

# Small ranges with the same structure as the declared ones.
SMALL = dict(tick0=9, tick1=21, cache0=10, cache1=20, drift0=10, drift1=19,
             cells=900, q3_cells=802, sigma_zero_through=817)
N_SMALL = 21


def stand_in_run(rec, n, cells, hook=True):
    """Same call order as effective_capture.py: setup; per boundary i: boundary hook, (stop at n),
    first half-kicks, drift hook, drift, force, second half-kicks. Toy force a = -s, b = -d."""
    r = (np.arange(cells) + 0.5) * cd.DR
    sig = np.zeros(cells)
    if hook:
        rec.setup(r, sig)
    rng = np.random.default_rng(3)
    s, d = rng.standard_normal(cells), rng.standard_normal(cells)
    ps, pd = rng.standard_normal(cells), rng.standard_normal(cells)
    a, b = -s, -d
    dt = cd.DT
    seen = {"boundary": [], "drift": []}
    for i in range(n + 1):
        seen["boundary"].append((i, s.copy(), d.copy(), ps.copy(), pd.copy(), a.copy(), b.copy()))
        if hook:
            rec.boundary(i, s, d, ps, pd, a, b)
        if i == n:
            break
        ps += 0.5 * dt * a; pd += 0.5 * dt * b
        seen["drift"].append((i, ps.copy(), pd.copy()))
        if hook:
            rec.drift_step(i, ps, pd)
        s += dt * ps; d += dt * pd; a, b = -s, -d; ps += 0.5 * dt * a; pd += 0.5 * dt * b
    return seen, (s, d, ps, pd)


class TestBuild(unittest.TestCase):
    def test_build_reproduces_pinned_source(self):
        with open(EFFECTIVE, encoding="utf-8") as f:
            text = bc.build(f.read())
        self.assertEqual(hashlib.sha256(text.encode()).hexdigest(), cd.CAPTURE_SOURCE_SHA256)
        with open(cd.CAPTURE_SOURCE, encoding="utf-8") as f:
            self.assertEqual(f.read(), text)

    def test_diff_is_exactly_the_four_changes(self):
        old = open(EFFECTIVE, encoding="utf-8").read().splitlines()
        new = open(cd.CAPTURE_SOURCE, encoding="utf-8").read().splitlines()
        added = [l for l in difflib.ndiff(old, new) if l.startswith("+ ")]
        removed = [l for l in difflib.ndiff(old, new) if l.startswith("- ")]
        self.assertEqual([l[2:].strip() for l in added], [
            "capture_setup(r,sig)", "capture_boundary(i,s,d,ps,pd,a,b)", "if i==n: break",
            "ps+=0.5*dt*a;pd+=0.5*dt*b;capture_drift(i,ps,pd);s+=dt*ps;d+=dt*pd;"
            "a,b=acc(s,d,ps,pd);ps+=0.5*dt*a;pd+=0.5*dt*b"])
        self.assertEqual(len(removed), 1)

    def test_source_compiles_without_running(self):
        compile(open(cd.CAPTURE_SOURCE, encoding="utf-8").read(), "effective_capture.py", "exec")

    def test_full_size_headers_are_128_bytes(self):
        for shape in ((4003, 4, 2400), (4001, 2, 802), (4000, 2, 802)):
            buf = io.BytesIO()
            np.lib.format.write_array_header_1_0(buf, {"descr": "<f8", "fortran_order": False, "shape": shape})
            self.assertEqual(len(buf.getvalue()), 128, shape)

    def test_declared_counts(self):
        self.assertEqual(int(round(cd.T_END / cd.DT)), 14001)
        self.assertEqual(cd.TICK1 - cd.TICK0 + 1, 4003)
        self.assertEqual(cd.CACHE1 - cd.CACHE0 + 1, 4001)
        self.assertEqual(cd.DRIFT1 - cd.DRIFT0 + 1, 4000)


class Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def rec(self, **kw):
        args = dict(SMALL, **kw)
        return cd.Recorder(os.path.join(self.tmp, "out"), N_SMALL, **args)


class TestRecorder(Tmp):
    def test_records_equal_state_at_each_boundary_and_step(self):
        rec = self.rec()
        seen, live = stand_in_run(rec, N_SMALL, SMALL["cells"])
        info = rec.finish()
        self.assertEqual(info["steps"], N_SMALL)
        self.assertEqual(info["last_boundary"], N_SMALL)
        traj = np.load(os.path.join(self.tmp, "out", "trajectory.npy"))
        cache = np.load(os.path.join(self.tmp, "out", "q3_cache.npy"))
        drift = np.load(os.path.join(self.tmp, "out", "q3_drift.npy"))
        for i, s, d, ps, pd, a, b in seen["boundary"]:
            if 9 <= i <= 21:
                np.testing.assert_array_equal(traj[i - 9], np.stack([s, d, ps, pd]))
            if 10 <= i <= 20:
                np.testing.assert_array_equal(cache[i - 10], np.stack([a[:802], b[:802]]))
        for i, ps, pd in seen["drift"]:
            if 10 <= i <= 19:
                np.testing.assert_array_equal(drift[i - 10], np.stack([ps[:802], pd[:802]]))
        # copies, not aliases: the live arrays moved on after the last record
        self.assertFalse(np.array_equal(traj[-1, 2], live[2]) and np.array_equal(traj[0, 2], live[2]))

    def test_hooks_do_not_change_the_evolution(self):
        _, with_hooks = stand_in_run(self.rec(), N_SMALL, SMALL["cells"])
        _, without = stand_in_run(None, N_SMALL, SMALL["cells"], hook=False)
        for x, y in zip(with_hooks, without):
            np.testing.assert_array_equal(x, y)

    def test_mutating_live_arrays_after_hook_leaves_record(self):
        rec = self.rec()
        rec.setup((np.arange(900) + 0.5) * cd.DR, np.zeros(900))
        arrs = [np.full(900, float(k)) for k in range(6)]
        for i in range(10):
            rec.boundary(i, *arrs); rec.drift_step(i, arrs[2], arrs[3])
        rec.boundary(10, *arrs)
        for x in arrs:
            x[:] = -99.0
        traj = rec.traj
        self.assertTrue(np.all(traj[10 - 9, 0] == 0.0) and np.all(traj[1, 3] == 3.0))

    def test_duplicate_boundary_stops(self):
        rec = self.rec()
        rec.setup(np.zeros(900), np.zeros(900))
        z = np.zeros(900)
        rec.boundary(0, z, z, z, z, z, z)
        with self.assertRaises(cd.CaptureStop):
            rec.boundary(0, z, z, z, z, z, z)

    def test_missing_boundary_stops(self):
        rec = self.rec()
        rec.setup(np.zeros(900), np.zeros(900))
        z = np.zeros(900)
        rec.boundary(0, z, z, z, z, z, z); rec.drift_step(0, z, z)
        with self.assertRaises(cd.CaptureStop):
            rec.boundary(2, z, z, z, z, z, z)

    def test_boundary_without_drift_stops(self):
        rec = self.rec()
        rec.setup(np.zeros(900), np.zeros(900))
        z = np.zeros(900)
        rec.boundary(0, z, z, z, z, z, z)
        with self.assertRaises(cd.CaptureStop):
            rec.boundary(1, z, z, z, z, z, z)

    def test_extra_step_after_last_boundary_stops(self):
        rec = self.rec()
        stand_in_run(rec, N_SMALL, 900)
        z = np.zeros(900)
        with self.assertRaises(cd.CaptureStop):
            rec.drift_step(N_SMALL, z, z)

    def test_short_run_fails_finish(self):
        rec = self.rec()
        stand_in_run(rec, N_SMALL - 1, 900)
        with self.assertRaises(cd.CaptureStop):
            rec.finish()

    def test_deadline_stops(self):
        rec = self.rec(deadline_s=-1.0)
        rec.setup(np.zeros(900), np.zeros(900))
        z = np.zeros(900)
        with self.assertRaises(cd.CaptureStop):
            rec.boundary(0, z, z, z, z, z, z)

    def test_refuses_overwrite(self):
        self.rec()
        with self.assertRaises(ValueError):
            self.rec()

    def test_sigma_and_grid_records(self):
        rec = self.rec()
        r = (np.arange(900) + 0.5) * cd.DR
        sig = 0.3 * np.clip((r - 40.0) / 30, 0, 1) ** 2       # onset inside the aperture
        rec.setup(r, sig)
        z = np.zeros(900)
        for i in range(N_SMALL):
            rec.boundary(i, z, z, z, z, z, z); rec.drift_step(i, z, z)
        rec.boundary(N_SMALL, z, z, z, z, z, z)
        info = rec.finish()
        self.assertFalse(info["sigma_zero_through_ok"])
        self.assertTrue(info["grid_matches_affine"])


class TestSealWiring(Tmp):
    def test_seal_verify_and_sums(self):
        rec = self.rec()
        stand_in_run(rec, N_SMALL, 900)
        rec.finish()
        out = os.path.join(self.tmp, "out")
        res = cd.seal_and_verify(out, os.path.join(out, "chunks"),
                                 {"trajectory": 9, "q3_cache": 10, "q3_drift": 10})
        for k, v in res.items():
            self.assertEqual(v["verify"]["result"], "READBACK VERIFIED", k)
            self.assertEqual(v["seal"]["header_len"], 128)
        self.assertEqual(res["trajectory"]["seal"]["tick_end"], 21)
        self.assertEqual(res["q3_drift"]["seal"]["tick_end"], 19)
        sums = cd.write_sums(out)
        self.assertEqual(len(sums), 64)
        lines = open(os.path.join(out, "SHA256SUMS")).read().splitlines()
        self.assertTrue(any(l.endswith("  trajectory.npy") for l in lines))


class TestRuntimeGate(Tmp):
    def setUp(self):
        super().setUp()
        self.env = {k: os.environ.get(k) for k in cd.THREAD_ENV}
        for k in cd.THREAD_ENV:
            os.environ[k] = "1"

    def tearDown(self):
        for k, v in self.env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        super().tearDown()

    def test_pin_then_gate_passes_and_tampered_pin_fails(self):
        pin = os.path.join(self.tmp, "pin.json")
        self.assertEqual(cd.main(["pin", "--pin", pin]), 0)
        self.assertTrue(cd.runtime_gate(pin)["pass"])
        p = json.load(open(pin)); p["cpu_model"] = "Intel(R) Xeon(R) Processor @ 2.10GHz"
        bad = os.path.join(self.tmp, "bad.json"); json.dump(p, open(bad, "w"))
        g = cd.runtime_gate(bad)
        self.assertFalse(g["pass"])
        self.assertIn("cpu_model", g["mismatches"])


if __name__ == "__main__":
    unittest.main()
