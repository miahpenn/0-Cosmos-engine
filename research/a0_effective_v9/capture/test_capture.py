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
import time
import unittest

import numpy as np

import build_capture as bc
import capture_driver as cd
import readback_verify as rv  # noqa: E402  (capture_driver puts its folder on sys.path)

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

    def test_command_clock_is_consulted_during_evolution(self):
        def clock(where=""):
            raise cd.CommandTimeout(where)
        rec = self.rec(clock=clock)
        rec.setup(np.zeros(900), np.zeros(900))
        z = np.zeros(900)
        with self.assertRaises(cd.CommandTimeout):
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


SMALL_CONTRACT = {
    "schema": "a0-capture-contract/1", "rows_per_chunk": 64,
    "records": {"trajectory": {"shape": [13, 4, 900], "tick_start": 9, "tick_end": 21},
                "q3_cache": {"shape": [11, 2, 802], "tick_start": 10, "tick_end": 20},
                "q3_drift": {"shape": [10, 2, 802], "tick_start": 10, "tick_end": 19}}}

FAKE_SOURCE = '''import numpy as np
def run(s, d, ps, pd, dr, dt, T, rmax, onset, observe):
    n = int(round(T / dt)); cells = s.size
    r = (np.arange(cells) + 0.5) * dr; sig = np.zeros(cells)
    capture_setup(r, sig)
    s, d, ps, pd = s.copy(), d.copy(), ps.copy(), pd.copy()
    a, b = -s, -d
    for i in range(n + 1):
        capture_boundary(i, s, d, ps, pd, a, b)
        if i == n: break
        ps += 0.5*dt*a; pd += 0.5*dt*b; capture_drift(i, ps, pd); s += dt*ps; d += dt*pd
        a, b = -s, -d; ps += 0.5*dt*a; pd += 0.5*dt*b
    if onset == 80.0:
        import time; time.sleep(5)
'''


def quiet(fn, *args, **kw):
    buf = io.StringIO()
    from contextlib import redirect_stdout
    with redirect_stdout(buf):
        code = fn(*args, **kw)
    lines = buf.getvalue().strip().splitlines()
    return code, (json.loads(lines[-1]) if lines else None)


class Env(Tmp):
    """Single-threaded env, small contract, a temporary project root and floor 0."""
    PATCH = ("CONTRACT", "N_STEPS", "PROJECT_ROOT", "TWO_RULER_FLOOR", "CAPTURE_SOURCE",
             "CAPTURE_SOURCE_SHA256", "NPZ_SHA256", "T0_SHA256", "T_END")

    def setUp(self):
        super().setUp()
        self.env = {k: os.environ.get(k) for k in cd.THREAD_ENV}
        for k in cd.THREAD_ENV:
            os.environ[k] = "1"
        self.saved = {k: getattr(cd, k) for k in self.PATCH}
        self.proj = os.path.join(self.tmp, "proj")
        os.makedirs(self.proj)
        cd.CONTRACT, cd.N_STEPS, cd.PROJECT_ROOT, cd.TWO_RULER_FLOOR = SMALL_CONTRACT, N_SMALL, self.proj, 0
        self.out = os.path.join(self.proj, cd.DEST_DIR, "dryload-test")
        self.scratch = os.path.join(self.tmp, "scratch")

    def tearDown(self):
        for k, v in self.saved.items():
            setattr(cd, k, v)
        for k, v in self.env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        super().tearDown()

    def dryload(self, **kw):
        return quiet(cd.main, ["dryload", "--out", self.out, "--scratch", self.scratch], **kw)


class TestSealWiring(Env):
    def test_seal_reads_back_from_persistent_path_with_contract_values(self):
        rec = cd.Recorder(os.path.join(self.tmp, "local"), N_SMALL, **cd.ranges(SMALL_CONTRACT))
        stand_in_run(rec, N_SMALL, 900)
        rec.finish()
        chunks = os.path.join(self.proj, "ruler", "chunks")
        res = cd.seal_and_verify(os.path.join(self.tmp, "local"), chunks, SMALL_CONTRACT)
        for k, v in res.items():
            self.assertEqual(v["verify"]["result"], "READBACK VERIFIED", k)
            self.assertEqual(v["seal"]["header_len"], 128)
        self.assertEqual(res["q3_drift"]["seal"]["tick_end"], 19)

    def test_seal_stops_when_record_differs_from_contract(self):
        rec = cd.Recorder(os.path.join(self.tmp, "local"), N_SMALL, **cd.ranges(SMALL_CONTRACT))
        stand_in_run(rec, N_SMALL, 900)
        rec.finish()
        bad = json.loads(json.dumps(SMALL_CONTRACT))
        bad["records"]["q3_cache"]["shape"] = [11, 2, 801]
        with self.assertRaises(cd.CaptureStop):
            cd.seal_and_verify(os.path.join(self.tmp, "local"), os.path.join(self.proj, "c"), bad)


class TestRuntimeGate(Env):
    def pin(self):
        tok = os.path.join(self.tmp, cd.TOKEN_NAME)
        open(tok, "w").write("token\n")
        p = cd.make_pin(tok, cd.sha256_file(tok))
        path = os.path.join(self.tmp, "pin.json")
        json.dump(p, open(path, "w"))
        return path, cd.sha256_file(path), tok

    def test_pin_gate_passes_with_three_separate_verdicts(self):
        path, sha, _ = self.pin()
        pin, _ = cd.read_pin(path, sha)
        g = cd.runtime_gate(pin)
        self.assertTrue(g["pass"], g["verdicts"])
        self.assertEqual(set(g["verdicts"]), {"runtime_equal", "same_container", "same_code",
                                               "threads_ok", "numeric_ok"})

    def test_pin_must_match_recorded_digest(self):
        path, sha, _ = self.pin()
        with self.assertRaises(SystemExit):
            cd.read_pin(path, "0" * 64)
        code_exit = None
        try:
            quiet(cd.main, ["gate", "--pin", path, "--expect-pin-sha256", "0" * 64])
        except SystemExit as e:
            code_exit = e
        self.assertIsNotNone(code_exit)

    def test_cpu_change_fails_runtime_only(self):
        path, sha, _ = self.pin()
        pin, _ = cd.read_pin(path, sha)
        pin["runtime"]["cpu_model"] = "Intel(R) Xeon(R) Processor @ 2.10GHz"
        g = cd.runtime_gate(pin)
        self.assertFalse(g["pass"])
        self.assertFalse(g["verdicts"]["runtime_equal"])
        self.assertTrue(g["verdicts"]["same_container"])
        self.assertIn("cpu_model", g["runtime_mismatches"])

    def test_missing_token_fails_container_only(self):
        path, sha, tok = self.pin()
        pin, _ = cd.read_pin(path, sha)
        os.remove(tok)
        g = cd.runtime_gate(pin)
        self.assertFalse(g["pass"])
        self.assertTrue(g["verdicts"]["runtime_equal"])
        self.assertFalse(g["verdicts"]["same_container"])

    def test_numpy_dispatch_is_pinned(self):
        path, sha, _ = self.pin()
        pin, _ = cd.read_pin(path, sha)
        self.assertIn("enabled", pin["runtime"]["numpy_dispatch"])
        pin["runtime"]["numpy_dispatch"]["enabled"] = ["SSE2"]
        self.assertFalse(cd.runtime_gate(pin)["verdicts"]["runtime_equal"])

    def test_code_change_fails_code_only(self):
        path, sha, _ = self.pin()
        pin, _ = cd.read_pin(path, sha)
        pin["code"]["readback_verify"] = "0" * 64
        g = cd.runtime_gate(pin)
        self.assertFalse(g["verdicts"]["same_code"])
        self.assertTrue(g["verdicts"]["runtime_equal"])


class TestBudget(unittest.TestCase):
    def test_timer_interrupts_and_is_not_an_exception(self):
        b = cd.Budget(0.2)
        b.arm()
        caught_by_exception = False
        try:
            try:
                time.sleep(2)
            except Exception:                     # must not catch the timeout
                caught_by_exception = True
        except cd.CommandTimeout:
            pass
        finally:
            b.disarm()
        self.assertFalse(caught_by_exception)
        self.assertFalse(issubclass(cd.CommandTimeout, Exception))


class TestDryload(Env):
    def test_both_rulers_on_persistent_path_and_bundles_verify(self):
        code, out = self.dryload()
        self.assertEqual(code, 0, out)
        self.assertEqual(out["result"], "DRY LOAD COMPLETE")
        self.assertTrue(out["gate"]["pass"], out["gate"])
        self.assertEqual(set(out["rulers"]), {"onset90", "onset80"})
        self.assertEqual(out["pin_sha256"], cd.sha256_file(os.path.join(self.out, "runtime_pin.json")))
        for tag, r in out["rulers"].items():
            folder = os.path.join(self.out, tag)
            ok, bad, summ = rv.verify_bundle(folder, r["completion_sha256"], SMALL_CONTRACT)
            self.assertTrue(ok, bad)
            self.assertEqual(set(summ["records"].values()), {"READBACK VERIFIED"})
            self.assertTrue(os.path.exists(os.path.join(self.scratch, tag, "trajectory.npy")))
        self.assertTrue(os.path.exists(os.path.join(self.out, "dryload_receipt.json")))
        self.assertGreater(out["both_rulers_bytes_on_persistent_path"], 0)

    def test_refuses_out_outside_project_root(self):
        with self.assertRaises(SystemExit):
            quiet(cd.main, ["dryload", "--out", os.path.join(self.tmp, "elsewhere"), "--scratch", self.scratch])

    def test_refuses_out_outside_the_named_destination(self):
        for bad in (os.path.join(self.proj, "a0", "dryload-x"),
                    os.path.join(self.proj, cd.DEST_DIR, "capture-x"),
                    os.path.join(self.proj, cd.DEST_DIR, "sub", "dryload-x")):
            with self.assertRaises(SystemExit):
                quiet(cd.main, ["dryload", "--out", bad, "--scratch", self.scratch])
            self.assertFalse(os.path.exists(bad))

    def test_failed_gate_stops_with_no_ruler_and_no_receipt(self):
        real = cd.runtime_gate
        def failing(pin):
            g = real(pin)
            g["verdicts"]["same_container"] = False
            g["pass"] = False
            return g
        cd.runtime_gate = failing
        try:
            code, out = self.dryload()
        finally:
            cd.runtime_gate = real
        self.assertEqual(code, cd.EXIT_STOP, out)
        self.assertEqual(out["result"], "STOP")
        for tag in ("onset90", "onset80"):
            self.assertFalse(os.path.exists(os.path.join(self.out, tag)))
        self.assertFalse(os.path.exists(os.path.join(self.out, "dryload_receipt.json")))
        self.assertTrue(os.path.exists(os.path.join(self.out, cd.INCOMPLETE_NAME)))

    def test_delay_in_completion_publication_is_incomplete(self):
        real = cd._listing
        def slow(*a, **k):
            time.sleep(3)
            return real(*a, **k)
        cd._listing = slow
        try:
            code, out = self.dryload(budget_seconds=2.0)
        finally:
            cd._listing = real
        self.assertEqual(code, cd.EXIT_INCOMPLETE, out)
        self.assertFalse(os.path.exists(os.path.join(self.out, "onset90", cd.COMPLETION_NAME)))
        self.assertFalse(os.path.exists(os.path.join(self.out, "dryload_receipt.json")))

    def test_overrun_after_receipt_staging_rejects_everything(self):
        real = cd.write_completion
        calls = []
        def then_timeout(*a, **k):
            r = real(*a, **k)
            calls.append(r)
            if len(calls) == 2:                  # both completions published, then the timer fires
                raise cd.CommandTimeout("synthetic overrun after publication")
            return r
        cd.write_completion = then_timeout
        try:
            code, out = self.dryload()
        finally:
            cd.write_completion = real
        self.assertEqual(code, cd.EXIT_INCOMPLETE, out)
        for tag in ("onset90", "onset80"):
            self.assertFalse(os.path.exists(os.path.join(self.out, tag, cd.COMPLETION_NAME)))
            self.assertTrue(os.path.exists(os.path.join(self.out, tag, cd.REJECTED_NAME)))
        self.assertFalse(os.path.exists(os.path.join(self.out, "dryload_receipt.json")))

    def test_refuses_scratch_inside_project_root(self):
        with self.assertRaises(SystemExit):
            quiet(cd.main, ["dryload", "--out", self.out, "--scratch", os.path.join(self.proj, "s")])

    def test_floor_is_enforced(self):
        cd.TWO_RULER_FLOOR = 1 << 62
        code, out = self.dryload()
        self.assertEqual(code, cd.EXIT_STOP)
        self.assertFalse(os.path.exists(self.out))

    def test_refuses_existing_out(self):
        os.makedirs(self.out)
        with self.assertRaises(FileExistsError):
            self.dryload()

    def test_overrun_is_incomplete_with_no_receipt(self):
        code, out = self.dryload(budget_seconds=0.0)
        self.assertEqual(code, cd.EXIT_INCOMPLETE)
        self.assertFalse(os.path.exists(os.path.join(self.out, "dryload_receipt.json")))
        for tag in ("onset90", "onset80"):
            self.assertFalse(os.path.exists(os.path.join(self.out, tag, cd.COMPLETION_NAME)))


class TestStage(Env):
    def test_stage_copies_rehashes_and_verifies(self):
        code, out = self.dryload()
        self.assertEqual(code, 0, out)
        csha = out["rulers"]["onset90"]["completion_sha256"]
        to = os.path.join(self.tmp, "upload", "onset90")
        code, plan = quiet(cd.main, ["stage", "--ruler-dir", os.path.join(self.out, "onset90"),
                                     "--expect-completion-sha256", csha, "--to", to])
        self.assertEqual(code, 0, plan)
        self.assertEqual(plan["staged_bundle"], "BUNDLE VERIFIED")
        full = json.load(open(to + ".upload_plan.json"))
        self.assertEqual(full["upload_count"], len(full["upload_files"]))
        self.assertEqual(full["upload_files"][0], cd.COMPLETION_NAME)
        # the staged folder is what Duet would download
        self.assertEqual(quiet(rv.main, ["verify-bundle", "--dir", to, "--expect-completion-sha256", csha,
                                         "--contract", self.contract_file()])[0], 0)

    def contract_file(self):
        p = os.path.join(self.tmp, "small_contract.json")
        json.dump(SMALL_CONTRACT, open(p, "w"))
        return p

    def test_stage_refuses_wrong_digest_and_project_path(self):
        code, out = self.dryload()
        ruler = os.path.join(self.out, "onset90")
        with self.assertRaises(SystemExit):
            quiet(cd.main, ["stage", "--ruler-dir", ruler, "--expect-completion-sha256", "0" * 64,
                            "--to", os.path.join(self.tmp, "u")])
        csha = out["rulers"]["onset90"]["completion_sha256"]
        with self.assertRaises(SystemExit):
            quiet(cd.main, ["stage", "--ruler-dir", ruler, "--expect-completion-sha256", csha,
                            "--to", os.path.join(self.proj, "u")])


class TestCaptureCommand(Env):
    """The capture command end to end with a synthetic stand-in source (never the engine)."""

    def setUp(self):
        super().setUp()
        src = os.path.join(self.tmp, "fake_source.py")
        open(src, "w").write(FAKE_SOURCE)
        cd.CAPTURE_SOURCE, cd.CAPTURE_SOURCE_SHA256 = src, cd.sha256_file(src)
        cd.T_END = N_SMALL * cd.DT
        rng = np.random.default_rng(5)
        arrs = {k: rng.standard_normal(900) for k in ("t0_s", "t0_d", "t0_ps", "t0_pd")}
        self.npz = os.path.join(self.tmp, "init.npz")
        np.savez(self.npz, **arrs)
        cd.NPZ_SHA256 = cd.sha256_file(self.npz)
        cd.T0_SHA256 = {k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in arrs.items()}
        code, self.dl = self.dryload()
        self.assertEqual(code, 0, self.dl)
        self.pin = os.path.join(self.out, "runtime_pin.json")
        self.cap_out = os.path.join(self.proj, cd.DEST_DIR, "capture-test")
        self.cap_scratch = os.path.join(self.tmp, "cap_scratch")

    def capture(self, onset, sha=None, **kw):
        return quiet(cd.main, ["capture", "--onset", onset, "--pin", self.pin, "--expect-pin-sha256",
                               sha or self.dl["pin_sha256"], "--npz", self.npz, "--out", self.cap_out,
                               "--scratch", self.cap_scratch], **kw)

    def test_capture_completes_and_bundle_verifies(self):
        code, out = self.capture("90")
        self.assertEqual(code, 0, out)
        ok, bad, _ = rv.verify_bundle(os.path.join(self.cap_out, "onset90"), out["completion_sha256"],
                                      SMALL_CONTRACT)
        self.assertTrue(ok, bad)

    def test_no_retry_for_the_same_ruler(self):
        self.assertEqual(self.capture("90")[0], 0)
        shutil.rmtree(os.path.join(self.cap_out, "onset90"))
        shutil.rmtree(os.path.join(self.cap_scratch, "onset90"))
        with self.assertRaises(SystemExit):
            self.capture("90")

    def test_wrong_recorded_digest_stops_before_step_0(self):
        with self.assertRaises(SystemExit):
            self.capture("90", sha="0" * 64)
        self.assertFalse(os.path.exists(os.path.join(self.cap_out, "onset90")))

    def test_delay_in_capture_completion_publication_is_incomplete(self):
        real = cd._listing
        def slow(*a, **k):
            time.sleep(3)
            return real(*a, **k)
        cd._listing = slow
        try:
            code, out = self.capture("90", budget_seconds=2.0)
        finally:
            cd._listing = real
        self.assertEqual(code, cd.EXIT_INCOMPLETE, out)
        folder = os.path.join(self.cap_out, "onset90")
        self.assertTrue(os.path.exists(os.path.join(folder, cd.INCOMPLETE_NAME)))
        self.assertFalse(os.path.exists(os.path.join(folder, cd.COMPLETION_NAME)))

    def test_overrun_right_after_capture_publication_rejects_the_receipt(self):
        real = cd.write_completion
        def then_timeout(*a, **k):
            real(*a, **k)
            raise cd.CommandTimeout("synthetic overrun after publication")
        cd.write_completion = then_timeout
        try:
            code, out = self.capture("90")
        finally:
            cd.write_completion = real
        self.assertEqual(code, cd.EXIT_INCOMPLETE, out)
        folder = os.path.join(self.cap_out, "onset90")
        self.assertFalse(os.path.exists(os.path.join(folder, cd.COMPLETION_NAME)))
        self.assertTrue(os.path.exists(os.path.join(folder, cd.REJECTED_NAME)))
        self.assertTrue(os.path.exists(os.path.join(folder, cd.INCOMPLETE_NAME)))

    def test_overrun_covering_the_whole_command_is_incomplete(self):
        code, out = self.capture("80", budget_seconds=1.0)       # the fake 80 sleeps 5 s
        self.assertEqual(code, cd.EXIT_INCOMPLETE, out)
        folder = os.path.join(self.cap_out, "onset80")
        self.assertTrue(os.path.exists(os.path.join(folder, cd.INCOMPLETE_NAME)))
        self.assertFalse(os.path.exists(os.path.join(folder, cd.COMPLETION_NAME)))
        with self.assertRaises(SystemExit):                       # attempt used: no retry
            self.capture("80")


if __name__ == "__main__":
    unittest.main()
