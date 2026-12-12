"""Manufactured polynomial identities only. No engine, archive or host runs."""
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

import predictor as pr


class ResponseTests(unittest.TestCase):
    def test_cached_polynomial(self):
        # Degree <=54 after three cubic force evaluations. 64 roots avoid aliasing.
        rng = np.random.default_rng(735)
        n = 9
        base, other, final = rng.normal(size=(3, 2, n))
        q, p = rng.normal(size=(2, 2, 2, n))
        d, h = .05, .025
        r = (np.arange(n)+.5)*d
        for boundary in ("fixed", "outgoing_d"):
            grid = pr.Grid(.12, boundary, n)
            grid.sigma = np.linspace(0, .3, n)
            acc = grid.force(base, q, p)
            q1, p1, acc1 = grid.step(other, q, p, acc)
            q2, p2, acc2 = grid.step(final, q1, p1, acc1)

            def nonlinear(x, v):
                s, g = x
                u = x*r
                left = np.column_stack((-u[:, 0], u[:, :-1]))
                ghost = np.array([0, (r[-1]+d)*np.sqrt(2)], complex)
                if boundary == "outgoing_d":
                    omega = 2*1.8995
                    theta = np.arccos(1-d*d/2*((2*np.sin(omega*h/2)/h)**2-2))
                    ghost[1] += r[-1]*((g[-1]-np.sqrt(2))*np.cos(theta)
                                      - v[1, -1]*np.sin(theta)*h/np.sin(omega*h))
                right = np.column_stack((u[:, 1:], ghost))
                grad = np.array([s+s*(s*s+3*g*g)/2, -g+g*(3*s*s+g*g)/2])
                return (left+right-2*u)/(r*d*d)-grad-grid.sigma*v

            def sample(z):
                f = z*q[0]+z*z*q[1]
                v = z*p[0]+z*z*p[1]
                a = nonlinear(base+f, v)-nonlinear(base, 0*v)
                for b in (other, final):
                    w = v+h*a/2
                    f = f+h*w
                    a = nonlinear(b+f, w)-nonlinear(b, 0*v)
                    v = w+h*a/2
                return np.stack((f, v, a))
            coeff = np.fft.fft([sample(np.exp(2j*np.pi*i/64)) for i in range(64)], axis=0)/64
            for j in range(2):
                np.testing.assert_allclose(coeff[j+1], [q2[j], p2[j], acc2[j]],
                                           atol=2e-10, rtol=2e-11)

    def test_timing(self):
        # Clock t - h/2 + a + 2a². Profile t² + 3at + 4a².
        def point(t):
            return np.array([[[t-pr.H/2, 1], [t*t, 2*t]],
                             [[1, 0], [3*t, 3]], [[2, 0], [4, 0]]])
        t, t1, t2, y = pr.matched(point(0), point(pr.H), 1)
        np.testing.assert_allclose([t, t1, t2], [.5, -1, -2], atol=1e-12)
        np.testing.assert_allclose(y[1:], [[pr.H/2, 1], [2-2*pr.H, -4]], atol=1e-11)
        with self.assertRaises(ValueError):
            pr.matched(point(0), point(pr.H), -1)

    def test_sponge_and_energy(self):
        for onset in (75, 90):
            grid = pr.Grid(onset, "outgoing_d")
            self.assertTrue(np.all(grid.sigma[:803] == 0))
            self.assertAlmostEqual(grid.sigma[-1], .3*min(1, (119.975-onset)/30)**2)
        out = pr.score(np.array([[1., 0], [2., 0], [-3., 0]]), np.eye(2), .5)
        self.assertEqual(out, dict(odd_energy=.5, host_cross=-.75, even_gain=-.25))

    def test_budget(self):
        result = pr.planning(.0002, .02)
        self.assertAlmostEqual(sum(result["allocations"].values()), result["total"])
        self.assertAlmostEqual(result["gain_over_budget"], 4)
        self.assertAlmostEqual(result["work_after_illustrative_closure"], 6e-6)
        with self.assertRaises(ValueError):
            pr.planning(1, 0)

    def test_scorer_against_shifted_returns(self):
        # Independent evaluation at each exact perturbed return on a cubic profile.
        def point(t):
            return np.array([[[t-.012, 1], [1+t**3, 3*t*t]],
                             [[.3, 0], [2*t, 2]], [[.4, 0], [3, 0]]])
        metric = np.array([[3., .2], [.2, 2.]])
        state = pr.matched(point(0), point(pr.H), 1)[3]
        def energy(z):
            t = .012-.3*z-.4*z*z
            v = np.array([1+t**3+2*z*t+3*z*z, 3*t*t+2*z])
            return .5*v @ metric @ v
        vals = [energy(np.exp(2j*np.pi*i/32)) for i in range(32)]
        self.assertAlmostEqual(pr.score(state, metric, 1.)["even_gain"],
                               (np.fft.fft(vals)/32)[2].real, places=9)

    def test_work(self):
        rng = np.random.default_rng(912)
        host, q, p = rng.normal(size=(3, 2, 2, 5))
        vol = np.arange(1., 6.)
        coeff = pr.powers(host[0], host[1, 0], q, p, vol)
        def sample(z):
            s, d = host[0]+z*q[0]+z*z*q[1]
            ps = host[1, 0]+z*p[0, 0]+z*z*p[1, 0]
            return -1.5*np.sum(vol*s*ps*d*d)
        exact = np.fft.fft([sample(np.exp(2j*np.pi*i/16)) for i in range(16)])/16
        np.testing.assert_allclose([*coeff[:2], sum(coeff[2:])], exact[:3], atol=1e-11)
        left = np.arange(7.)
        right = left + pr.H
        out = pr.work(np.zeros(7), left, right, .4, 2., 3., 1.)
        self.assertAlmostEqual(out["endpoint"], 2*1.01+3*.01+2)
        self.assertAlmostEqual(out["components"]["interference"], .01*4.005)

    def test_idler(self):
        t = np.arange(4000)*.025
        phase = 1.2644*t
        rows = np.column_stack((2*np.cos(phase)+3*np.sin(phase)+7, 3.8*t, 3.8*t-phase))
        out = pr.idler(rows, .006, 0)
        self.assertAlmostEqual(out["phase_rad"], np.arctan2(3, 2))
        self.assertAlmostEqual(out["magnitude"], .006*np.sqrt(13))
        self.assertEqual(pr.idler(np.zeros((10, 3)), .006, 0)["status"], "UNRESOLVED")

    def test_transit_then_ring(self):
        # Independent real oscillator traces. Neither uses the fit's design matrix.
        n, start = 5200, 9701
        t = np.arange(n)*.025
        pump = 3.8*t+.42
        incident = 2.536*t-.12
        free = 1.31*t+.0003*t*t-.7
        x = np.full(n, 120.)
        x[:2000] = 4*np.cos(1.264*t[:2000]+.54-.33)+.25
        x[2200:] = .8*np.cos(free[2200:]+.61)-.2
        rows = np.column_stack((x, pump, incident, free))
        spec = dict(driven=[start, start+2000], free=[start+2200, start+n],
                    phase_floor=1e-10)
        out = pr.split_idler(rows, start, spec, .006)
        for label, amp, angle in (("driven", .024, .33), ("free", .0048, -.61)):
            self.assertAlmostEqual(out[label]["magnitude"], amp, places=12)
            self.assertAlmostEqual(out[label]["phase_rad"], angle, places=12)
        self.assertAlmostEqual(out["free"]["pump_relative_rad"],
                               np.angle(np.exp(1j*(free[3700]+.61-pump[3700]))))
        rows[2200:, 2] += 123*t[2200:]
        self.assertEqual(pr.split_idler(rows, start, spec, .006)["free"], out["free"])
        rows[2200:, 0] = 0.
        self.assertIsNone(pr.split_idler(rows, start, spec, .006)["free"]["phase_rad"])
        with self.assertRaises(ValueError):
            pr.split_idler(rows, start, dict(spec, free=[start+1999, start+n]), .006)

    def test_coverage(self):
        pr.coverage(9999, 4003, 10000, [13500, 13900])
        for args in [(10000, 4003, 10000), (9999, 4002, 10000), (9999, 4003, 11000)]:
            with self.assertRaises(ValueError):
                pr.coverage(*args, [13500, 13900])

    def test_synthetic_reader(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            def save(name, x):
                path = root/name
                if name.endswith(".json"):
                    path.write_text(json.dumps(x))
                else:
                    np.save(path, x)
                return hashlib.sha256(path.read_bytes()).hexdigest()
            (root/"effective.py").write_bytes(b"# manufactured")
            m = dict(schema="a0-response-3", v9=pr.V9, evo=pr.EVO, dt=.025, dr=.05,
                     launch_tick=8, late_ticks=[9, 10], k6=None,
                     effective_sha256=hashlib.sha256(b"# manufactured").hexdigest(),
                     speed_floor=.5, margin=.001, scorer="hermite_derivative_open_v2",
                     face=300, phase_floor=1e-9,
                     onset=90, boundary="outgoing_d", start_tick=7, ticks=4,
                     orientation=1, brackets=[9], amplitude=.006,
                     launch="add_full_velocity_force_difference")
            host = np.zeros((4, 4, pr.N))
            host[:, 0] = np.array([-.0625, -.0375, -.0125, .0125])[:, None]
            host[:, 1] = np.sqrt(2)
            host[:, 2] = 1
            seed = np.zeros((2, pr.N))
            seed[0, 0] = 1
            for name, data in dict(trajectory=host, seed=seed, clock=seed[0], mode=seed[0],
                                   cache=np.ones_like(seed), phases=np.zeros((3, 2)),
                                   profile=seed[0], metric=np.eye(2)).items():
                m[name+"_sha256"] = save(name+".npy", data)
            proof = dict(m, status="QUALIFIED", regulator_free=True,
                         **{f"Q{i}": "PASS" for i in range(7)})
            def run():
                m["qualification_sha256"] = save("qualification.json", proof)
                return pr.predict(root, save("manifest.json", m))
            with self.assertRaises(ValueError):
                run()
            # Only shorten the capture interval for this four-tick parser fixture.
            from unittest.mock import patch
            override = patch.object(pr, "coverage", return_value=None)
            override.start()
            self.addCleanup(override.stop)
            result = run()
            self.assertEqual(result["k6"]["status"], "NOT_REQUESTED")
            self.assertAlmostEqual(result["returns"][0]["time"], 9.5*.025)
            self.assertEqual(result["g3"], "UNSCORED")
            self.assertTrue(result["returns"][0]["local_bracket"])
            self.assertEqual(result["launch"]["arm_cache"][0][0][-1], 1.)
            proof["Q0"] = "OPEN"
            with self.assertRaises(ValueError):
                run()
            proof["Q0"] = "PASS"
            m["speed_floor"] = proof["speed_floor"] = 2.
            self.assertIsNone(run()["returns"][0]["matched"])
            proof["Q5"] = "OPEN"
            with self.assertRaises(ValueError):
                run()
            proof["Q5"] = "PASS"
            host[0, 0, 0] = 0
            save("trajectory.npy", host)
            with self.assertRaises(ValueError):
                run()
            override.stop()
            # Exercise real tick coverage and both fits without the short-fixture override.
            ticks = 4003
            full = np.zeros((ticks, 4, pr.N))
            full[:, 1] = np.sqrt(2)
            full[2:4] = host[2:4]
            t = np.arange(ticks)*pr.H
            tracks = np.column_stack((3.8*t, 2.536*t, 1.264*t+.00001*t*t))
            spec = dict(driven=[10000, 11100], free=[12000, 14000], phase_floor=1e-8,
                        mode_sha256=m["mode_sha256"], phases_sha256=save("phases.npy", tracks))
            m.update(start_tick=9999, launch_tick=10000, ticks=ticks, brackets=[10001],
                     late_ticks=[13500, 13900], speed_floor=.5, k6=spec,
                     trajectory_sha256=save("trajectory.npy", full))
            proof.update(m)
            result = run()
            self.assertEqual(result["k6"]["free"]["reference_tick"], 13000)
            self.assertTrue(result["returns"][0]["local_bracket"])


if __name__ == "__main__":
    unittest.main()
