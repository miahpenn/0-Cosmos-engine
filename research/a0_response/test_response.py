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
            m = dict(schema="a0-response-1", v9=pr.V9, evo=pr.EVO, dt=.025, dr=.05,
                     onset=90, boundary="outgoing_d", start_tick=8, ticks=3,
                     orientation=1, brackets=[9], amplitude=.006,
                     launch="add_full_velocity_force_difference")
            host = np.zeros((3, 4, pr.N))
            host[:, 0] = np.array([-.0375, -.0125, .0125])[:, None]
            host[:, 1] = np.sqrt(2)
            host[:, 2] = 1
            seed = np.zeros((2, pr.N))
            seed[0, 0] = 1
            for name, data in dict(trajectory=host, seed=seed, clock=seed[0],
                                   profile=seed[0], metric=np.eye(2)).items():
                m[name+"_sha256"] = save(name+".npy", data)
            proof = dict(m, status="QUALIFIED", **{f"Q{i}": "PASS" for i in range(1, 7)})
            def run():
                m["qualification_sha256"] = save("qualification.json", proof)
                return pr.predict(root, save("manifest.json", m))
            result = run()
            self.assertAlmostEqual(result["returns"][0]["time"], 9.5*.025)
            self.assertEqual(result["g3"], "UNSCORED")
            proof["Q5"] = "OPEN"
            with self.assertRaises(ValueError):
                run()
            proof["Q5"] = "PASS"
            host[0, 0, 0] = 0
            save("trajectory.npy", host)
            with self.assertRaises(ValueError):
                run()


if __name__ == "__main__":
    unittest.main()
