import copy
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from research.g11_host_clock.readout import readout, ReadoutError


def fixture(count=43, *, step=math.tau/16, phase0=-.2, slope=.02):
    rows = []
    for i in range(count):
        phase = phase0 + i*step
        rows.append(dict(phase=phase, phase_resolved=True,
                         t=10+i*.2, tau_centre=20+phase/2,
                         tau_wall=30+phase/.8,
                         ln_proper_volume=3*(1+slope*phase)))
    return dict(schema="g11-host-clock/1", samples=rows,
                sources=dict(volume="manufactured #621-style diagnostic",
                             phase="manufactured exact unwrapped phase",
                             centre_clock="manufactured centre proper time",
                             wall_clock="manufactured wall proper time"))


class HostClockTest(unittest.TestCase):
    def test_ratios_and_partial_ends(self):
        result = readout(fixture())
        self.assertEqual(result["phase_range_used"], [0, 2*math.tau])
        self.assertEqual([c["cycle"] for c in result["cycles"]], [0, 1])
        for c in result["cycles"]:
            self.assertAlmostEqual(c["delta_volume_efolds"], .02*math.tau, places=14)
            self.assertAlmostEqual(c["expansion_per_radian"], .02, places=14)
            self.assertAlmostEqual(c["centre_to_wall_elapsed_ratio"], .4, places=14)
            self.assertAlmostEqual(c["omega_centre_mean"], 2, places=14)
            self.assertAlmostEqual(c["H_volume_wall_mean"], .016, places=14)
            self.assertAlmostEqual(c["H_volume_wall_mean"] /
                                   (c["omega_centre_mean"]*c["centre_to_wall_elapsed_ratio"]),
                                   c["expansion_per_radian"], places=14)

    def test_time_relabelling_and_old_efolds_do_not_enter(self):
        record = fixture()
        result = readout(record)
        for row in record["samples"]:
            row.update(t=row["t"]**2, e_folds=9e9, H_eff=8e8, H_cell=7e7)
        self.assertEqual(readout(record), result)

    def test_contraction_sign(self):
        for c in readout(fixture(slope=-.01))["cycles"]:
            self.assertLess(c["delta_volume_efolds"], 0)

    def test_static_volume(self):
        self.assertTrue(all(c["delta_volume_efolds"] == 0
                            for c in readout(fixture(slope=0))["cycles"]))

    def test_no_complete_cycle(self):
        self.assertEqual(readout(fixture(count=10))["status"], "no_complete_cycle")

    def test_crossings_exact_on_samples(self):
        out = readout(fixture(33, phase0=0))
        self.assertEqual(out["phase_range_used"], [0, 2*math.tau])

    def test_quadratic_interpolation_refines(self):
        err = []
        for n in (8, 16, 32):
            step = math.tau/n
            x = fixture(2*n+3, step=step, phase0=-step/3)
            for row in x["samples"]:
                p = row["phase"]
                row["ln_proper_volume"] = 3*(p*p+p**4/1000)
            got = readout(x)["cycles"][-1]["delta_volume_efolds"]
            a,b = math.tau,2*math.tau
            exact = b*b+b**4/1000-(a*a+a**4/1000)
            err.append(abs(got-exact))
        for a,b in zip(err,err[1:]):
            self.assertTrue(3.7 < a/b < 4.3, err)

    def test_refuses_unqualified_and_discontinuous_inputs(self):
        source = fixture()
        alterations = (
            {"phase_resolved": False},
            {"phase_resolved": 1},
            {"phase": source["samples"][0]["phase"]},
            {"phase": source["samples"][0]["phase"]+math.pi},
            {"tau_wall": source["samples"][0]["tau_wall"]},
            {"tau_centre": float("nan")},
            {"ln_proper_volume": True},
        )
        for updates in alterations:
            bad = copy.deepcopy(source)
            bad["samples"][1].update(updates)
            with self.subTest(updates=updates), self.assertRaises(ReadoutError):
                readout(bad)
        for key in ("tau_centre", "tau_wall", "ln_proper_volume"):
            bad = copy.deepcopy(source)
            del bad["samples"][1][key]
            with self.subTest(key=key), self.assertRaises(ReadoutError):
                readout(bad)
        del source["sources"]["phase"]
        with self.assertRaises(ReadoutError):
            readout(source)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"record.json"
            path.write_text(json.dumps(fixture()))
            cmd = [sys.executable, "-B", "-m", "research.g11_host_clock.readout", str(path)]
            got = subprocess.run(cmd, check=True, capture_output=True, text=True)
            self.assertEqual(len(json.loads(got.stdout)["cycles"]), 2)
            path.write_text("{}")
            bad = subprocess.run(cmd, check=False, capture_output=True, text=True)
            self.assertEqual(bad.returncode, 2)
            self.assertEqual(bad.stdout, "")


if __name__ == "__main__":
    unittest.main()
