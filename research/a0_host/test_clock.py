"""Manufactured Q1 clock cases. No receipt reader or external inputs."""
import unittest
from unittest.mock import patch

from . import clock
from .clock import F, H, project, scan, assess, windows, UNKNOWN


class Clock(unittest.TestCase):
    def test_projection(self):
        x = [1e100, -1e99, 5e-324] + [0.1]*97
        self.assertEqual(project(x), sum(F(v)*(2*i+1)**2 for i,v in enumerate(x))/1333300)
        self.assertEqual(project([1.]*100), 1)

    def test_same_sign_hidden_pair(self):
        # (u-1/4)(u-3/4) has one rising and one falling root.
        rows = [(1,0),(F(3,16),-40),(F(3,16),40),(1,0)]
        roots, issues = scan(rows, 0, 1)
        self.assertEqual(issues, [])
        self.assertEqual([x[1] for x in roots], [3*H/4])

    def test_three_roots(self):
        rows = [(1,0),(-F(3,32),F(11,16)/H),(F(3,32),F(11,16)/H),(1,0)]
        self.assertEqual([x[1] for x in scan(rows,0,1)[0]], [H/4,3*H/4])

    def test_non_dyadic(self):
        roots, issues = scan([(1,0),(-1,120),(2,120),(3,120)],0,1)
        _, a,b,p = roots[0]
        self.assertTrue(a < H/3 < b and p == 120 and not issues)

    def test_stationary(self):
        for rows in ([(1,0),(1,-160),(1,160),(1,0)], [(0,0)]*4):
            self.assertTrue(scan(rows,0,1)[1])

    def test_guards_and_expected(self):
        rows = [(0,40*(-1)**i) for i in range(-1,6)]
        expected = windows(dict(anchor=["-1/20"]*2,period=["1/20"]*2),0,4)
        result = assess(rows,expected,0,4)
        self.assertEqual(len(result["audit"]),6)
        self.assertEqual(result["audit"][-1]["closed_endpoint"]["root_ids"],[2])
        for guard in (result["audit"][0],result["audit"][-1]):
            self.assertEqual(guard["status"],"GUARD_ONLY")
            self.assertEqual(guard["use"],"two-sided direction")
        self.assertEqual(result["structure"],"CERTIFIED")
        self.assertEqual(result["period_line"],"WITHIN")
        self.assertEqual(result["reconstruction_quarter_times"][0],(H/2,H/2))
        self.assertEqual(result["quarter_times"],[])
        for bad in (None,expected[:-1],expected+[expected[-1]],[(1,-1,-1)]+expected[1:]):
            data = assess(rows,bad,0,4)
            self.assertEqual(data["structure"],UNKNOWN)
            self.assertFalse(data["quarter_times"])

    def test_period_outside(self):
        rows = [(0,p) for p in (-1,1,-1,1,-1)] + [(-1,0),(0,1),(1,0)]
        self.assertEqual(assess(rows,[(i,t*H,t*H) for i,t in enumerate([0,2,5])],
                                0,5)["period_line"],"OUTSIDE")

    def test_windows_abstain(self):
        for a,p in ((["-2","-1"],["3/2"]*2), (["-1"]*2,["2","3"]),
                    (["-1"]*2,["3","4"])):
            with self.assertRaises(ValueError):
                windows(dict(anchor=a,period=p),0,100 if p[0]=="3" else 400)

    def test_note3_no_anchor(self):
        rows = [(0,40*(-1)**i) for i in range(-1,6)]
        result = assess(rows,None,0,4)
        self.assertEqual(result["structure"],UNKNOWN)
        self.assertEqual(result["period_line"],"WITHIN")
        self.assertEqual(result["quarter_times"],[])
        self.assertEqual(assess(rows[:5],None,0,2)["period_line"],UNKNOWN)
        rows[2] = (0,0)
        ambiguous = assess(rows,None,0,4)
        self.assertGreaterEqual(len(ambiguous["periods"]),2)
        self.assertFalse(ambiguous["scan_clear"])
        self.assertEqual(ambiguous["period_line"],UNKNOWN)

    def test_note3_outside(self):
        rows = [(0,p) for p in (-1,1,-1,1,-1)] + [(-1,0),(0,1),(1,0)]
        result = assess(rows,None,0,5)
        self.assertEqual(result["period_line"],"OUTSIDE")
        self.assertEqual(result["structure"],UNKNOWN)
        self.assertFalse(result["quarter_times"])

    def test_mismatched_prior(self):
        rows = [(0,40*(-1)**i) for i in range(-1,8)]
        result = assess(rows,[],0,6)
        self.assertEqual(result["period_comparisons"],2)
        self.assertEqual(result["period_line"],"WITHIN")
        self.assertEqual(result["structure"],UNKNOWN)
        self.assertFalse(result["quarter_times"])
        self.assertEqual(result["width_line"],UNKNOWN)
        self.assertEqual(result["reconstruction_width_line"],"WITHIN")
        self.assertEqual(assess(rows[:5],None,0,2)["period_comparisons"],0)
        rows[2] = (0,0)
        self.assertEqual(assess(rows,None,0,6)["period_comparisons"],0)

    def test_bad_design(self):
        for spec in ({},dict(anchor=["-1"]*2),dict(anchor=["-1"]*2,period=["1/0","2"])):
            with self.assertRaises(ValueError):
                windows(spec,0,100)

    def test_guard_interior_excluded(self):
        # Both guards go from -1 to +1 with constant positive speed.
        rows = [(-1,80),(1,80),(-1,80),(1,80)]
        audit = []
        self.assertEqual(scan(rows,0,1,audit),([],[]))
        self.assertEqual([audit[i]["use"] for i in (0,2)],["unused"]*2)
        self.assertEqual(audit[1]["disposition"],"EXCLUDED")

    def test_period_thresholds(self):
        for edge in (F(99,100), F(101,100)):
            for radius,status in ((0,"WITHIN"),(F(1,10000),UNKNOWN)):
                t = 1+edge
                roots = [(0,F(0),F(0),1),(40,F(1),F(1),1),(79,t-radius,t+radius,1)]
                with patch.object(clock,"scan",return_value=(roots,[])):
                    result = assess([(F(0),1)]*103,[(1,0,0),(2,1,1),(3,t-1,t+1)],0,100)
                    self.assertEqual(result["period_line"],status)
