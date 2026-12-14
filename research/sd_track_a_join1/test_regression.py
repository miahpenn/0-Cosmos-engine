import math
from pathlib import Path
import tempfile
import unittest

from research.sd_track_a_join1 import audit, table


class JoinRegression(unittest.TestCase):
    def test_old_region_exact_and_old_domain(self):
        old,_=table._inputs()
        for j in (84.,90.38,90.405,90.43,95.):
            for u in (.98,1.,1.0144,1.02):
                self.assertEqual(table.family(j,u),old(j,u))
        with self.assertRaises(ValueError):
            table.family(80.,1.02)

    def test_exact_seam_and_right_nodes(self):
        old,ends=table._inputs()
        for j in (table.J_LO,90.405,table.J_HI):
            self.assertEqual(table._cell(j,table.U_SEAM,old,ends),old(j,table.U_SEAM))
        for j,expected in zip((table.J_LO,table.J_HI),ends,strict=True):
            for x,y in zip(table.family(j,1.03),expected,strict=True):
                self.assertTrue(math.isclose(x,y,rel_tol=1e-12))

    def test_near_seam_and_derivatives(self):
        h=1e-5
        for j in (90.39,90.405,90.42):
            at=table.family(j,1.02)
            just=table.family(j,math.nextafter(1.02,math.inf))
            self.assertTrue(all(math.isclose(x,y,rel_tol=1e-12) for x,y in zip(at,just)))
            for u in (1.02,1.0225,1.025,1.0275):
                _,w,eu,P=table.family(j,u)
                ej=(table.family(j+h,u)[0]-table.family(j-h,u)[0])/(2*h)
                e_u=(table.family(j,u+h)[0]-table.family(j,u-h)[0])/(2*h)
                self.assertTrue(math.isclose(w,ej,rel_tol=1e-6))
                self.assertTrue(math.isclose(eu,e_u,rel_tol=1e-6))
                self.assertGreater(P,0.)

    def test_fail_closed(self):
        for args in ((90.3799,1.021),(90.4301,1.021),(90.4,1.0301),(90.4,.979),
                     (90.4,float("nan")),(float("inf"),1.03),(True,1.03)):
            with self.subTest(args=args),self.assertRaises(ValueError):
                table.family(*args)
        with tempfile.TemporaryDirectory() as t:
            bad=Path(t)/"archive"
            bad.write_bytes(b"wrong bytes")
            with self.assertRaises(ValueError):
                audit.pin(bad,audit.ARCHIVES[0])
            with self.assertRaises(ValueError):
                table._verified_bytes(bad,table.PINS[table.HERE/"right.json"])

    def test_ratio_is_signed_and_must_be_resolved(self):
        x=audit.interval([-8.000001,-8.000001,-8.,-7.99],1.)
        y=audit.interval([-2.,-2.,-2.,-2.],1.)
        v,lo,hi=audit.divide(x,y)
        self.assertAlmostEqual(v,3.995)
        self.assertLess(lo,4)
        self.assertGreater(hi,4)
        with self.assertRaises(ValueError):
            audit.divide((1.,.1),(.1,.1))
        with self.assertRaises(ValueError):
            audit.interval([0.,0.,.01,-.01],1.)


if __name__=="__main__":
    unittest.main()
