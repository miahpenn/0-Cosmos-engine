"""Zero-time tests; run against a detached archive engine with the review patch applied."""
from fractions import Fraction as F
from types import SimpleNamespace
from unittest.mock import patch
import unittest
import numpy as np
from engine import lattice_wall as wall

class TestWallFaceClock(unittest.TestCase):
    def setup_grid(self, clock):
        return wall.LatticeNativeWallGrid(24, 12.0, clock=clock)

    def test_exact_rational_face_moments(self):
        xs=[F(-i,2) for i in (1,3,5,7)]
        ws=[F(i,2816) for i in (3675,-1225,441,-75)]
        self.assertEqual([sum(w*x**k for x,w in zip(xs,ws)) for k in (0,2,3,4)],[1,0,0,0])

    def test_manufactured_through_entry(self):
        grid=self.setup_grid(wall.W1_FACE_CLOCK)
        s=grid.centers-12.
        g=SimpleNamespace(**{k:np.ones(24) for k in ('a','b','Aa','Lambda')})
        for c,d in ((0,0),(.0002,0),(.0002,.00003)):
            u=1.4+.004*s*s+c*s**3+d*s**4
            with patch.object(wall,'wall_lapse_shape',return_value=(u,np.full(24,.6),np.ones(24),24.)):
                a,k=wall.solve_wall_lapse(grid,g,None,None)
                np.testing.assert_allclose(k,1/1.4,rtol=4e-16)
                np.testing.assert_allclose(wall.w1_face_lapse(a),1,rtol=4e-16)
                np.testing.assert_allclose(wall.w1_face_proper_time_rate([8.,-4.,0.],u),np.array([8.,-4.,0.])/1.4,rtol=4e-16)
                old,legacy_k=wall.solve_wall_lapse(self.setup_grid('i'),g,None,None)
                self.assertEqual(legacy_k,1./u[-1])
                np.testing.assert_array_equal(old,legacy_k*u)
                self.assertGreater(abs(wall.w1_face_lapse(old)-1),1e-4)
                alt,alt_k=wall.solve_wall_lapse(self.setup_grid('ii'),g,None,None)
                self.assertEqual(alt_k,np.sum(np.full(24,.6))/24.)
                np.testing.assert_array_equal(alt,alt_k*u)

    def test_constant_source_actual_solve(self):
        grid=self.setup_grid(wall.W1_FACE_CLOCK)
        n=grid.n
        g=SimpleNamespace(a=np.ones(n), b=np.ones(n), X=np.ones(n), K=.3, Aa=np.zeros(n), Lambda=np.zeros(n))
        with patch.object(wall,'total_matter_projection',return_value={k:np.zeros(n) for k in ('rho','pr','pt')}):
            a,k=wall.solve_wall_lapse(grid,g,None,None)
        np.testing.assert_allclose(k,.03,atol=4e-15,rtol=0)
        np.testing.assert_allclose(a,1,atol=4e-14,rtol=0)

    def test_bad_face_fails_closed(self):
        for u in ([1.,1.,1.], [1.,np.nan,1.,1.], [1.,1.,100.,1.], np.ones((4,1))):
            with self.assertRaises(ValueError):
                wall.w1_face_lapse(u)

if __name__=='__main__': unittest.main(verbosity=2)
