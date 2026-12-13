"""Independent scalar binary64 controls on a static raw-zero manufactured state."""
from fractions import Fraction as F
from struct import pack
from unittest import TestCase
from unittest.mock import patch
import unittest
H = F(0.025)

tiny=float.fromhex('0x0.0000000000001p-1022')
def bits(x):return pack('>d',x).hex()
def force0(i):
    # D equation on a constant raw-zero field, independent of a stored cache.
    d=s=0.0
    r=lambda n:(n+0.5)*0.05
    left=r(i-1)*d if i else -(r(0)*d)
    lap=((r(i+1)*d-2*(r(i)*d))+left)/(0.05**2)/r(i)
    return lap-((-d+((1.5*s)*s)*d)+0.5*d**3)-0.0*0.0

class Local(TestCase):
    def test_zero(self):
        self.assertEqual(bits(tiny),'0000000000000001')
        self.assertEqual(bits(tiny+tiny),'0000000000000002')
        self.assertEqual(bits(0.0125*tiny),'0000000000000000')
        for i in range(802):self.assertEqual(bits(force0(i)),bits(0.0))
    def test_threshold(self):
        # Exact represented h/2 is just above 1/80.
        self.assertTrue(39*H/2 < F(1,2) < 40*H/2)
        for k in range(1,41):
            fault=k*tiny
            self.assertEqual(int(bits(fault),16),k)
            self.assertEqual(int(bits(0.0125*fault),16),int(k==40))
        self.assertEqual(int(bits(0.0125*(40*tiny)+0.0125*(40*tiny)),16),2)
