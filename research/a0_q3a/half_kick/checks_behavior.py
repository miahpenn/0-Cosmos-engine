"""Behavioral preflight for the synthetic stage test. No capture or engine input."""
import struct, operator, sys, unittest
from fractions import Fraction as F
def value(n):return struct.unpack('>d',n.to_bytes(8,'big'))[0]
def word(x):return int.from_bytes(struct.pack('>d',x),'big')
ONE=0x3ff0000000000000
HALF_ULP=0x3ca0000000000000
MIN=1<<52
B=0x3f8999999999999a
NEG=1<<63
# Positive and negative ties, subnormal input with normal output, normal inputs
# with subnormal output, then the actual half-kick threshold and signed zero.
CASES=[
 ('even_down','add',ONE,HALF_ULP,ONE),
 ('even_up','add',ONE+1,HALF_ULP,ONE+2),
 ('negative_down','add',NEG+ONE,NEG+HALF_ULP,NEG+ONE),
 ('negative_up','add',NEG+ONE+1,NEG+HALF_ULP,NEG+ONE+2),
 ('consume_tiny','mul',1,0x4330000000000000,MIN),
 ('produce_tiny','mul',MIN,0x3fe0000000000000,MIN//2),
 ('half39','mul',B,39,0),('half40','mul',B,40,1),
 ('minus_zero','mul',B,NEG,NEG),('plus_zero','add',NEG,0,0)]
def check(label,actual,expected):
    if type(actual)!=int or actual!=expected:raise ValueError((label,actual,expected))
def scalar():
    for name,op,a,b,c in CASES:
        answer={'add':operator.add,'mul':operator.mul}[op](value(a),value(b))
        check(name,word(answer),c)
class Checks(unittest.TestCase):
    def test_scalar(self):scalar()
    def test_expected(self):
        self.assertEqual(word(.0125),B)
        for name,op,a,b,c in CASES:
            if name=='minus_zero':continue
            result={'add':operator.add,'mul':operator.mul}[op](F(value(a)),F(value(b)))
            self.assertEqual(word(float(result)),c)
    def test_faults(self):
        for name,op,a,b,c in CASES:
            for mask in (1,NEG):
                with self.assertRaises(ValueError):check(name,c^mask,c)
        for i in (4,5,7):
            with self.assertRaises(ValueError):check(CASES[i][0],0,CASES[i][4])
if __name__=='__main__':unittest.main(verbosity=2)
