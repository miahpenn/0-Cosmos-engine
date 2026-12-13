import unittest,struct
from fractions import Fraction as F
from words import EXPECTED,check_words
def bits(x):return int.from_bytes(struct.pack('>d',x),'big')
def value(w):return struct.unpack('>d',w.to_bytes(8,'big'))[0]
class Words(unittest.TestCase):
    def test_exact(self):
        for j in (300,800):
            for word in EXPECTED:
                p,out=[[[0]*802 for _ in range(2)] for _ in range(2)]
                x=float(F(.0125)*F(value(word)))
                p[1][j]=bits(x)
                out[1][j]=bits(x+x)
                check_words(word,j,p,out)
                for grid in (p,out):
                    for f,i,mask in ((1,j,1),(1,j,1<<63),(0,j,1),(1,801,1<<63)):
                        grid[f][i]^=mask
                        with self.assertRaises(AssertionError):check_words(word,j,p,out)
                        grid[f][i]^=mask
    def test_nonzero_is_insufficient(self):
        p=[[0]*802 for _ in range(2)]
        p[1][300]=1
        with self.assertRaises(AssertionError):check_words(40,300,p,p)
if __name__=='__main__':unittest.main()
