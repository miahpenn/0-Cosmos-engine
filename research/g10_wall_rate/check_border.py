"""Exact algebra only. No engine import and no numerical evolution."""
from fractions import Fraction as F
from unittest import TestCase,main

def solve(matrix,b):
    n=len(b)
    a=[list(map(F,row))+[F(t)] for row,t in zip(matrix,b)]
    for j in range(n):
        pivot=next((i for i in range(j,n) if a[i][j]),None)
        if pivot is None:raise ValueError('singular')
        a[j],a[pivot]=a[pivot],a[j]
        a[j]=[x/a[j][j] for x in a[j]]
        for i in range(n):
            if i!=j:a[i]=[x-a[i][j]*y for x,y in zip(a[i],a[j])]
    return tuple(row[-1] for row in a)

def norm_inverse(A):
    cols=[solve(A,[int(i==j) for i in range(len(A))]) for j in range(len(A))]
    return max(sum(map(abs,row)) for row in zip(*cols))

def blocks(s):
    t=F(1,2)+s
    A=[[t,-1],[-1,2]]
    W=[[t,-1,-1],[-1,2,-1],[0,1,0]]
    N=[[t,-1,0],[-1,2,-1],[F(1,4),F(3,4),0]]
    return A,W,N

class Check(TestCase):
    def test_continuation(self):
        for k in range(-8,9):
            s=F(k,64)
            A,W,N=blocks(s)
            x,y,rate=solve(W,[0,0,1])
            self.assertEqual((x,y,rate),(3/(F(3,2)+s),1,2*s/(F(3,2)+s)))
            self.assertTrue(x>0 and y>0)
            if k:
                self.assertEqual(solve(A,[1,1]),(x/rate,y/rate))
            else:
                with self.assertRaises(ValueError):solve(A,[1,1])
            if k in (-8,0,8):print('wall s,x,y,rate',*map(str,(s,x,y,rate)))
    def test_flux(self):
        for k in range(-8,9):
            s=F(k,64)
            A,W,N=blocks(s)
            rate=(F(1,2)+s)/2
            x,y,f=solve(N,[rate,rate,1])
            self.assertEqual(x+3*y,4)
            self.assertEqual((s-F(1,2))*x+y-f,2*rate)
            self.assertTrue(x>0 and y>0 and f!=0)
            wall=solve(W,[0,0,1])
            correction=solve(W,[0,f/y,0])
            self.assertEqual((x/y,1,rate/y),tuple(a+b for a,b in zip(wall,correction)))
            if k==0:self.assertEqual((x,y,rate,f),(F(19,10),F(7,10),F(1,4),-F(3,4)))
            # A compatible incoming pair with zero flux does agree after rescaling.
            scale=(wall[0]+3*wall[1])/4
            self.assertEqual(solve(N,[wall[2]/scale]*2+[1]),(wall[0]/scale,1/scale,0))
    def test_uniform_bound(self):
        _,W,_=blocks(F(0))
        M=norm_inverse(W)
        self.assertLess(M/8,1)
        bound=M/(1-M/8)
        print('||W0^-1||inf',M,'uniform inverse upper',bound)
        for k in range(-8,9):
            _,B,_=blocks(F(k,64))
            self.assertLessEqual(norm_inverse(B),bound)
    def test_pairings(self):
        # Left source pairing and right normalization pairing must both survive.
        for B in ([[F(1,2),-1,-1],[-1,2,2],[0,1,0]],
                  [[F(1,2),-1,-1],[-1,2,-1],[1,-2,0]]):
            with self.assertRaises(ValueError):solve(B,[0,0,1])
if __name__=='__main__':main(verbosity=2)
