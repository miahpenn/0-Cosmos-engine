from fixture import assemble,pivots,phi,mesh,lower
from wall import F,dot,matvec,candidate,certify,border,norm,inverse
import unittest,json

def case(n):
    A,D,m,e,v=assemble(n)
    one=[F(1),F(0)]*(n+1)
    assert matvec(A,v)==[0]*len(v) and matvec(D,v)==m
    assert dot(m,one)==F(1,3)
    assert dot(e,v)==1 and dot(m,v)>0
    assert min(pivots(D))>0
    assert pivots(A)[-1]==0 and min(pivots(A)[:-1])>0
    assert all(B==list(map(list,zip(*B))) for B in (A,D))
    W0=border(A,m,e)
    T=[list(map(F,r)) for r in inverse(W0)]
    eta0,_=certify(W0,T)
    dW=border(D,[F(0)]*len(e),[F(0)]*len(e))
    cols=list(zip(*dW))
    slope=norm([[dot(r,c) for c in cols] for r in T])
    uniform_eta=eta0+slope/16
    assert uniform_eta<1
    inv_all=norm(T)/(1-uniform_eta)
    print('uniform N',n,'eta %.7g inverse %.7g'%(uniform_eta,inv_all))
    samples=[]
    for s in map(F,('-1/16','-1/1048576','0','1/1048576','1/16')):
        M=[[a+s*d for a,d in zip(ar,dr)] for ar,dr in zip(A,D)]
        pot=matvec(M,one)
        W=border(M,m,e)
        exact=[u-z for u,z in zip(v,one)]+[s]
        assert matvec(W,exact)==[-z for z in pot]+[0]
        p=pivots(M)
        assert sum(z<0 for z in p)==int(s<0) and sum(z==0 for z in p)==int(s==0)
        full,eta,bnd,res,err=candidate(M,m,e,pot,one)
        a=full[:-1]
        x=[aa-oo for aa,oo in zip(a,one)]+[full[-1]]
        assert res==[u-v for u,v in zip(matvec(W,x),[-z for z in pot]+[0])]
        actual=max(abs(a-b) for a,b in zip(x,exact))
        assert actual<=err

        scale=mesh(n)[1][-1]
        wall=dot(e,a)-1
        deriv=2*a[-1]/scale
        assert wall==res[-1] and abs(deriv)<=2*err/scale
        margin=lower(a,n,err)
        assert margin>0
        lo,hi=x[-1]-err,x[-1]+err
        assert lo<=s<=hi and (lo>0 if s>0 else hi<0 if s<0 else lo<=0<=hi)
        samples.append(dict(uniform_eta=str(uniform_eta),uniform_inverse=str(inv_all),coefficients=[str(z) for z in a],n=n,s=str(s),negative_pivots=sum(z<0 for z in p),
            zero_pivots=sum(z==0 for z in p),eta=str(eta),inverse_bound=str(bnd),
            residual_inf=str(max(map(abs,res))),wall_residual=str(wall),
            physical_flux_estimate=str(deriv),physical_flux_radius=str(2*err/scale),
            numerical_flux='0',coefficient_error_bound=str(err),actual_error=str(actual),
            bernstein_lower=str(margin),rate=str(x[-1]),rate_lo=str(lo),rate_hi=str(hi)))
        print(n,str(s),'eta %.3g inv %.4g err %.3g margin %.12f rate %.12g'%(eta,bnd,err,margin,x[-1]))
    return samples

class Controls(unittest.TestCase):
    def test_sweep(self):
        self.assertTrue(__debug__)
        result=case(8)+case(16)
        with open('receipts.json','w') as f:json.dump(result,f,indent=2)
    def test_bad_inverse(self):
        with self.assertRaises(ValueError):certify([[F(1)]],[[F(0)]])
    def test_midcell(self):
        # Positive nodal values do not force a positive cubic.
        self.assertLess(lower([1,-8,1,8],1,F(0)),0)
    def test_inconsistent(self):
        with self.assertRaises(TypeError):candidate([[1.0]],[1],[1],[1],[1])
        with self.assertRaises(ValueError):candidate([[1]],[1],[1],[0],[1])
        with self.assertRaises(ValueError):candidate([[1]],[1],[2],[1],[1])
    def test_wrong_border(self):
        A,D,m,e,v=assemble(8)
        one=[F(1),F(0)]*9
        s=F(1,16)
        M=[[a+s*d for a,d in zip(ar,dr)] for ar,dr in zip(A,D)]
        self.assertNotEqual(matvec(border(M,e,e),v+[s]),[0]*len(e)+[1])
        self.assertGreater(phi(F(15,16)**2),1)
if __name__=='__main__':unittest.main(verbosity=2)
