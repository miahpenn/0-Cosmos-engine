from fractions import Fraction as F
import numpy as np
from research.sd_p4_wall_closure.candidate import closed5, control, extension, NODES, POWERS, R
from research.sd_p4_wall_closure.audit import audit
from research.sd_p4_wall_closure.fixed_source import check as fixed_check

def test_exact_reconstruction_moments():
    for z in (F(0), F(1,2), F(3,2)):
        a=extension(z)
        for k in POWERS:
            assert sum(w*t**k for w,t in zip(a,NODES))==z**k
    # No linear reproduction: slope is a separate continuum input requirement.
    assert sum(w*t for w,t in zip(extension(F(0)),NODES))!=0

def test_abi_and_interior_identical():
    for m in (8,32,64,128,256):
        new,old=closed5(m),control(m)
        assert all(a.shape==b.shape for a,b in zip(new,old))
        assert all(a[:-2].tobytes()==b[:-2].tobytes() for a,b in zip(new[:3],old[:3]))
        assert np.count_nonzero(new[3])==5
        assert abs(new[3].sum()-1)<2e-15

def test_convergence_and_negative_control():
    a=audit()
    for kind in ("polynomial","cosine"):
        for sign in ("+1","-1"):
            k=kind+":"+sign
            for name in ("H","M","CMC"):
                seq=[a[str(m)]["candidate"][k]["outer4"][name] for m in (32,64,128,256)]
                assert all(x/y>10 for x,y in zip(seq,seq[1:])),(k,name,seq)
            # Must improve wall H compared to old for generic third-order remainder.
            if kind=="polynomial":
                for m in (32,64,128,256):
                    assert a[str(m)]["candidate"][k]["outer4"]["H"] < a[str(m)]["control"][k]["outer4"]["H"]/10
    # A boundary-incompatible profile must not be mistaken for convergence.
    for sign in ("+1","-1"):
        vals=[a[str(m)]["candidate"]["lean:"+sign]["outer4"]["H"] for m in (32,64,128,256)]
        assert vals[-1]>vals[0] and vals[-1]>1e-4
    # Linear radial Laplacian diagnostic only, not nonlinear/time stability.
    for m in (32,64,128,256):
        c=a[str(m)]["candidate"]["conditioning"]
        b=a[str(m)]["control"]["conditioning"]
        assert c["bordered_condition"]<1.1*b["bordered_condition"]
        assert c["max_real_eigenvalue"]<1e-7
        assert c["effective_D2_l1"]<1.2*b["effective_D2_l1"]

def test_radial_shear_exact_local_extension():
    # r³ A constant is only a local wall witness; it is singular at r=0.
    m=64;h=R/m;r=(np.arange(m)+.5)*h
    _,_,DA,_=closed5(m)
    # DA applies a fourth-order derivative to analytic A values including exact ghost
    # continuation of r^-3. This is not an exact continuum derivative in the interior.
    A=r**-3;d=-3*r**-4
    for i in (m-2,m-1):
        z=r[i]+h*np.arange(-2,3)
        expected=np.dot(np.array([1.,-8.,0.,8.,-1.]),z**-3)/(12*h)
        assert abs(DA[i]@A-expected)<2e-17

def test_fixed_source_equations_and_jacobian():
    vals=[]
    for m in (32,64,128):
        old,new=fixed_check(m,control),fixed_check(m,closed5)
        assert new["solved_residual"]<1e-12 and old["solved_residual"]<1e-12
        assert new["max_error"]<old["max_error"]
        vals.append(new["max_error"])
    assert all(a/b>10 for a,b in zip(vals,vals[1:]))


if __name__=="__main__":
    for test in (test_exact_reconstruction_moments,test_abi_and_interior_identical,
                 test_convergence_and_negative_control,test_radial_shear_exact_local_extension,
                 test_fixed_source_equations_and_jacobian):
        test()
        print(test.__name__, "PASS")
