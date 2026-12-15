"""Research-only W4 correction trace versus same-clock direct reference."""
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import math
import os
import subprocess
from unittest.mock import patch
import numpy as np

from engine import lattice_wall as wall
from engine.v55_matter import total_matter_projection
import check_wall_gate0 as gate

def extrapolate_at(x):
    # Solve A^T w = [1,x²,x³,x⁴] at four interior half-cells, in exact
    # rationals. Removing the linear coefficient enforces p'(0)=0.
    points=[F(-i,2) for i in (1,3,5,7)]
    powers=(0,2,3,4)
    a=[[t**k for t in points]+[x**k] for k in powers]
    for i in range(4):
        j=next(j for j in range(i,4) if a[j][i])
        a[i],a[j]=a[j],a[i]
        y=a[i][i]; a[i]=[v/y for v in a[i]]
        for j in range(4):
            if i!=j:
                y=a[j][i]
                a[j]=[u-y*v for u,v in zip(a[j],a[i],strict=True)]
    return [float(z[-1]) for z in a]

def derivatives(n,h):
    E=np.zeros((n+4,n))
    E[2:n+2]=np.eye(n)
    E[0,1]=E[1,0]=1.
    E[n+2,-1:-5:-1]=extrapolate_at(F(1,2))
    E[n+3,-1:-5:-1]=extrapolate_at(F(3,2))
    a,b,c,d,e=(E[i:i+n] for i in range(5))
    return (a-8*b+8*d-e)/(12*h),(-a+16*b-30*c+16*d-e)/(12*h*h)

WALL_BLOB = "39af8b0c9cab833d751258d339e2dad431839623"
FIXTURE_BLOB = "3ff21b83b241fd720aeabf2963e097da2ba92909"
PRIOR_CAP = 2.989002965889666e-11


def attest():
    if os.environ.get("P4_WALL_DIRECT_COMPARE_RUN")!="1":
        raise SystemExit("explicit reviewed comparison approval required")
    root=Path(os.environ["P4_EXPECT_ROOT"]).resolve(strict=True)
    here=root/"research/sd_p4_coupled"
    if (Path(gate.__file__).resolve()!=here/"check_wall_gate0.py" or
        Path(__file__).resolve()!=here/"check_wall_direct_comparison.py"):
        raise SystemExit("research imports outside pinned checkout")
    for rel,expected in (
        ("engine/lattice_wall.py",WALL_BLOB),
        ("research/sd_p4_coupled/check_wall_gate0.py",FIXTURE_BLOB),
        ("research/sd_p4_coupled/check_wall_direct_comparison.py",os.environ["P4_EXPECT_DIRECT_BLOB"]),
    ):
        actual=subprocess.check_output(["git","-C",str(root),"hash-object",rel],text=True).strip()
        if actual!=expected:
            raise SystemExit("comparison blob drift: "+rel)
    return gate.attest()


def coefficients(g,q,f,m,roster):
    token=gate.source(g,q,f,m,roster)
    t=total_matter_projection(g,q,f,m,p4_zero_step=token)
    inv=q.X**2/q.a
    def d(v):
        return g.cell_derivative_fourth(v,parity=1)
    c=-.5*d(q.a)/q.a+d(q.b)/q.b-d(q.X)/q.X+2/g.centers
    Q=1.5*q.Aa**2+q.K**2/3+4*np.pi*(t["rho"]+t["pr"]+2*t["pt"])
    D1,D2=derivatives(g.n,g.dr)
    spatial=inv[:,None]*(D2+c[:,None]*D1)
    weights,vol=wall._proper_volume_weights(g,q)
    token._check(g,q,f,m)
    return spatial,Q,weights,vol,inv,c


def read_rows(g,q,a,k,coef):
    spatial,Q,w,V,inv,c=coef
    if g._kind(a) is not None:
        raise ValueError("native lapse falsely aliases a W1b metric field")
    grad=g.cell_derivative_fourth(a,parity=1)
    curv=g.cell_second_derivative_fourth(a,parity=1)
    native_spatial=inv*(curv+c*grad)
    native_row=native_spatial-Q*a+k
    independent=(spatial@a)-Q*a+k
    return dict(max_native=float(np.max(np.abs(native_row))),
                max_assembled=float(np.max(np.abs(independent))),
                row_difference=float(np.max(np.abs(native_row-independent))),
                last_row=float(native_row[-1]),
                native_rows=native_row.tolist(),
                mean_spatial_term=float(np.sum(w*native_spatial)/V),
                mean_row_residual=float(np.sum(w*native_row)/V),
                volume_defect=float(np.sum(w*Q*a)/V-k),
                alpha_min=float(np.min(a)),alpha_wall=float(a[-1]),kdot=k)


def direct(coef):
    L=coef[0]-np.diag(coef[1])
    u=np.linalg.solve(L,-np.ones(len(L)))
    if not np.all(np.isfinite(u)) or np.min(u)<=0:
        raise ValueError("direct W1 shape is not positive")
    k=float(1/u[-1])
    a=k*u
    return a,k


def canonical_pair(a,k,Q):
    return a.tobytes(),float(k).hex(),Q.tobytes()


def experiment(ops,vacuum):
    g0,q,f,m=gate.fixture(ops,vacuum)
    g=wall.bind(g0,q)
    saved=gate.physical_bytes(g,q,f,m)
    incoming=q.alpha.copy()
    full=coefficients(g,q,f,m,gate.PACKETS)
    none=coefficients(g,q,f,m,())
    signal=full[1]-none[1]
    target=gate.packet_Q_oracle(g,q,f)
    np.testing.assert_allclose(signal,target,rtol=gate.Q_REL,atol=gate.Q_ABS)
    assert np.max(np.abs(target))>gate.Q_MIN
    # Observe W4 without modifying the solve results, the driver, or the
    # number of corrections. The first returned vector is the seed, and
    # each of the four following vectors is subtracted by the native code.
    seen=[]
    solve=wall.solve_banded
    def observe(*args,**kwargs):
        ans=solve(*args,**kwargs)
        seen.append(ans.copy())
        return ans
    with patch.object(wall,"solve_banded",side_effect=observe):
        (aw,kw,Qw,*_),_=gate.call(g,q,f,m,gate.PACKETS)
    assert len(seen)==5 and np.array_equal(Qw,full[1])
    u=seen[0].copy()
    history=[]
    L=full[0]-np.diag(full[1])
    for i in range(5):
        if i:
            u=u-seen[i]
        history.append(dict(corrections=i,residual_shape=(L@u+1).tolist(),
                            max_shape_residual=float(np.max(np.abs(L@u+1)))))
    assert np.array_equal(aw,kw*u)
    old=read_rows(g,q,aw,kw,full)
    a,k=direct(full)
    empty=direct(none)
    assert canonical_pair(a,k,full[1])!=canonical_pair(*empty,full[1])
    assert np.min(a)>0 and abs(a[-1]-1)<=2*math.ulp(1.)
    new=read_rows(g,q,a,k,full)
    cap=min(PRIOR_CAP,gate.ROW_REL*abs(k))
    check=canonical_pair(a,k,full[1])
    trace=[]
    for i in range(1,5):
        cf=coefficients(g,q,f,m,gate.PACKETS)
        aa,kk=direct(cf)
        assert canonical_pair(aa,kk,cf[1])==check
        q.alpha[:]=aa
        assert gate.physical_bytes(g,q,f,m)==saved
        if i in (1,2,4):
            trace.append(dict(count=i,alpha_sha=sha256(aa.tobytes()).hexdigest(),kdot=kk))
    perturbed=q.copy()
    rr=g.centers/g.centers[-1]
    perturbed.alpha[:]=incoming+2**-10*(1-rr**2)**2
    assert perturbed.alpha[-1]==1. and not np.array_equal(incoming,perturbed.alpha)
    gp=wall.bind(g0,perturbed)
    cp=coefficients(gp,perturbed,f,m,gate.PACKETS)
    assert canonical_pair(*direct(cp),cp[1])==check
    assert gate.physical_bytes(gp,perturbed,f,m)==saved
    q.alpha[:]=incoming
    verdict=max(new["max_native"],new["max_assembled"])<=cap
    return dict(verdict="PASS_DIRECT_REFERENCE_ONLY" if verdict else "STOP_DIRECT_ROWS",
                cap=cap,W4=old,W4_corrections=history,direct=new,
                delta_alpha_inf=float(np.max(np.abs(a-aw))),delta_kdot=k-kw,
                Q_signal_max=float(np.max(np.abs(signal))),Q_oracle_error=float(np.max(np.abs(signal-target))),
                refresh_checks=trace,perturbed_input_identical=True,wall_normal_gradient=0.,
                original_W4_gate0="STOP_UNCHANGED")


if __name__=="__main__":
    record=experiment(*attest())
    print(json.dumps(record,sort_keys=True,allow_nan=False))
    if record["verdict"]!="PASS_DIRECT_REFERENCE_ONLY":
        raise SystemExit(1)
