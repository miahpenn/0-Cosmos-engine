"""Explicit-only packet-loaded W4 gate. No timestep, boundary write, or evolution."""
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np

import engine
from engine import lattice_wall as wall
from engine import v55_pirk_adapter as adapter
from engine.model_constants import BETA_DM, KAPPA
from engine.sd_p4_zero_step import Stream, _prepare, _signature
from engine.scalar_system import cosmos_potential
from engine.v55_initial import build_initial_data
from engine.v55_matter import RHO_B_PRESENT, RHO_R_PRESENT

BASE = "fccb3c33f41549481b71c6d3a90d2254862ce31c"
VENDOR = "d6052d605673ce9d82cdc99b0df79855fa2ea215"
DT = 2**-10
# id, species, count per steradian, continuous r, canonical p; all radial.
PACKETS = (("D1", "d", 1/128, 3-DT/4, 1.),
           ("S1", "free_s", 1/256, 4.125, -.75))
ROW_REL = 1e-6                # provisional all-cell W4 residual gate
Q_ABS = 2e-15
Q_REL = 2e-12
Q_MIN = 1e-8


def attest():
    if os.environ.get("P4_WALL_GATE0_RUN") != "1":
        raise SystemExit("explicit reviewed Gate 0 run approval required")
    root = Path(os.environ["P4_EXPECT_ROOT"]).resolve(strict=True)
    vendor = root/"vendor/bb-palatini-unified-r0"
    if Path(engine.__file__).resolve() != root/"engine/__init__.py":
        raise SystemExit("engine import outside pinned checkout")

    def git(path, *args):
        return subprocess.check_output(["git","-C",str(path),*args],text=True).strip()

    if git(root,"rev-parse","HEAD") != BASE or git(vendor,"rev-parse","HEAD") != VENDOR:
        raise SystemExit("base or vendor revision drift")
    if git(vendor,"status","--porcelain","--untracked-files=no"):
        raise SystemExit("tracked vendor changes")
    names = git(root,"diff","HEAD","--name-only").splitlines()
    if names != ["engine/lattice_wall.py"]:
        raise SystemExit("wrong tracked patch scope")
    for relative,var in (("engine/lattice_wall.py","P4_EXPECT_WALL_BLOB"),
                        ("research/sd_p4_coupled/check_wall_gate0.py","P4_EXPECT_CHECK_BLOB")):
        path=root/relative
        if git(root,"hash-object",str(path)) != os.environ[var]:
            raise SystemExit("review blob drift: "+relative)
    if Path(__file__).resolve() != root/"research/sd_p4_coupled/check_wall_gate0.py":
        raise SystemExit("check outside pinned checkout")
    ops, vacuum, pirk = adapter.vendor_modules()
    if any(not Path(mod.__file__).resolve().is_relative_to(vendor.resolve())
           for mod in (ops,vacuum,pirk)):
        raise SystemExit("vendor import outside pinned checkout")
    return ops, vacuum


def fixture(ops, vacuum):
    # Match R2's unconditioned physical arrays. No kernel.initialize (which
    # would solve a legacy lapse), nor any open-edge boundary conditioning.
    seed_grid = ops.SphericalCellGrid(24,12.)
    seed = build_initial_data(seed_grid, vacuum.flat_state, include_radiation=True,
                              initial_structure="none")
    q, f, m = seed.geometry,seed.scalars,seed.matter
    for name in ("a","b","X","alpha","Aa","K","Lambda","beta","B"):
        getattr(q,name)[:] = 1. if name in ("a","b","X","alpha") else 0.
    # Flat homogeneous reference: H=+sqrt(rho_E/3) and K=-3H.
    # Remove legacy S/D, then retain the archive's ordinary species and
    # scalar potential in the reference constraint. The compact bump and
    # the resolved packets below are diagnostic perturbations, not a
    # claim of constraint-solved populated initial data.
    rho_E = float(cosmos_potential(0.)) + RHO_B_PRESENT + RHO_R_PRESENT
    q.K[:] = -math.sqrt(3*rho_E)
    bump = np.maximum(0.,1-((seed_grid.centers-3.5)/2.5)**2)**4
    for name in ("S","PS","D","PD","phi","Pi"):
        getattr(f,name)[:] = 0.
    f.phi[:] = bump/1024
    f.Pi[:] = bump/512
    for name in ("rest","energy_t","momentum_r"):
        getattr(m.dark_matter,name)[:] = 0.
    return wall.as_lattice_wall(seed_grid,clock="i"),q,f,m


def shell_volume(g,q):
    i=np.arange(g.n,dtype=float)
    return g.dr**3*(3*i*(i+1)+1)/3*np.sqrt(q.a)*q.b/q.X**3


def source(g,q,f,m,packets):
    V=shell_volume(g,q)
    rows=[]
    for name,species,w,r,p in packets:
        i=math.floor(r/g.dr-.5)
        if not 1<=i<g.n-3:
            raise ValueError("packet stencil touches a reserved shell")
        a=(r-g.centers[i])/g.dr
        for j,fraction in ((i,1-a),(i+1,a)):
            if fraction>0:
                rows.append(Stream(j,name,species,w*fraction/V[j],p,0.))
    token,faces,_,refused=_prepare(g,q,f,m,tuple(rows),(),BETA_DM,centre_open=False)
    if faces or refused:
        raise ValueError("unexpected packet face or refusal record")
    return token


def packet_Q_oracle(g,q,f):
    # Independent hat/mass-energy reconstruction in native Einstein units.
    V=shell_volume(g,q)
    G=q.a/q.X**2
    u=np.exp(-2*BETA_DM*f.phi)
    dq=np.zeros(g.n)
    for _,species,w,r,p in PACKETS:
        weights=w*np.maximum(0.,1-np.abs(r-g.centers)/g.dr)
        m2=2*u if species=="d" else 1+3*u
        eps=np.sqrt(m2+p*p/G)
        dq+=4*math.pi*weights*(eps+p*p/(G*eps))/(KAPPA*V)
    return dq


def physical_bytes(g,q,f,m):
    sig=_signature(g,q,f,m)
    return sig[:4]+sig[5:]  # only the incoming lapse may differ across trials


def call(g,q,f,m,packets):
    token=source(g,q,f,m,packets)
    out=wall.solve_p4_wall_lapse_bound(g,q,f,m,p4_zero_step=token,enabled=True)
    return out,token


def refused(needle, fn):
    try:
        fn()
    except ValueError as exc:
        if needle not in str(exc):
            raise
    else:
        raise AssertionError("expected refusal: "+needle)


def run(ops,vacuum):
    grid,q,f,m=fixture(ops,vacuum)
    # Bind each independent stage exactly once. Writing alpha invalidates
    # its source token (not W1b tensor references); build a new token.
    g=wall.bind(grid,q)
    frozen=physical_bytes(g,q,f,m)
    empty,_=call(g,q,f,m,())
    nominal=q.alpha.copy()
    trace=[]
    perturb=q.copy()
    perturbed_grid=wall.bind(grid,perturb)
    s=g.centers/g.centers[-1]
    perturb.alpha[:]=nominal+2**-10*(1-s*s)**2
    if perturb.alpha[-1]!=1. or np.array_equal(nominal,perturb.alpha):
        raise AssertionError("vacuous or non-normalized lapse perturbation")

    out,token=call(g,q,f,m,PACKETS)
    pt,_=call(perturbed_grid,perturb,f,m,PACKETS)
    a,k,Q,weights,total=out
    reference=(a.tobytes(),float(k).hex(),Q.tobytes())
    assert (pt[0].tobytes(),float(pt[1]).hex(),pt[2].tobytes())==reference
    dQ=Q-empty[2]
    expect=packet_Q_oracle(g,q,f)
    np.testing.assert_allclose(dQ,expect,rtol=Q_REL,atol=Q_ABS)
    assert np.max(np.abs(expect))>Q_MIN
    assert (empty[0].tobytes(),float(empty[1]).hex())!=reference[:2]
    wrong=wall.bind(grid,q)
    refused("different frozen slice",lambda:wall.solve_p4_wall_lapse_bound(
        wrong,q,f,m,p4_zero_step=token,enabled=True))
    refused("explicit clock-i",lambda:wall.solve_p4_wall_lapse_bound(
        g,q,f,m,p4_zero_step=token))
    for i in range(1,5):
        a_i,k_i,Q_i,*_=out
        assert (a_i.tobytes(),float(k_i).hex(),Q_i.tobytes())==reference
        assert np.min(a_i)>0 and abs(a_i[-1]-1)<=2*math.ulp(1.)
        q.alpha[:]=a_i
        assert physical_bytes(g,q,f,m)==frozen
        if i==1 and not np.array_equal(nominal,a_i):
            refused("different frozen slice",lambda:wall.solve_p4_wall_lapse_bound(
                g,q,f,m,p4_zero_step=token,enabled=True))
        if i in (1,2,4):
            trace.append(dict(count=i,alpha_sha=sha256(a_i.tobytes()).hexdigest(),kdot=k_i))
        if i!=4:
            out,token=call(g,q,f,m,PACKETS)

    d1=lambda v:g.cell_derivative_fourth(v,parity=1)
    d2=g.cell_second_derivative_fourth(a,parity=1)
    inv=q.X**2/q.a
    c=-.5*d1(q.a)/q.a+d1(q.b)/q.b-d1(q.X)/q.X+2/g.centers
    residual=inv*(d2+c*d1(a))-Q*a+k
    check=dict(refreshes=trace,perturbed_input_same=True,kdot=k,
               K_reference=float(q.K[0]), min_empty_Q=float(np.min(empty[2])),
               min_alpha=float(np.min(a)),alpha_wall=float(a[-1]),
               max_packet_Q=float(np.max(np.abs(dQ))),max_Q_oracle_error=float(np.max(np.abs(dQ-expect))),
               row_residual=residual.tolist(),max_row_residual=float(np.max(np.abs(residual))),
               row_limit=ROW_REL*abs(k),last_row=float(residual[-1]),
               wall_normal_gradient=0.0,  # W4 even ghost, not last-centre d1
               volume_rate_defect=float(np.sum(weights*Q*a)/total-k))
    print(json.dumps(check,sort_keys=True,allow_nan=False),flush=True)
    if check["max_row_residual"]>check["row_limit"]:
        raise SystemExit("all-cell W4 residual outside provisional Gate 0 band")


if __name__=="__main__":
    run(*attest())
