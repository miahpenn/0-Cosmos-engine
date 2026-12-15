"""Explicit-only bounded wall P4 check. Not a production caller or boundary model."""
from copy import deepcopy
from dataclasses import replace
from hashlib import sha256
import json
from math import exp, floor, fsum, isfinite, sqrt, ulp
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

import checks_one_step as r2
import one_step as core
import check_wall_gate0 as gate
import check_wall_direct_comparison as reference
from engine import lattice_wall as wall
from engine import production_kernel as native
from engine import v55_pirk_adapter as adapter
from engine.sd_p4_zero_step import Stream, _prepare
from engine.stress_energy import assemble_total_stress_energy

HERE = Path(__file__).resolve().parent
PINS = {
    "one_step.py": "168bbfadb10df223973724e1a3fa8c62f1345ab4",
    "checks_one_step.py": "f300c5e3e0a60adbb24218589f334cfc673ae737",
    "check_wall_gate0.py": "3ff21b83b241fd720aeabf2963e097da2ba92909",
    "check_wall_direct_comparison.py": "5e234e49a02770fd6a5ca373a2005284e2036d00",
}
N = (1, 2, 4)
WALL_TIME_TARGET = 2**-10
FLOOR_MULT = 64
RESOLUTION_MULT = 100
REFERENCE_SHELL = 7
ENDPOINT_RATIO = (3., 5.)


def attest(*, evolution):
    if evolution and os.environ.get("P4_WALL_PROPER_TIME_RUN") != "1":
        raise SystemExit("explicit reviewed bounded research run approval required")
    root=Path(os.environ["P4_EXPECT_ROOT"]).resolve(strict=True)
    if HERE!=root/"research/sd_p4_coupled":
        raise SystemExit("harness outside expected checkout")
    vendor=root/"vendor/bb-palatini-unified-r0"

    def git(path,*args):
        return subprocess.check_output(["git","-C",str(path),*args],text=True).strip()

    head=git(root,"rev-parse","HEAD")
    if head!=os.environ["P4_EXPECT_WALL_PROPER_TIME_HEAD"]:
        raise SystemExit("checkout HEAD is not approved")
    if git(root,"status","--porcelain","--untracked-files=all","--ignore-submodules=none"):
        raise SystemExit("checkout not clean")
    if (git(vendor,"rev-parse","HEAD")!=gate.VENDOR or
        git(vendor,"status","--porcelain","--untracked-files=all")):
        raise SystemExit("vendor drift")
    pins={**PINS,Path(__file__).name:os.environ["P4_EXPECT_WALL_PROPER_TIME_BLOB"]}
    tracked={"research/sd_p4_coupled/"+name:blob for name,blob in pins.items()}
    base_entries={
        "A\t"+path for path in tracked
    }
    if set(git(root,"diff","--no-renames","--name-status",gate.BASE,head).splitlines())!=base_entries:
        raise SystemExit("checkout differs from base beyond five research additions")
    for path,blob in tracked.items():
        if (git(root,"ls-tree",head,"--",path)!=f"100644 blob {blob}\t{path}" or
            (root/path).is_symlink() or git(root,"hash-object",path)!=blob):
            raise SystemExit("reviewed tracked blob drift: "+path)
    if Path(wall.__file__).resolve()!=root/"engine/lattice_wall.py":
        raise SystemExit("wall import outside pinned checkout")
    for mod in (core,r2,gate,reference):
        if Path(mod.__file__).resolve().parent!=HERE:
            raise SystemExit("research import outside pinned checkout")
    ops,vacuum,pirk=adapter.vendor_modules()
    if any(not Path(x.__file__).resolve().is_relative_to(vendor) for x in (ops,vacuum,pirk)):
        raise SystemExit("vendor import outside pinned checkout")
    return ops,vacuum


def bindings():
    return {"base":r2.BASE,"vendor":r2.VENDOR,"T":r2.DT,"held":r2.HELD.hex(),
            "stencils":((5,6),(7,8)),"wall_clock":"face_proper_time; lapse_normalization_i","lapse":"direct W1 reference rows",
            "sources":{name:sha256((HERE/name).read_bytes()).hexdigest()
                for name in (*PINS,Path(__file__).name)}}


def _check_stencils(s,z):
    slots=tuple(tuple(i for i,_,_ in core._support(s.grid,row)) for row in z)
    if slots != ((5,6),(7,8)) or any(row.cell!=floor(row.r/s.grid.dr) for row in z):
        raise core.Refused("wrong owner or centre-to-centre interpolation stencil")


def fixture(ops,vacuum):
    grid,q,f,m=gate.fixture(ops,vacuum)
    return native.ProductionState(wall.bind(grid,q),q,f,m),tuple(
        r2.Packet(name,sp,w,x,p,floor(x/grid.dr)) for name,sp,w,x,p in gate.PACKETS)


def _binding(s,z):
    g,q,f,m=s.grid,s.geometry,s.scalars,s.matter
    V=gate.shell_volume(g,q)
    rows=tuple(Stream(i,p.ident,p.species,p.w*a/V[i],p.p,0.)
        for p in z for i,a,_ in core._support(g,p) if a>0.)
    token,faces,legs,blocked=_prepare(g,q,f,m,rows,(),core.BETA_DM,centre_open=False)
    if faces or blocked or len(legs)!=len(rows):
        raise core.Refused("overlap with material face ledger")
    return token,V,rows,legs


def _coefficients(s,z,binding):
    g,q,f,m=s.grid,s.geometry,s.scalars,s.matter
    tot=assemble_total_stress_energy(g,q,f,m,p4_zero_step=binding[0])
    inv=q.X**2/q.a
    d=lambda a:g.cell_derivative_fourth(a,parity=1)
    c=-.5*d(q.a)/q.a+d(q.b)/q.b-d(q.X)/q.X+2/g.centers
    Q=1.5*q.Aa**2+q.K**2/3+4*np.pi*(tot.rho+tot.pr+2*tot.pt)
    D1,D2=reference.derivatives(g.n,g.dr)
    w,V=wall._proper_volume_weights(g,q)
    spatial=inv[:,None]*(D2+c[:,None]*D1)
    return (spatial,Q,w,V,inv,c),tot


def _diagnose(s,z,binding,k):
    g,q=s.grid,s.geometry
    coef,tot=_coefficients(s,z,binding)
    row=reference.read_rows(g,q,q.alpha,k,coef)
    cap=min(reference.PRIOR_CAP,gate.ROW_REL*abs(k))
    if (row["max_native"]>cap or row["max_assembled"]>cap or row["alpha_min"]<=0
        or abs(row["alpha_wall"]-1)>2*ulp(1.)):
        raise core.Refused("direct wall equation or normalization out of band")
    raw=adapter.geometry_constraints(g,q)
    volume=row["volume_defect"]
    row.update(cap=cap, volume_relative_Kdot=volume/k,
        volume_relative_Qalpha=volume/float(np.max(np.abs(coef[1]*q.alpha))),
        hamiltonian=float(np.max(np.abs(raw["hamiltonian"]-16*np.pi*tot.rho))),
        momentum=float(np.max(np.abs(raw["momentum"]-8*np.pi*tot.j))))
    if not all(isfinite(x) for key,x in row.items() if key!="native_rows"):
        raise core.Refused("nonfinite wall diagnostic")
    return row


def _condition(s,z):
    # A newly constructed trial owns a new W1b bound grid. No boundary Aa
    # write. Bind the exact same grid afterwards and rebuild only the token.
    s=replace(s,grid=wall.bind(s.grid,s.geometry))
    b=_binding(s,z)
    coef,_=_coefficients(s,z,b)
    a,k=reference.direct(coef)
    s.geometry.alpha[:]=a
    return s,k,_binding(s,z)


def _rates(s,z,b):
    g,q,f,m=s.grid,s.geometry,s.scalars,s.matter
    token=b[0]
    sf=core.scalar_rhs_arrays(g,q,f,p4_zero_step=token)
    metric=native.metric_slice_from_q(g,q)
    native.validate_species_admissibility(metric,m.radiation,native.Species.RADIATION,stage="wall-P4-trial")
    md=native.geometry_metric_derivatives(metric,lambda a,parity:g.cell_derivative_fourth(a,parity=parity))
    ordinary={name:wall.wall_species_rhs(metric,md,getattr(m,name),species) for name,species in
              (("baryons",native.Species.BARYON),("radiation",native.Species.RADIATION))}
    rhs=adapter.geometry_stage_terms(g,q,f,m,lambda_m=native.LAMBDA_M,p4_zero_step=token,
          explicit_rhs_override=native.native_cmc_explicit_metric_rhs(wall.native_wall_grid(g),q))
    geom=dict(rhs["explicit"])
    for key in ("Aa","K"):
        geom[key]=rhs["primary_l2"][key]+rhs["primary_l3"][key]
    geom["Lambda"]=rhs["lambda_l2"]+rhs["lambda_l3"]
    token._check(g,q,f,m)
    return geom,sf,ordinary,tuple(core._particle(s,p)[1:3] for p in z)


def _initial_gate(ops,vacuum):
    # Redo the direct zero-time controls on the exact harness entry before
    # allowing any step. Alternate incoming lapse must not select a rate.
    s,z=fixture(ops,vacuum)
    require_zero_shift(s)
    baseline=deepcopy(s)
    s,k,b=_condition(s,z)
    d0=_diagnose(s,z,b,k)
    Q=_coefficients(s,z,b)[0][1]
    empty=_binding(s,())
    empt_Q=_coefficients(s,(),empty)[0][1]
    target=gate.packet_Q_oracle(s.grid,s.geometry,s.scalars)
    np.testing.assert_allclose(Q-empt_Q,target,rtol=gate.Q_REL,atol=gate.Q_ABS)
    if float(np.max(np.abs(target)))<=gate.Q_MIN:
        raise core.Refused("packet Q control is vacuous")
    invariant=(s.geometry.alpha.tobytes(),float(k).hex(),Q.tobytes())
    for _ in range(3):  # total 1, 2, 3, 4 refreshes
        s,k,b=_condition(s,z)
        if (s.geometry.alpha.tobytes(),float(k).hex(),_coefficients(s,z,b)[0][1].tobytes())!=invariant:
            raise core.Refused("direct wall refresh drift")
    rr=baseline.grid.centers/baseline.grid.centers[-1]
    baseline.geometry.alpha[:]+=2**-10*(1-rr**2)**2
    trial,kk,bb=_condition(baseline,z)
    if (trial.geometry.alpha.tobytes(),float(kk).hex(),_coefficients(trial,z,bb)[0][1].tobytes())!=invariant:
        raise core.Refused("incoming lapse affected direct wall solve")
    _check_stencils(s,z)
    return native.V55ProductionKernel(),s,z,k,d0


# Quartic even-Neumann fit of the last four centres at the physical face.
FACE=(3675/2816,-1225/2816,441/2816,-75/2816)
METRIC=("a","b","X","K")

def require_zero_shift(s):
    for name in ("beta","B"):
        arr=np.asarray(getattr(s.geometry,name))
        if arr.shape!=(s.grid.n,) or not np.all(arr==0.):
            raise core.Refused("nonzero or invalid shift/driver on fixed wall fixture")

def face_alpha(s):
    require_zero_shift(s)
    value=fsum(c*float(a) for c,a in zip(FACE,s.geometry.alpha[-1:-5:-1],strict=True))
    if not isfinite(value) or value<=0:
        raise core.Refused("nonpositive physical-face lapse")
    return value

def metric_read(shell,values):
    a,b,x,k=map(np.asarray,values)
    if any(not np.all(np.isfinite(y)) for y in (a,b,x,k)) or np.min([a,b,x])<=0:
        raise core.Refused("invalid proper metric volume")
    w=np.asarray(shell)*np.sqrt(a)*b/x**3
    V=fsum(w)
    return dict(V=V,Kbar=fsum(w*k)/V,Kspread=float(np.ptp(k)))

def metric_log_rate(s,r,shell):
    q=s.geometry
    w=np.asarray(shell)*np.sqrt(q.a)*q.b/q.X**3
    return fsum(w*(r["a"]/(2*q.a)+r["b"]/q.b-3*r["X"]/q.X))/fsum(w), -fsum(w*q.alpha*q.K)/fsum(w)

def nodal_force(s,z):
    nodes=[]
    for i,_,_ in core._support(s.grid,z):
        q=s.geometry
        u=exp(-2*core.BETA_DM*float(s.scalars.phi[i]))
        m=sqrt(2*u if z.species=="d" else 1+3*u)
        eps=sqrt(m*m+z.p*z.p/(float(q.a[i])/float(q.X[i])**2))
        nodes.append((i,float(q.alpha[i]),eps))
    (_,a,e),(_,b,f)=nodes
    # Exact product difference identity, split symmetrically into the
    # lapse gradient and the remaining local energy gradient.
    return nodes, ((a-b)*(e+f)/(2*s.grid.dr),(a+b)*(e-f)/(2*s.grid.dr))

def dense_range(x,h,a,b):
    vals=[x,x+h*b]
    if a!=b:
        t=-a/(2*(b-a))
        if 0<t<1:
            vals.append(x+h*(t*a+t*t*(b-a)))
    return min(vals),max(vals)

def dense_value(x,h,a,b,q):
    return x+h*(q*a+q*q*(b-a))

def monotone_face(x,h,a,b,face,owner_direction):
    # For this fixture, refuse a reversal instead of inventing a
    # multi-crossing ledger. A quadratic path has linear derivative.
    if min(owner_direction*a,owner_direction*(2*b-a))<=0:
        raise core.Refused("nonmonotone dense face path")
    def signed(q):
        return owner_direction*(dense_value(x,h,a,b,q)-face)
    if not signed(0)<0<=signed(1):
        raise core.Refused("unsupported dense crossing bracket")
    lo,hi=0.,1.
    for _ in range(54):
        m=(lo+hi)/2
        if signed(m)<0:
            lo=m
        else:
            hi=m
    return hi,lo

def step(k,accepted,z,kd,h,history,*,veto=None):
    # Deepcopy creates its own geometry; bind once and restore the token,
    # but do not re-solve the accepted lapse at entry.
    s=deepcopy(accepted)
    s=replace(s,grid=wall.bind(s.grid,s.geometry))
    _check_stencils(s,z)
    b0=_binding(s,z)
    d0=_diagnose(s,z,b0,kd)
    tau0=len(history)*h
    a0=face_alpha(s)
    r0=_rates(s,z,b0)
    mid,zm=core._trial(k,s,z,h/(2*a0),r0)
    require_zero_shift(mid)
    _check_stencils(mid,zm)
    mid,kdm,bm=_condition(mid,zm)
    rm=_rates(mid,zm,bm)
    am=face_alpha(mid)
    dt=h/am
    end,z1=core._trial(k,s,z,dt,rm)
    require_zero_shift(end)
    _check_stencils(end,z1)
    end,kd1,b1=_condition(end,z1)
    for a,b,(v,F) in zip(z,z1,rm[3],strict=True):
        if (b.r,b.p)!=(a.r+dt*v,a.p+dt*F):
            raise core.Refused("accepted wall step did not use live midpoint")
    record=core._ledger(s,z,mid,zm,end,z1,dt,bm,rm[1])
    # R2 reports an open-face last-centre extrapolation. It is retained
    # for readback but is not the wall flux. At this W1 scalar wall,
    # the even ghost has zero normal derivative at the actual wall face.
    proxy=record["outward_scalar"]
    if abs(proxy)>1e-14:
        raise core.Refused("fixture no longer has negligible open-face proxy")
    record["open_face_proxy"]=proxy
    record["outward_scalar"]=0.
    record["residual"]["phi"]-=proxy
    record["scalar_stencil_defect"]-=proxy
    if (any(abs(v)>core.ENERGY_LIMIT for v in record["residual"].values())
        or abs(fsum(record["residual"].values()))>core.ENERGY_LIMIT
        or record["number"]!={"d":1/128,"free_s":1/256} or record["outward_particles"]):
        raise core.Refused("wall energy/number/transfer ledger out of band")
    record["diagnostics"]=(d0,_diagnose(mid,zm,bm,kdm),_diagnose(end,z1,b1,kd1))
    record["clock"]=dict(tau0=tau0,tau1=tau0+h,t0=s.t,tm=mid.t,t1=end.t,
                          dt=dt,alpha_R_start=a0,alpha_R_mid=am,alpha_R_end=face_alpha(end))
    shell=s.grid.dr**3*(3*np.arange(s.grid.n)*(np.arange(s.grid.n)+1)+1)/3
    vals=lambda sl:tuple(np.asarray(getattr(sl.geometry,key)).tolist() for key in METRIC)
    y0,ym,y1=map(vals,(s,mid,end))
    metric=[metric_read(shell,y) for y in (y0,ym,y1)]
    log_rate,trace_rate=metric_log_rate(mid,rm[0],shell)
    record["metric_volume"]=dict(stages=metric,dlogV=float(np.log(metric[2]["V"]/metric[0]["V"])),
        metric_rhs_increment=dt*log_rate,trace_increment=dt*trace_rate,
        defect_midpoint_dt=dt*record["diagnostics"][1]["volume_defect"],
        native_residual=[q["max_native"] for q in record["diagnostics"]],
        dense=dict(shell=shell.tolist(),y0=y0,y1=y1,
            k0=[(np.asarray(r0[0][key])/a0).tolist() for key in METRIC],
            km=[(np.asarray(rm[0][key])/am).tolist() for key in METRIC]))
    packets=[]
    for old,half,new,(v0,F0),(v,F) in zip(z,zm,z1,r0[3],rm[3],strict=True):
        lo,hi=dense_range(old.r,h,v0/a0,v/am)
        if min(lo,half.r)<=0 or max(hi,half.r)>=s.grid.n*s.grid.dr:
            raise core.Refused("packet path touches physical boundary")
        if (old.ident,old.species,old.w)!=(new.ident,new.species,new.w):
            raise core.Refused("packet identity changed")
        nodes,terms=nodal_force(mid,half)
        expected=dt*fsum(terms)
        delta=new.p-old.p
        floor64=64*ulp(max(1.,abs(old.p),abs(new.p),abs(expected)))
        if abs(delta-expected)>floor64:
            raise core.Refused("independent signed momentum reconstruction failed")
        event=None
        ar,br=v0/a0,v/am
        direction=1 if old.p>0 else -1
        if min(direction*ar,direction*(2*br-ar))<=0:
            raise core.Refused("packet dense path not monotone on this fixture")
        if old.cell!=new.cell:
            edge=max(old.cell,new.cell)*s.grid.dr
            th,left=monotone_face(old.r,h,ar,br,edge,1 if new.cell>old.cell else -1)
            p_face=dense_value(old.p,h,F0/a0,F/am,th)
            event=dict(face=edge,from_cell=old.cell,to_cell=new.cell,
                debit=-old.w,credit=old.w,face_impulse=0.,
                dense_fraction=th,dense_left_fraction=left,
                wall_time=tau0+th*h,
                coordinate_time=dense_value(s.t,h,1/a0,1/am,th),
                canonical_p=p_face,
                momentum_debit=-old.w*p_face,momentum_credit=old.w*p_face,
                # Kinematic split of the interpolating polynomial, not
                # independent per-owner force quadrature.
                dense_kinematic_dp=(p_face-old.p,new.p-p_face))
        packets.append(dict(id=old.ident,species=old.species,
            p0=old.p,pm=half.p,p1=new.p,radial_range=(lo,hi),nodes=nodes,
            force_lapse=terms[0],force_energy=terms[1],native_force=F,
            impulse=expected,delta_p=delta,residual=delta-expected,floor=floor64,event=event))
    record["packet_momentum"]=packets

    if veto is not None and veto(deepcopy(record)) is not None:
        raise core.Refused("bounded late veto")
    return end,z1,float(kd1),(*history,record)


def packed(s,z,kd,history,n,tick):
    if not (n in N and type(tick) is int and 0<=tick<=n and len(history)==tick):
        raise ValueError("invalid checkpoint ruler/tick")
    payload=r2._json(dict(bind=bindings(),ruler=n,tick=tick,tau_wall=tick*(r2.DT/n),alpha_kdot=kd,
                         state=r2._state(s).hex(),roster=z,history=history))
    return sha256(payload).hexdigest().encode()+b"\n"+payload


def check_clock_history(history,h,final_t,final_face):
    t=0.0
    previous_face=None
    if not isfinite(final_face) or final_face<=0:
        raise ValueError("invalid restored face lapse")
    for i,entry in enumerate(history):
        c={k:float.fromhex(v) for k,v in entry["clock"].items()}
        a0,am,a1=(c[k] for k in ("alpha_R_start","alpha_R_mid","alpha_R_end"))
        if not all(isfinite(a) and a>0 for a in (a0,am,a1)):
            raise ValueError("invalid saved stage face lapse")
        if previous_face is not None and a0!=previous_face:
            raise ValueError("checkpoint face lapse discontinuity")
        dt=h/am
        tm=t+h/(2*a0)
        t1=t+dt
        if (c["tau0"]!=i*h or c["tau1"]!=(i+1)*h or c["t0"]!=t or
            c["tm"]!=tm or c["t1"]!=t1 or c["dt"]!=dt or
            not all(isfinite(v) for v in (tm,t1)) or not t<tm<t1):
            raise ValueError("checkpoint clock history mismatch")
        t=t1
        previous_face=a1
    if final_t!=t:
        raise ValueError("checkpoint coordinate time mismatch")
    if previous_face is not None and final_face!=previous_face:
        raise ValueError("checkpoint final face lapse mismatch")

def unpack(data,*,n,tick,ops,vacuum):
    digest,body=data.split(b"\n",1)
    if digest!=sha256(body).hexdigest().encode():
        raise ValueError("checkpoint digest mismatch")
    rec=json.loads(body)
    if type(rec.get("tick")) is not int or rec["tick"]!=tick or rec.get("ruler")!=n:
        raise ValueError("checkpoint ruler/tick mismatch")
    if rec["bind"]!=json.loads(r2._json(bindings())) or len(rec["history"])!=tick:
        raise ValueError("checkpoint binding or history mismatch")
    # Construct only the fixed grid and constant metadata; no _condition call.
    k=native.V55ProductionKernel()
    s,_=fixture(ops,vacuum)
    saved=json.loads(bytes.fromhex(rec["state"]))
    s.t=float.fromhex(saved["t"])
    h=r2.DT/n
    if float.fromhex(rec["tau_wall"])!=tick*h:
        raise ValueError("checkpoint wall time mismatch")
    arrays=[getattr(obj,key) for obj,keys in ((s.geometry,
        ("a","b","X","alpha","beta","Aa","K","Lambda","B")),
        (s.scalars,r2.SCALAR)) for key in keys]
    arrays.extend(getattr(getattr(s.matter,sp),key)
        for sp in ("dark_matter","baryons","radiation")
        for key in ("rest","energy_t","momentum_r"))
    for actual,(shape,dtype,buf) in zip(arrays,saved["slice"][1:-1],strict=True):
        actual[:]=np.frombuffer(bytes.fromhex(buf["bytes"]),dtype=dtype).reshape(shape)
    roster=tuple(r2.Packet(a["ident"],a["species"],*(float.fromhex(a[key])
        for key in ("w","r","p")),a["cell"]) for a in rec["roster"])
    kd=float.fromhex(rec["alpha_kdot"])
    s=replace(s,grid=wall.bind(s.grid,s.geometry))
    _check_stencils(s,roster)
    # Historical journal entries stay canonical JSON. A future ledger append
    # mixes canonical old entries and new entries; r2._json normalizes both.
    history=tuple(rec["history"])
    require_zero_shift(s)
    check_clock_history(history,h,s.t,face_alpha(s))
    if packed(s,roster,kd,history,n,tick)!=data or not isfinite(kd):
        raise ValueError("checkpoint exact readback mismatch")
    return k,s,roster,kd,history


def _scores(ends):
    # Scalar signed differences avoid a false norm-ratio pass on sign reversal.
    v=[dict(D_r=z[0].r,D_p=z[0].p,S_r=z[1].r,S_p=z[1].p,
            phi=float(s.scalars.phi[REFERENCE_SHELL]),Pi=float(s.scalars.Pi[REFERENCE_SHELL]),
            X=float(s.geometry.X[REFERENCE_SHELL]),A=float(s.geometry.alpha[REFERENCE_SHELL]))
       for s,z,_,_ in ends]
    scores={}
    for key in v[0]:
        a,b,c=(x[key] for x in v)
        one,two=a-b,b-c
        eps=FLOOR_MULT*max(ulp(max(1.,abs(t))) for t in (a,b,c))
        if min(abs(one),abs(two))<RESOLUTION_MULT*eps:
            ratio,state=None,"unresolved"
        else:
            ratio=one/two
            state="in_band" if ENDPOINT_RATIO[0]<=ratio<=ENDPOINT_RATIO[1] else "out_of_band"
        scores[key]=dict(d_h=one,d_half=two,floor=eps,ratio=ratio,status=state)
    return scores


def _arm(history):
    crossings=[x for row in history for x in row["crossings"]]
    if crossings!=[("D1","d",5,6,-1/128,1/128)]:
        raise core.Refused("crossing ledger is not exactly one D handoff")
    vol=[r["metric_volume"] for r in history]
    sums={k:fsum(r[k] for r in vol) for k in ("dlogV","metric_rhs_increment","trace_increment","defect_midpoint_dt")}
    sums["dlogV_minus_metric_rhs"]=sums["dlogV"]-sums["metric_rhs_increment"]
    sums["metric_rhs_minus_trace"]=sums["metric_rhs_increment"]-sums["trace_increment"]
    impulse={p:dict(impulse=fsum(r["packet_momentum"][i]["impulse"] for r in history),
                    delta_p=history[-1]["packet_momentum"][i]["p1"]-history[0]["packet_momentum"][i]["p0"])
             for i,p in enumerate(("D1","S1"))}
    return dict(crossings=crossings,metric_volume=sums,packet_impulse=impulse,
        max_raw_step=max(abs(fsum(row["residual"].values())) for row in history),
        summed_raw=fsum(fsum(row["residual"].values()) for row in history),
        summed_grid_error=fsum(row["scalar_stencil_defect"] for row in history),
        summed_time_residual=fsum(row["scalar_time_residual"] for row in history),
        exchange={key:fsum(row["exchange"][key] for row in history)
                  for key in ("d","free_s","phi")},
        max_pair_residual={key:max(abs(row["exchange"][key]+row["scalar_credit_by_species"][key])
                                    for row in history) for key in ("d","free_s")},
        outward_scalar=fsum(row["outward_scalar"] for row in history),
        max_abs_volume_defect=max(abs(x["volume_defect"]) for row in history for x in row["diagnostics"]),
        max_abs_volume_relative_Kdot=max(abs(x["volume_relative_Kdot"]) for row in history for x in row["diagnostics"]),
        max_abs_volume_relative_Qalpha=max(abs(x["volume_relative_Qalpha"]) for row in history for x in row["diagnostics"]))


def matched_K(ends):
    # Report only: no value from this routine enters the primary score.
    first=ends[0][-1][0]
    targets=[first["metric_volume"]["stages"][0]["Kbar"]+
             f*WALL_TIME_TARGET*first["diagnostics"][0]["kdot"]/first["clock"]["alpha_R_start"]
             for f in (.25,.5,.75)]
    result={}
    for n,end in zip(N,ends,strict=True):
        hist=end[-1]; h=WALL_TIME_TARGET/n
        seq=[hist[0]["metric_volume"]["stages"][0]["Kbar"]]+[
            row["metric_volume"]["stages"][2]["Kbar"] for row in hist]
        rows=[]
        for target in targets:
            matches=[i for i,(a,b) in enumerate(zip(seq,seq[1:])) if a<target<=b]
            if not all(a<b for a,b in zip(seq,seq[1:])) or len(matches)!=1:
                rows.append(dict(K=target,status="unbracketed_or_nonmonotone")); continue
            i=matches[0]; model=hist[i]["metric_volume"]["dense"]
            y,k0,km=(np.asarray(model[name]) for name in ("y0","k0","km"))
            read=lambda q:metric_read(model["shell"],y+h*(q*k0+q*q*(km-k0)))
            if not read(0.)["Kbar"]<target<=read(1.)["Kbar"]:
                rows.append(dict(K=target,status="dense_endpoint_mismatch")); continue
            sampled=[read(j/16)["Kbar"] for j in range(17)]
            if not all(a<b for a,b in zip(sampled,sampled[1:])):
                rows.append(dict(K=target,status="dense_sample_nonmonotone")); continue
            # Sampled monotonicity is a diagnostic, not a certified unique root.
            lo,hi=0.,1.
            for _ in range(48):
                m=(lo+hi)/2
                if read(m)["Kbar"]<target: lo=m
                else: hi=m
            v=read((lo+hi)/2)
            vol=hist[i]["metric_volume"]["stages"]
            f=(target-seq[i])/(seq[i+1]-seq[i])
            linear=vol[0]["V"]+f*(vol[2]["V"]-vol[0]["V"])
            rows.append(dict(K=target,status="sampled_bracket_diagnostic_only",V=v["V"],
                linear_V=linear,dense_minus_linear=v["V"]-linear,Kspread=v["Kspread"],
                bracket_K=seq[i+1]-seq[i],bracket_tau=h))
        result[n]=rows
    return result


def experiment(outdir,ops,vacuum):
    k,initial,z0,k0,gate0=_initial_gate(ops,vacuum)
    ends=[]
    launch=outdir/"checkpoint-step2.jsonl"
    for n in N:
        s,z,kd,hist=deepcopy(initial),z0,k0,()
        for j in range(n):
            s,z,kd,hist=step(k,s,z,kd,r2.DT/n,hist)
            if n==4 and j==1:
                launch.write_bytes(packed(s,z,kd,hist,4,2))
                try:
                    step(k,s,z,kd,r2.DT/4,hist,veto=lambda _:False)
                except core.Refused as exc:
                    if str(exc)!="bounded late veto":
                        raise
                else:
                    raise AssertionError("late veto accepted")
                if packed(s,z,kd,hist,4,2)!=launch.read_bytes():
                    raise AssertionError("late veto changed checkpoint")
        ends.append((s,z,kd,hist))
        (outdir/f"endpoint-arm{n}.jsonl").write_bytes(packed(s,z,kd,hist,n,n))
    if r2.DT!=WALL_TIME_TARGET or any(e[-1][-1]["clock"]["tau1"]!=WALL_TIME_TARGET for e in ends):
        raise AssertionError("not an exact common wall-time endpoint")
    args=[sys.executable,"-s","-B",str(Path(__file__).resolve()),"resume",str(launch)]
    child=subprocess.check_output(args)
    expect=packed(*ends[-1],4,4)
    if child!=expect:
        raise AssertionError("fresh process differs")
    stale=subprocess.run([*args,"3"],capture_output=True)
    if (stale.returncode,stale.stdout,stale.stderr)!=(1,b"",b"checkpoint ruler/tick mismatch\n"):
        raise AssertionError("wrong stale-tick result")
    (outdir/"endpoint-step4.jsonl").write_bytes(expect)
    arms={n:_arm(e[3]) for n,e in zip(N,ends,strict=True)}
    score=_scores(ends)
    # A curvature/lapse or roundoff limitation is reported, not a silently
    # widened band. Only resolved primary out-of-band results fail the order.
    primary=("D_p","S_p","Pi")
    statuses=[score[k]["status"] for k in primary]
    verdict=("out_of_band" if "out_of_band" in statuses else
             "unresolved" if "unresolved" in statuses else "in_band")
    return dict(arms=arms,direct_gate0=gate0,order=score,primary=primary,verdict=verdict,
        tau_wall=WALL_TIME_TARGET,coordinate_times={n:e[0].t for n,e in zip(N,ends,strict=True)},
        primary_interpolation_allowance=0,matched_K=matched_K(ends))


if __name__=="__main__":
    if len(sys.argv)==2 and sys.argv[1]=="admit":
        attest(evolution=False)
        print("ADMITTED_TRACKED_ONLY_NO_EVOLUTION")
        raise SystemExit(0)
    if len(sys.argv)<3 or sys.argv[1] not in ("experiment","resume"):
        raise SystemExit("use admit, experiment <fresh output-dir>, or resume <checkpoint>")
    ops,vacuum=attest(evolution=True)
    if sys.argv[1]=="resume":
        tick=int(sys.argv[3]) if len(sys.argv)==4 else 2
        try:
            k,s,z,kd,hist=unpack(Path(sys.argv[2]).read_bytes(),n=4,tick=tick,ops=ops,vacuum=vacuum)
        except ValueError as exc:
            raise SystemExit(str(exc))
        for _ in range(tick,4):
            s,z,kd,hist=step(k,s,z,kd,r2.DT/4,hist)
        sys.stdout.buffer.write(packed(s,z,kd,hist,4,4))
    elif sys.argv[1]=="experiment":
        out=Path(sys.argv[2])
        out.mkdir()
        record=experiment(out,ops,vacuum)
        print(json.dumps(record,sort_keys=True,allow_nan=False))
        if record["verdict"]=="out_of_band":
            raise SystemExit(2)
    else:
        raise SystemExit("use experiment <fresh output-dir> or resume <tick-2 checkpoint>")
