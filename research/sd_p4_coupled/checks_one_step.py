"""First-run controls. No default pytest collection outside explicit path."""
from dataclasses import asdict, is_dataclass
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import engine
from engine import production_kernel as native, v55_pirk_adapter as adapter
from engine.sd_p4_zero_step import _signature
import one_step
from one_step import GEOM, SCALAR, Packet, Refused, advance

BASE = "fccb3c33f41549481b71c6d3a90d2254862ce31c"
DT = 2**-10
HELD = b"held-unchanged/not-a-source"
HERE = Path(__file__).resolve().parent
Q = GEOM+("alpha","beta","B")


VENDOR = "d6052d605673ce9d82cdc99b0df79855fa2ea215"


def _attest():
    if os.environ.get("P4_ONE_STEP_REVIEW_RUN")!="1":
        raise SystemExit("explicit reviewed-run switch required")
    if Path(one_step.__file__).resolve()!=HERE/"one_step.py":
        raise SystemExit("wrong harness import")
    root = Path(os.environ["P4_EXPECT_ROOT"]).resolve(strict=True)
    if Path(engine.__file__).resolve()!=root/"engine/__init__.py":
        raise SystemExit("engine import is outside the selected checkout")
    vendor = root/"vendor/bb-palatini-unified-r0"
    def git(directory,*args):
        return subprocess.check_output(["git","-C",str(directory),*args],text=True).strip()
    for directory,head in ((root,BASE),(vendor,VENDOR)):
        if git(directory,"rev-parse","HEAD")!=head or git(
            directory,"status","--porcelain","--untracked-files=no"
        ):
            raise SystemExit("base or vendor pin/cleanliness mismatch")
    if Path(adapter.VENDOR).resolve()!=vendor.resolve() or any(
        not Path(m.__file__).resolve().is_relative_to(vendor.resolve())
        for m in adapter.vendor_modules()):
        raise SystemExit("vendor import is outside the selected checkout")


@pytest.fixture(scope="session",autouse=True)
def _review_preflight():
    _attest()


def fixture():
    k = native.V55ProductionKernel()
    s = k.initialize(resolution=24, r_max=12., include_radiation=True, outer_edge="open_edge")
    for n in Q:
        getattr(s.geometry,n)[:] = 1 if n in ("a","b","X","alpha") else 0
    s.geometry.K[:] = -2**-12
    support = np.maximum(0.,1-((s.grid.centers-3.5)/2.5)**2)**4
    for n in SCALAR:
        getattr(s.scalars,n)[:] = 0
    s.scalars.phi[:] = support/1024
    s.scalars.Pi[:] = support/512
    for n in ("rest","energy_t","momentum_r"):
        getattr(s.matter.dark_matter,n)[:] = 0
    z = (Packet("D1","d",1/128,3-DT/4,1.,5),
         Packet("S1","free_s",1/256,4.125,-.75,8))
    return k,s,z


def _plain(x):
    if isinstance(x,bytes):
        return {"bytes":x.hex()}
    if is_dataclass(x):
        return _plain(asdict(x))
    if isinstance(x,np.ndarray):
        return dict(dtype=x.dtype.str, shape=x.shape, hex=x.tobytes().hex())
    if isinstance(x,np.generic):
        return _plain(x.item())
    if isinstance(x,float):
        return x.hex()
    if isinstance(x,dict):
        return {k:_plain(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):
        return [_plain(v) for v in x]
    return x


def _json(x):
    return json.dumps(_plain(x),sort_keys=True,allow_nan=False,separators=(",",":")).encode()


def _state(s):
    return _json(dict(grid=(s.grid.n,s.grid.dr,s.grid.r_max),
        slice=_signature(s.grid,s.geometry,s.scalars,s.matter),
        t=s.t,tau=s.tau,e_folds=s.e_folds,cycle=s.cycle,history=s.history,
        handoffs=s.handoffs,lnv=s.ln_proper_volume_initial))


def _checkpoint(s,z):
    # Only the reviewed tick-0 fixture is accepted in this experiment; the
    # child reconstructs and authenticates every operand, not just a run label.
    return _json(dict(base=BASE,tick=0,dt=DT,held=HELD.hex(),z=z,
        accepted=_state(s).hex(),sha=sha256(_state(s)).hexdigest(),sources={
        n:sha256((HERE/n).read_bytes()).hexdigest() for n in ("one_step.py","checks_one_step.py")}))


def _restore(path, s, z):
    prior=Path(path).read_bytes()
    if json.loads(prior).get("tick")!=0:
        raise SystemExit("review checkpoint tick mismatch")
    if prior!=_checkpoint(s,z):
        raise SystemExit("incompatible tick-0 review checkpoint")
    saved=json.loads(bytes.fromhex(json.loads(prior)["accepted"]))
    fields=[getattr(obj,key) for obj,keys in ((s.geometry,
        ("a","b","X","alpha","beta","Aa","K","Lambda","B")),
        (s.scalars,SCALAR)) for key in keys]
    fields.extend(getattr(getattr(s.matter,species),key)
        for species in ("dark_matter","baryons","radiation")
        for key in ("rest","energy_t","momentum_r"))
    for actual,(shape,dtype,buf) in zip(fields,saved["slice"][1:-1],strict=True):
        actual[:]=np.frombuffer(bytes.fromhex(buf["bytes"]),dtype=dtype).reshape(shape)
    z=tuple(Packet(x["ident"],x["species"],*(float.fromhex(x[k])
        for k in ("w","r","p")),x["cell"]) for x in json.loads(prior)["z"])
    if _checkpoint(s,z)!=prior:
        raise SystemExit("checkpoint readback drift")
    return s,z


def _result(out):
    s,z,ledger=out
    return _json(dict(state=sha256(_state(s)).hexdigest(),z=z,ledger=ledger))


def test_one_step_and_late_veto_and_restart(tmp_path):
    k,s,z=fixture()
    before=_state(s)
    checkpoint=_checkpoint(s,z)
    staged=[]
    def veto(ledger):
        staged.append(_json(ledger))
        return False  # Any non-None veto, including False.
    with pytest.raises(Refused,match="late veto"):
        advance(k,s,DT,enabled=True,packets=z,held=HELD,veto=veto)
    assert _state(s)==before and _checkpoint(s,z)==checkpoint
    out=advance(k,s,DT,enabled=True,packets=z,held=HELD)
    new,z1,ledger=out
    assert _json(ledger)==staged[0]
    assert _state(s)==before and new.t==s.t+DT
    assert ledger["number"] == {"d":1/128,"free_s":1/256}
    assert ledger["crossings"] == (("D1","d",5,6,-1/128,1/128),)
    assert ledger["held"]==HELD.hex() and ledger["outward_particles"]==0
    assert abs(ledger["outward_scalar"]) <= 1e-14
    assert np.any(new.scalars.phi != s.scalars.phi)
    assert np.any(new.geometry.X != s.geometry.X)
    assert np.any(new.geometry.alpha != s.geometry.alpha)
    live,frozen=ledger["feedback"]
    assert all(max(abs(a-b) for a,b in zip(x,y))>1e-11 for x,y in zip(live,frozen))
    assert len(ledger["constraints"])==3
    assert all(np.isfinite(v) for stage in ledger["constraints"] for v in stage.values())
    pin=tmp_path/"step0.json"
    pin.write_bytes(checkpoint)
    args=[sys.executable,"-B",str(Path(__file__).resolve()),"resume",str(pin)]
    assert subprocess.check_output(args)==_result(out)
    pin.write_bytes(checkpoint.replace(b'"tick":0',b'"tick":1'))
    bad=subprocess.run(args,capture_output=True)
    assert bad.returncode==1 and bad.stdout==b"" and bad.stderr==b"review checkpoint tick mismatch\n"
    print(_result(out).decode())


def test_flagoff_same_entry():
    k=native.V55ProductionKernel()
    a=k.initialize(resolution=24,r_max=12.,include_radiation=True,outer_edge="open_edge")
    b=k.initialize(resolution=24,r_max=12.,include_radiation=True,outer_edge="open_edge")
    assert _state(advance(k,a,DT)) == _state(k.step(b,DT))


if __name__=="__main__":
    _attest()
    if sys.argv[1:] == ["legacy"]:
        k=native.V55ProductionKernel()
        s=k.initialize(resolution=24,r_max=12.,include_radiation=True,outer_edge="open_edge")
        out = k.step(s,DT) if os.getenv("P4_CLEAN_BASE")=="1" else advance(k,s,DT)
        sys.stdout.buffer.write(_state(out))
    else:
        k,s,z=fixture()
        if len(sys.argv)!=3 or sys.argv[1]!="resume":
            raise SystemExit("incompatible tick-0 review checkpoint")
        s,z=_restore(sys.argv[2],s,z)
        sys.stdout.buffer.write(_result(advance(k,s,DT,enabled=True,packets=z,held=HELD)))


def test_flat_zero_and_reflected_phi_gradient():
    from one_step import _particle
    from engine.model_constants import BETA_DM
    _,s,ps=fixture()
    z=ps[0]
    s.scalars.phi[:]=0
    H,v,F,_=_particle(s,z)
    assert H==pytest.approx(np.sqrt(3),abs=2e-15)
    assert v==pytest.approx(1/np.sqrt(3),abs=2e-15)
    assert F==0
    slope=1/128
    for sign in (1,-1):
        s.scalars.phi[:]=sign*slope*(s.grid.centers-3)
        _,_,force,_=_particle(s,z)
        i=5
        e0,e1=(np.sqrt(1+2*np.exp(-2*BETA_DM*s.scalars.phi[j])) for j in (i,i+1))
        assert force==pytest.approx(-(e1-e0)/s.grid.dr,abs=2e-15)
        assert force*sign*BETA_DM>0


@pytest.mark.parametrize("fault",["missing scalar","missing material","both doubled","wrong common weight"])
def test_exchange_faults_refuse(monkeypatch,fault):
    import one_step as step
    k,s,z=fixture()
    old=_state(s)
    prepare=step._prepare
    source=step._source
    condition=step._condition
    rhs=k._rhs
    from dataclasses import replace
    def wrong_weights(g,q,f,m,rows,*args,**kw):
        # Shared error in native stress, actual legs and native scalar charge.
        return prepare(g,q,f,m,tuple(replace(row,number=row.number*1.25) for row in rows),
                       *args,**kw)
    def bad_condition(k, state, packets, *, compare_gravity=False):
        # Perturb the actual source binding carried out of midpoint only.
        if fault in ("missing material","both doubled") and compare_gravity:
            kd,(token,V,rows,legs),shadow=condition(k,state,packets,compare_gravity=True)
            legs=legs[1:] if fault=="missing material" else tuple(
                replace(leg,matter_energy=2*leg.matter_energy,scalar_energy=2*leg.scalar_energy)
                for leg in legs)
            return kd,(token,V,rows,legs),shadow
        if fault=="wrong common weight" and compare_gravity:
            with monkeypatch.context() as mp:
                mp.setattr(step,"_prepare",wrong_weights)
                provisional=(condition(k,state,packets,compare_gravity=True),source(state,packets))
            (kd,_,shadow),(token,V,rows,legs)=provisional
            return kd,(token,V,tuple(replace(row,number=row.number*1.25) for row in rows),legs),shadow
        return condition(k,state,packets,compare_gravity=compare_gravity)
    def bad_rhs(stage, *, p4_zero_step):
        f,m,d=rhs(stage,p4_zero_step=p4_zero_step)
        if fault in ("missing scalar","both doubled") and stage.t==s.t+DT/2:
            bare=step.scalar_rhs_arrays(stage.grid,stage.geometry,stage.scalars)
            f.Pi[:]=bare.Pi+(0 if fault=="missing scalar" else 2)*(f.Pi-bare.Pi)
        return f,m,d
    monkeypatch.setattr(step,"_condition",bad_condition)
    monkeypatch.setattr(k,"_rhs",bad_rhs)
    message={"missing scalar":"scalar energy leg", "missing material":"material leg",
             "both doubled":"material energy leg", "wrong common weight":"deposited weight"}
    with pytest.raises(Refused,match=message[fault]):
        advance(k,s,DT,enabled=True,packets=z,held=HELD)
    assert _state(s)==old


def test_same_input_without_gravity_source_refuses(monkeypatch):
    import one_step as step
    k,s,z=fixture()
    old=_state(s)
    monkeypatch.setattr(step,"_gravity_binding",lambda state, _:step._source(state, ())[0])
    with pytest.raises(Refused,match="packet stress feedback missing"):
        advance(k,s,DT,enabled=True,packets=z,held=HELD)
    assert _state(s)==old


def test_frozen_rate_substitution_refuses(monkeypatch):
    import one_step as step
    k,s,z=fixture()
    old=_state(s)
    rates,trial=step._rates,step._trial
    calls=[]
    def capture(k,state,roster,src):
        calls.append((state,roster))
        return rates(k,state,roster,src)
    def substitute(k,state,roster,h,rs):
        if h==DT:
            start=calls[0][0]
            replacement=tuple(step._particle(start,row)[1:3] for row in calls[1][1])
            rs=(*rs[:3],replacement)
        return trial(k,state,roster,h,rs)
    monkeypatch.setattr(step,"_rates",capture)
    monkeypatch.setattr(step,"_trial",substitute)
    with pytest.raises(Refused,match="motion did not use live midpoint"):
        advance(k,s,DT,enabled=True,packets=z,held=HELD)
    assert _state(s)==old
