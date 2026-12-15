"""Analytic, frozen-domain contract for the explicit P4 transport entry point."""
from dataclasses import replace
from fractions import Fraction as F
from math import fsum, log, nextafter, ulp
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace as NS

import numpy as np
import pytest

import engine.sd_p4_step as p4
from engine.sd_p4_zero_step import Stream

ZERO = (0.,)*4
BETA = -.04
PHI = log(.5)/(-2*BETA)
TARGET = {1:{2:F(3,5),3:F(27,10),4:F(36,5)},
          -1:{3:F(27,20),4:F(24,5),5:F(45,4)}}


def vol(i):
    return F((i+1)**3-i**3,3)


def moment(n,sign=1):
    return (n,n,n*F(5,4),n*sign*F(3,4))


def fixture(n,phi=PHI):
    z=np.zeros(n)
    o=np.ones(n)
    grid=NS(centers=np.arange(n)+.5,d1=lambda field,parity: z)
    geom=NS(a=o,b=o,X=o,alpha=o,beta=z,Aa=z,K=z,Lambda=z,B=z)
    fields=NS(S=z,PS=z,D=z,PD=z,phi=np.full(n,phi),Pi=z)
    matter=NS(dark_matter=NS(rest=z,energy_t=z,momentum_r=z),
              baryons=None,radiation=None,charged_dust=None)
    return grid,geom,fields,matter


def lane(active,dt=.25,sign=1,ids=("D1",),phi=PHI):
    return p4.FrozenInteriorStepper(*fixture(max(active)+2,phi),
             active=active,beams=tuple(p4.Beam(i,sign*.75) for i in ids),
             dt=dt,beta=BETA,enabled=True)


def seed(i,id_="D1",n=1.,sign=1):
    return Stream(i,id_,"d",n,sign*.75,0.)


def near(got,exact,limit=8):
    ref=float(exact)
    assert abs(got-ref) <= limit*ulp(ref), (got,exact,limit)


def rate_vector(row,exact):
    for got,ref in zip(row,exact,strict=True):
        near(got,ref)


def cell_totals(snapshot,i):
    return tuple(fsum(vals[k] for (cell,_),vals in snapshot.stocks if cell==i)
                 for k in range(4))


def test_explicit_opt_in_and_frozen_slice():
    with pytest.raises(p4.StepRefused,match="explicit opt-in"):
        p4.FrozenInteriorStepper(*fixture(4),active=(1,2),beams=(p4.Beam("D1",.75),),dt=.25)
    bg=fixture(4)
    stepper=p4.FrozenInteriorStepper(*bg,active=(1,2),beams=(p4.Beam("D1",.75),),
                                     dt=.25,enabled=True)
    state=stepper.initialize((seed(1),))
    with pytest.raises(AttributeError,match="immutable"):
        stepper.dt=.125
    bg[2].phi[1]+=.01
    with pytest.raises(p4.StepRefused):
        stepper.step(state)
    with pytest.raises(p4.StepRefused):
        lane((1,2)).initialize((replace(seed(1),species="free_s"),))
    with pytest.raises(p4.StepRefused):
        lane((1,2)).initialize((replace(seed(1),L2=.5),))


def test_one_face_exact_amount_and_rejections():
    worker=lane((2,3,4)); start=worker.initialize((seed(2),))
    result=worker.step(start); (face,)=result.ledger[0]
    exact=moment(F(27,20))
    assert (face.face,face.donor,face.receiver)==(3,2,3)
    rate_vector(face.credit,exact)
    rate_vector(face.debit,tuple(-x for x in exact))
    near(face.debit[0]/float(vol(2)),-F(81,380))
    near(face.credit[0]/float(vol(3)),F(81,740))
    before=worker.encode(start)
    def veto(trial):
        assert trial==result
        raise p4.StepRefused("late veto")
    with pytest.raises(p4.StepRefused,match="late veto"):
        worker.step(start,veto=veto)
    assert worker.encode(start)==before
    overdraw=lane((2,3,4),dt=1.25); old=overdraw.initialize((seed(2),))
    before=overdraw.encode(old)
    with pytest.raises(p4.StepRefused,match="gross old-stock"):
        overdraw.step(old)
    assert overdraw.encode(old)==before


@pytest.mark.parametrize("sign",[1,-1])
def test_closing_cell_refuses_seed_and_credit_atomically(sign):
    worker=lane((1,2,3),sign=sign)
    donor,closing=(1,3) if sign==1 else (3,1)
    with pytest.raises(p4.StepRefused,match="seed in beam closing cell"):
        worker.initialize((seed(closing,sign=sign),))
    first=worker.step(worker.initialize((seed(donor,sign=sign),)))
    assert cell_totals(first,2)[0]>0 and cell_totals(first,closing)==ZERO
    before=worker.encode(first)
    with pytest.raises(p4.StepRefused,match="transfer into beam closing cell"):
        worker.step(first)
    assert worker.encode(first)==before


def four(sign,dt=.25):
    faces=tuple(TARGET[sign])
    worker=lane((1,2,3,4,5),dt,sign,tuple(f"D{f}" for f in faces))
    state=worker.initialize(seed(f-1 if sign==1 else f,f"D{f}",float(n),sign)
                            for n,f in enumerate(faces,1))
    return worker,state


def check_nets(book,sign):
    # The inward fixture is shifted one shell so its closing guard is not the centre.
    if sign==1:
        cells=range(1,5)
        expected=tuple(map(F,("-3/5","-21/10","-9/2","36/5")))
    else:
        cells=range(2,6)
        expected=tuple(map(F,("27/20","69/20","129/20","-45/4")))
    for i,e in zip(cells,expected,strict=True):
        net=tuple(fsum(x[k] for t in book
                       for c,x in ((t.donor,t.debit),(t.receiver,t.credit)) if c==i)
                  for k in range(4))
        rate_vector(net,moment(e,sign))
        near(net[0]/float(vol(i)),e/vol(i))


@pytest.mark.parametrize("sign",[1,-1])
def test_four_cell_signed_transfers(sign):
    worker,state=four(sign)
    result=worker.step(state); book=result.ledger[0]
    assert tuple(t.face for t in book)==tuple(TARGET[sign])
    assert cell_totals(result,5 if sign==1 else 1)==ZERO
    old=dict(state.stocks)
    after=dict(result.stocks)
    for t in book:
        lo,hi=t.face-1,t.face
        assert (t.donor,t.receiver)==((lo,hi) if sign==1 else (hi,lo))
        assert t.stream_id==f"D{t.face}"
        assert all(a+b==0 for a,b in zip(t.credit,t.debit,strict=True))
        expect=moment(TARGET[sign][t.face],sign)
        rate_vector(t.credit,expect)
        rate_vector(after[(t.receiver,t.stream_id)],expect)
        rate_vector(after[(t.donor,t.stream_id)],
                    tuple(v-x for v,x in zip(old[(t.donor,t.stream_id)],expect,strict=True)))
    check_nets(book,sign)
    for fault in (book[:1]+book,book[1:]):
        with pytest.raises(AssertionError):
            check_nets(fault,sign)


def test_four_cell_gross_overdraw_and_late_veto(monkeypatch):
    worker,state=four(1,dt=1.)
    before=worker.encode(state)
    with pytest.raises(p4.StepRefused,match="gross old-stock"):
        worker.step(state)
    assert worker.encode(state)==before
    worker,state=four(1)
    before=worker.encode(state)
    def veto(trial):
        assert len(trial.ledger[0])==3
        raise p4.StepRefused("late veto")
    with pytest.raises(p4.StepRefused,match="late veto"):
        worker.step(state,veto=veto)
    assert worker.encode(state)==before

    # Fixture-only fault injection: middle-cell inflow would make its net positive
    # but belongs to another beam and cannot fund the middle old-stock debit.
    original=p4._prepare
    def isolated(*a,**kw):
        source,rows,work,blocked=original(*a,**kw)
        def altered(row):
            # For synthetic old N values below, require incoming 1 and outgoing 3/2.
            number={2:1.,3:1.5,4:.25}[row.face]
            credit=tuple(float(x)/worker.dt for x in moment(number))
            return replace(row,receiver_delta=credit,donor_delta=tuple(-x for x in credit))
        return source,tuple(altered(row) for row in rows),work,blocked
    # The middle cell would end at 1 + 1 - 3/2 = 1/2 under a net-only guard.
    state=worker.initialize(seed(i,id_,float(F(stock)/vol(i)))
                            for i,id_,stock in ((1,"D2",2),(2,"D3",1),(3,"D4",1)))
    monkeypatch.setattr(p4,"_prepare",isolated)
    assert cell_totals(state,2)[0] + 1. - 1.5 == .5
    before=worker.encode(state)
    with pytest.raises(p4.StepRefused,match="gross old-stock"):
        worker.step(state)
    assert worker.encode(state)==before


def oracle(state,dt):
    # Independently reconstruct same-ID traces from the old extensive N.
    n={cell:F.from_float(vals[0])/vol(cell) for (cell,_),vals in state.stocks}
    found={}
    limited=0
    for face in range(2,9):
        donor=face-1
        if donor not in n:
            continue
        v=n[donor]
        if donor-1 in n and donor+1 in n:
            l,r=v-n[donor-1],n[donor+1]-v
            if l>0 and r>0:
                v+=min(l,r)/2
                limited+=1
            elif l<0 and r<0:
                v+=max(l,r)/2
                limited+=1
        found[face]=moment(F.from_float(dt)*face**2*F(3,5)*v)
    return found,limited


def six(worker,state,n):
    limited=0
    for _ in range(n):
        expected,count=oracle(state,worker.dt)
        limited+=count
        state=worker.step(state)
        assert tuple(t.face for t in state.ledger[-1])==tuple(expected)
        for t in state.ledger[-1]:
            rate_vector(t.credit,expected[t.face])
        for k,initial in enumerate(moment(F(7,3))):
            near(fsum(r[k] for _,r in state.stocks),initial,16)
        assert cell_totals(state,8)==ZERO
        assert tuple(sorted({i for (i,_),_ in state.stocks}))==tuple(range(1,2+state.index))
        for _,(n_,m,e,p) in state.stocks:
            assert n_>0
            rate_vector((m/n_,e/n_,p/n_),(1.,1.25,.75))
    return state,limited


def restart_child(src,dest):
    worker=lane(tuple(range(1,9)))
    state=worker.resume(Path(src).read_bytes(),expected_step=3)
    final,_=six(worker,state,3)
    Path(dest).write_bytes(worker.encode(final))


def test_six_steps_checkpoint_identity_and_fresh_process(tmp_path,monkeypatch):
    worker=lane(tuple(range(1,9))); start=worker.initialize((seed(1),))
    whole,count=six(worker,start,6)
    assert count==10
    initial,_=six(worker,start,3)
    checkpoint=worker.encode(initial)
    src,dst=tmp_path/"step3.json",tmp_path/"resumed.json"
    src.write_bytes(checkpoint)
    test_file=Path(__file__).resolve()
    parent=str(test_file.parents[1])
    env=dict(os.environ,PYTHONPATH=os.pathsep.join(p for p in
              (parent,os.environ.get("PYTHONPATH")) if p))
    cmd="import runpy,sys; runpy.run_path(sys.argv[1])['restart_child'](*sys.argv[2:])"
    subprocess.run([sys.executable,"-c",cmd,str(test_file),str(src),str(dst)],
                   cwd=parent,env=env,check=True)
    assert dst.read_bytes()==worker.encode(whole)

    for changed in (lane(tuple(range(1,9)),dt=.125),
                    lane(tuple(range(1,9)),ids=("D2",)),
                    lane(tuple(range(1,9)),phi=PHI+.01),
                    lane(tuple(range(1,8)))):
        with pytest.raises(p4.StepRefused,match="checkpoint"):
            changed.resume(checkpoint,expected_step=3)
    with pytest.raises(p4.StepRefused,match="checkpoint"):
        worker.resume(checkpoint,expected_step=2)
    pins=p4._source_pins()
    monkeypatch.setattr(p4,"_source_pins",lambda:{**pins,"valencia.py":"0"*64})
    with pytest.raises(p4.StepRefused,match="checkpoint"):
        lane(tuple(range(1,9))).resume(checkpoint,expected_step=3)


def test_both_cfl_sides_are_transactional():
    a=tuple(range(1,9))
    probe=lane(a)
    assert probe.cfl_cap==F(35,54)
    lo,hi=nextafter(float(probe.cfl_cap),0.),nextafter(float(probe.cfl_cap),float("inf"))
    for dt,refused in ((lo,False),(hi,True)):
        worker=lane(a,dt=dt); old=worker.initialize((seed(1),))
        before=worker.encode(old)
        if refused:
            with pytest.raises(p4.StepRefused,match="CFL limit"):
                worker.step(old)
            assert worker.encode(old)==before
        else:
            assert worker.step(old).index==1
