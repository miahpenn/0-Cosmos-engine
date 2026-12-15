"""Analytic open-edge witnesses. No wall reflection or live caller."""
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
import json
from math import fsum, hypot, sqrt, ulp
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace as NS
import unittest

import numpy as np

from engine.lattice_wall import LatticeNativeWallGrid, is_lattice_wall
from engine.sd_p4_centre_step import CentreMap, FrozenCentreStepper, RadialPacket
from engine.sd_p4_force_step import Transfer
from engine.sd_p4_open_step import ExteriorExit, FrozenOpenStepper
from engine.sd_p4_step import StepRefused, _canonical


ROOT=Path(__file__).resolve().parents[1]
P0=3*sqrt(2)/4
E0=5*sqrt(2)/4


def background(dr,n):
    def z():
        return np.zeros(n)
    def one():
        return np.ones(n)
    return (NS(centers=dr*(np.arange(n)+.5)),
            NS(a=one(),b=one(),X=one(),alpha=one(),beta=z(),Aa=z(),K=z(),Lambda=z(),B=z()),
            NS(S=z(),PS=z(),D=z(),PD=z(),phi=z(),Pi=z()),
            NS(dark_matter=NS(rest=z(),energy_t=z(),momentum_r=z()),
               baryons=None,radiation=None,charged_dust=None))


def setup(dt,packets,dr=.5,active=(0,1),*,enabled=True,grid=None):
    bg=background(dr,len(active)+2)
    if grid is not None:
        bg=(grid,*bg[1:])
    return FrozenOpenStepper(*bg,active=active,packets=packets,dt=dt,enabled=enabled)


def exact_edge(side=1):
    h=.5
    dr=h*(P0/hypot(sqrt(2.),P0))
    return setup(h,(RadialPacket("D",1,side*dr,side*P0,1.,side),),dr)


def child(action,checkpoint,final,side):
    op=exact_edge(side)
    if action=="checkpoint":
        checkpoint.write_bytes(op.encode(op.step(op.initialize())))
    else:
        restored=op.resume(checkpoint.read_bytes(),expected_step=1)
        final.write_bytes(op.encode(op.step(restored)))


class OpenTests(unittest.TestCase):
    def near(self,value,want):
        self.assertLessEqual(abs(value-want),32*ulp(max(1.,abs(want))))

    def test_outgoing_two_orientations_credit_exterior_only_once(self):
        for side in (1,-1):
            with self.subTest(side=side):
                op=setup(10/3,(RadialPacket("D",4,side*2.,side*P0,1.,side),),active=tuple(range(6)))
                state=op.step(op.initialize())
                self.assertEqual(state.packets,())
                face,exit=state.ledger[0]
                self.assertIs(type(face),Transfer)
                self.assertIs(type(exit),ExteriorExit)
                self.assertEqual(state.exterior,(exit,))
                self.assertEqual((face.face,face.donor,face.receiver),(5,4,5))
                self.near(face.t,5/6)
                self.near(exit.t,5/3)
                self.near(float(Fraction(*exit.exact_t)),5/3)
                self.assertEqual((exit.donor,exit.receiver,exit.radius,exit.side),(5,"EXTERNAL",3.,side))
                for v,w in zip(exit.credit,(1.,sqrt(2.),E0,P0,0.),strict=True):
                    self.near(v,w)
                self.assertEqual(exit.debit,tuple(-x for x in exit.credit))
                self.assertEqual(face.credit,exit.credit)
                next_state=op.step(state)
                self.assertEqual(next_state.packets,())
                self.assertEqual(next_state.exterior,(exit,))
                self.assertEqual(next_state.ledger,(state.ledger[0],()))

    def test_exact_endpoint_fresh_process_restart(self):
        for side in (1,-1):
            with self.subTest(side=side), tempfile.TemporaryDirectory() as tmp:
                op=exact_edge(side)
                first=op.step(op.initialize())
                (exit,)=first.ledger[0]
                self.assertEqual((exit.t,exit.exact_t,exit.side),(.5,(1,2),side))
                self.assertEqual(first.packets,())
                final=op.step(first)
                self.assertEqual(final.ledger[1],())
                self.assertEqual(final.exterior,(exit,))
                chk,out=Path(tmp)/"checkpoint.json",Path(tmp)/"out.json"
                script=("import runpy,sys; from pathlib import Path; "
                        "f=runpy.run_path(sys.argv[1]); "
                        "f['child'](sys.argv[2],Path(sys.argv[3]),Path(sys.argv[4]),int(sys.argv[5]))")
                for action in ("checkpoint","resume"):
                    subprocess.run([sys.executable,"-B","-c",script,str(Path(__file__).resolve()),
                                    action,str(chk),str(out),str(side)],
                                   cwd=ROOT,check=True,timeout=30)
                    self.assertEqual(chk.read_bytes(),op.encode(first))
                self.assertEqual(out.read_bytes(),op.encode(final))

    def test_centre_to_edge_ledgers_and_late_veto(self):
        op=setup(3.,(RadialPacket("D",1,.75,-P0,1.,1),))
        before=op.initialize()
        raw=op.encode(before)
        out=op.step(before)
        inward,chart,outward,exit=out.ledger[0]
        self.assertEqual(tuple(type(e) for e in out.ledger[0]),(Transfer,CentreMap,Transfer,ExteriorExit))
        for e,t in zip(out.ledger[0],(5/12,5/4,25/12,35/12),strict=True):
            self.near(e.t,t)
        self.assertEqual([e.ordinal for e in out.ledger[0]],[0,1,2,3])
        self.assertEqual((inward.face,inward.donor,inward.receiver),(1,1,0))
        self.assertEqual((outward.face,outward.donor,outward.receiver),(1,0,1))
        self.assertEqual((chart.owner,chart.chart_delta_p),(0,2*P0))
        self.assertEqual((exit.donor,exit.receiver),(1,"EXTERNAL"))
        self.assertEqual(out.packets,())
        self.assertEqual(out.exterior,(exit,))
        f=fsum((inward.oriented[3],outward.oriented[3]))
        self.assertEqual(0.+f,chart.chart_delta_p)  # cell 0
        self.assertEqual(P0+exit.credit[3]-f,0.)    # cell 1, no physical force
        self.assertEqual(P0+exit.credit[3],chart.chart_delta_p)
        for k,want in ((0,1.),(1,sqrt(2.)),(2,E0),(4,0.)):
            self.near(fsum((inward.oriented[k],outward.oriented[k])),0.)
            self.near(exit.credit[k],want)

        def veto(staged):
            self.assertEqual(staged,out)
            return False

        with self.assertRaisesRegex(StepRefused,"late open-edge veto"):
            op.step(before,veto=veto)
        self.assertEqual(op.encode(before),raw)

    def test_mixed_roster_and_global_event_order(self):
        leaving=RadialPacket("A",1,.75,P0,1.,1)
        staying=RadialPacket("B",0,.2,.2,2.,1)
        a=setup(.5,(leaving,staying))
        b=setup(.5,(staying,leaving))
        state=a.step(a.initialize())
        self.assertEqual(a.encode(state),b.encode(b.step(b.initialize())))
        self.assertEqual(tuple(p.id for p in state.packets),("B",))
        self.assertEqual(tuple(e.packet for e in state.exterior),("A",))
        second=a.step(state)
        self.assertEqual(second.ledger[0],state.ledger[0])
        self.assertEqual(second.exterior,state.exterior)
        self.assertEqual(fsum(p.weight for p in second.packets)+fsum(e.credit[0] for e in second.exterior),3.)
        mirror=replace(leaving,id="C",x=-leaving.x,p_x=-leaving.p_x,side=-1)
        op=setup(.5,(mirror,staying,leaving))
        out=op.step(op.initialize())
        self.assertEqual(tuple(e.packet for e in out.exterior),("A","C"))
        self.assertEqual(out.exterior[0].exact_t,out.exterior[1].exact_t)

    def test_old_exit_and_reappearance_refused_even_with_rehash(self):
        op=exact_edge()
        first=op.step(op.initialize())
        second=op.step(first)
        (exit,)=second.exterior
        good=op.step(second)
        self.assertEqual(good.ledger[-1],())
        self.assertEqual(good.exterior,(exit,))
        self.assertEqual(good.packets,())
        bad=(
            replace(second,exterior=()),
            replace(second,exterior=(replace(exit,credit=(2.,*exit.credit[1:])),)),
            replace(second,ledger=((),())),
            replace(second,exterior=(exit,exit)),
            replace(second,packets=op.initial),
        )
        for corrupt in bad:
            with self.subTest(corrupt=corrupt):
                with self.assertRaisesRegex(StepRefused,"open-edge"):
                    op.step(corrupt)
        for kind in ("delete_exterior","alter_exterior","erase_old_exit"):
            with self.subTest(kind=kind):
                envelope=json.loads(op.encode(second))
                body=envelope["data"]
                if kind=="delete_exterior":
                    body["exterior"]=[]
                elif kind=="alter_exterior":
                    body["exterior"][0]["credit"][0]=2.
                else:
                    body["ledger"][0]=[]
                envelope["sha256"]=sha256(_canonical(body)).hexdigest()
                with self.assertRaisesRegex(StepRefused,"checkpoint"):
                    op.resume(_canonical(envelope),expected_step=2)

    def test_refusals_and_centre_identity_stays_separate(self):
        p=RadialPacket("D",1,.75,P0,1.,1)
        with self.assertRaisesRegex(StepRefused,"explicit opt-in"):
            setup(.5,(p,),enabled=False)
        with self.assertRaisesRegex(StepRefused,"outer guard"):
            setup(.5,(replace(p,x=1.),))
        with self.assertRaisesRegex(StepRefused,"L²=0"):
            setup(.5,(replace(p,l2=1.),))
        wall=LatticeNativeWallGrid(4,2.)
        self.assertTrue(is_lattice_wall(wall))
        with self.assertRaisesRegex(StepRefused,"lattice wall"):
            setup(.5,(p,),grid=wall)
        center=FrozenCentreStepper(*background(.5,4),active=(0,1),packets=(p,),dt=.5,enabled=True)
        open_=setup(.5,(p,))
        raw=center.encode(center.initialize())
        with self.assertRaisesRegex(StepRefused,"checkpoint"):
            open_.resume(raw,expected_step=0)
        with self.assertRaisesRegex(StepRefused,"outer guard"):
            center.step(center.initialize())
