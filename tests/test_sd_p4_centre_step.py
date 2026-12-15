"""Centre-only exact flat ruler and process-boundary restart fixture."""
from dataclasses import replace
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

from engine.sd_p4_centre_step import CentreMap, FrozenCentreStepper, RadialPacket
from engine.sd_p4_force_step import Transfer
from engine.sd_p4_step import StepRefused, _canonical


ROOT=Path(__file__).resolve().parents[1]
P0=3*sqrt(2)/4
ENERGY=5*sqrt(2)/4


def background(dr=.5):
    def z():
        return np.zeros(4)

    def one():
        return np.ones(4)

    return (NS(centers=dr*(np.arange(4)+.5)),
            NS(a=one(),b=one(),X=one(),alpha=one(),beta=z(),Aa=z(),K=z(),Lambda=z(),B=z()),
            NS(S=z(),PS=z(),D=z(),PD=z(),phi=z(),Pi=z()),
            NS(dark_matter=NS(rest=z(),energy_t=z(),momentum_r=z()),
               baryons=None,radiation=None,charged_dust=None))


def launch(dt,packet=None,*,dr=.5,slice_=None,enabled=True):
    return FrozenCentreStepper(*(background(dr) if slice_ is None else slice_),active=(0,1),
                               dt=dt,packets=(packet or RadialPacket("D",1,.75,-P0,1.,1),),
                               enabled=enabled)


def dyadic_launch():
    h=.5
    v=P0/hypot(sqrt(2.),P0)
    return launch(h,RadialPacket("D",0,h*v,-P0,1.,1))


def child(action,checkpoint,final):
    kernel=dyadic_launch()
    if action=="checkpoint":
        checkpoint.write_bytes(kernel.encode(kernel.step(kernel.initialize())))
    else:
        state=kernel.resume(checkpoint.read_bytes(),expected_step=1)
        final.write_bytes(kernel.encode(kernel.step(state)))


class CentreTests(unittest.TestCase):
    def near(self,actual,expected):
        # Rational straight-path witness with a fixed arithmetic allowance;
        # exact integer, sign, bit-parity and event-count checks are separate.
        self.assertLessEqual(abs(actual-expected),32*ulp(max(1.,abs(expected))))

    def test_full_step_round_trip_chart_and_face_ledgers(self):
        for side in (1,-1):
            with self.subTest(initial_side=side):
                kernel=launch(2.5,RadialPacket("D",1,.75*side,-P0*side,1.,side))
                seed=kernel.initialize()
                out=kernel.step(seed)
                self.assertEqual(len(out.packets),1)
                end=out.packets[0]
                self.assertEqual((end.owner,end.side,end.p_x,end.p_r,end.weight,end.l2),
                                 (1,-side,-P0*side,P0,1.,0.))
                self.near(end.r,.75)
                inward,centre,outward=out.ledger[0]
                self.assertIs(type(centre),CentreMap)
                self.assertIs(type(inward),Transfer)
                self.assertIs(type(outward),Transfer)
                self.assertEqual([(inward.face,inward.donor,inward.receiver),
                                  (outward.face,outward.donor,outward.receiver)],[(1,1,0),(1,0,1)])
                self.assertEqual((centre.owner,centre.pre_side,centre.post_side),(0,side,-side))
                self.assertEqual((inward.ordinal,centre.ordinal,outward.ordinal),(0,1,2))
                self.near(inward.t,5/12)
                self.near(centre.t,5/4)
                self.near(outward.t,25/12)
                for row,direction in ((inward,-1),(outward,1)):
                    self.assertEqual(row.debit,tuple(-v for v in row.credit))
                    self.assertEqual((row.oriented[0],row.oriented[3],row.oriented[4]),
                                     (direction,P0,0.))
                    self.near(row.oriented[2],direction*ENERGY)
                for k in (0,1,2,4):
                    self.assertEqual(fsum((inward.oriented[k],outward.oriented[k])),0.)
                oriented=fsum((inward.oriented[3],outward.oriented[3]))
                self.assertEqual(oriented,2*P0)
                # Cell 0 is empty at both ends; all its outward momentum
                # divergence is a chart term. Cell 1 has no chart or force term.
                self.assertEqual(0.+oriented,centre.chart_delta_p)
                self.assertEqual(end.p_r-seed.packets[0].p_r-oriented,0.)

    def test_fresh_process_at_literal_zero_and_atomic_late_veto(self):
        kernel=dyadic_launch()
        seed=kernel.initialize()
        before=kernel.encode(seed)
        crossing=kernel.step(seed)
        (change,)=crossing.ledger[0]
        self.assertIs(type(change),CentreMap)
        self.assertEqual((change.t,crossing.packets[0].x,crossing.packets[0].side,
                          crossing.packets[0].owner,crossing.packets[0].p_r),(.5,0.,-1,0,P0))

        def late_veto(staged):
            self.assertEqual(staged,crossing)
            return False

        with self.assertRaisesRegex(StepRefused,"late centre veto"):
            kernel.step(seed,veto=late_veto)
        self.assertEqual(kernel.encode(seed),before)
        final=kernel.step(crossing)
        self.assertEqual(final.ledger[1],())
        with tempfile.TemporaryDirectory() as tmp:
            chk,out=Path(tmp)/"checkpoint.json",Path(tmp)/"out.json"
            script=("import runpy,sys; from pathlib import Path; "
                    "f=runpy.run_path(sys.argv[1]); "
                    "f['child'](sys.argv[2],Path(sys.argv[3]),Path(sys.argv[4]))")
            for action in ("checkpoint","resume"):
                subprocess.run([sys.executable,"-B","-c",script,str(Path(__file__).resolve()),
                                action,str(chk),str(out)],cwd=ROOT,check=True,timeout=30)
                self.assertEqual(chk.read_bytes(),kernel.encode(crossing))
            self.assertEqual(out.read_bytes(),kernel.encode(final))

    def test_full_transaction_veto_and_hold_at_outer_guard_is_not_a_wall(self):
        kernel=launch(2.5)
        seed=kernel.initialize()
        before=kernel.encode(seed)
        def veto(staged):
            self.assertEqual(tuple(type(x) for x in staged.ledger[-1]),
                             (Transfer,CentreMap,Transfer))
            return True
        with self.assertRaisesRegex(StepRefused,"late centre veto"):
            kernel.step(seed,veto=veto)
        self.assertEqual(kernel.encode(seed),before)
        h=.5
        dr=h*(P0/hypot(sqrt(2.),P0))
        # Exact affine endpoint at 2*dr, the start of the outer guard.
        guarded=launch(h,RadialPacket("D",1,dr,P0,1.,1),dr=dr)
        state=guarded.initialize()
        before=guarded.encode(state)
        with self.assertRaisesRegex(StepRefused,"outer guard"):
            guarded.step(state)
        self.assertEqual(guarded.encode(state),before)

    def test_invalid_seed_unsupported_l2_and_mutated_background(self):
        with self.assertRaisesRegex(StepRefused,"explicit opt-in"):
            launch(.5,enabled=False)
        with self.assertRaisesRegex(StepRefused,"L²=0"):
            launch(.5,RadialPacket("D",1,.75,-P0,1.,1,8.))
        with self.assertRaisesRegex(StepRefused,"nonzero x"):
            launch(.5,RadialPacket("D",0,0.,-P0,1.,-1))
        bg=background()
        kernel=launch(.5,slice_=bg)
        initial=kernel.initialize()
        bg[1].alpha[1]=.9
        with self.assertRaisesRegex(StepRefused,"flat frozen"):
            kernel.step(initial)

    def test_step_refuses_missing_older_map_even_when_latest_stage_is_valid(self):
        kernel=dyadic_launch()
        first=kernel.step(kernel.initialize())
        (centre,)=first.ledger[0]
        self.assertIs(type(centre),CentreMap)
        second=kernel.step(first)
        self.assertEqual(second.ledger,(first.ledger[0],()))
        before=kernel.encode(second)

        # Nonvacuous: the intact counterpart advances and books the outward face.
        third=kernel.step(second)
        (outward,)=third.ledger[-1]
        self.assertIs(type(outward),Transfer)
        self.assertEqual((outward.face,outward.donor,outward.receiver),(1,0,1))
        self.assertEqual(third.ledger[:2],second.ledger)

        corrupt=replace(second,ledger=((),()))
        with self.assertRaisesRegex(StepRefused,"ledger history differs"):
            kernel.step(corrupt)
        with self.assertRaisesRegex(StepRefused,"ledger history differs"):
            kernel.encode(corrupt)
        self.assertEqual(kernel.encode(second),before)

    def test_checkpoint_refuses_rehash_with_duplicate_chart_event(self):
        kernel=dyadic_launch()
        state=kernel.step(kernel.initialize())
        raw=kernel.encode(state)
        env=json.loads(raw)
        row=env["data"]["ledger"][0]
        row.append(dict(row[0]))
        env["sha256"]=sha256(_canonical(env["data"])).hexdigest()
        with self.assertRaisesRegex(StepRefused,"checkpoint"):
            kernel.resume(_canonical(env),expected_step=1)
        with self.assertRaisesRegex(StepRefused,"checkpoint"):
            kernel.resume(raw,expected_step=0)
        self.assertEqual(kernel.resume(raw,expected_step=1),state)
