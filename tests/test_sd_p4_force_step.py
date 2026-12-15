"""Standalone force/transport witness. No caller, centre or wall."""
from dataclasses import replace
from math import fsum, sqrt
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch

import numpy as np

from engine.sd_p4_force_step import (
    FrozenForceStepper, Packet, StepRefused, _Cubic, _crossings,
)


def slice_at_rest():
    z = lambda: np.zeros(7)
    one = lambda: np.ones(7)
    grid = NS(centers=(np.arange(7)+0.5)*0.75)
    geometry = NS(a=one(), b=one(), X=one(), alpha=one(), beta=z(),
                  Aa=z(), K=z(), Lambda=z(), B=z())
    fields = NS(S=z(), PS=z(), D=z(), PD=z(), phi=z(), Pi=z())
    matter = NS(dark_matter=NS(rest=z(),energy_t=z(),momentum_r=z()),
                baryons=None,radiation=None,charged_dust=None)
    return grid,geometry,fields,matter


def exact(t,owner,id="D"):
    r = sqrt(4 + t*t/2)
    return Packet(id,owner,r,t/r,1.,8.)


def stepper(dt, t0=-4., packets=None, background=None, enabled=True, beta=-0.04):
    return FrozenForceStepper(*(background if background is not None else slice_at_rest()),
                              active=(2,3,4),packets=(exact(t0,4),) if packets is None else packets,
                              t0=t0,dt=dt,beta=beta,enabled=enabled)


def march(kernel,state,n):
    for _ in range(n):
        state = kernel.step(state)
    return state


class ForceStepperTests(unittest.TestCase):
    def test_exact_face_event_ownership_and_transverse_pair(self):
        self.assertEqual(list(_crossings(_Cubic(2.25,2.25,-1.,1.),33/16)),
                         [(0.25,-1),(0.75,1)])
        self.assertEqual(list(_crossings(_Cubic(2.25,2.25,-1.,1.),2.)),[])
        self.assertEqual(list(_crossings(_Cubic(2.,3.,1.,1.),3.)),[(1.,1)])
        self.assertEqual(list(_crossings(_Cubic(3.,4.,1.,1.),3.)),[])
        seeded = stepper(0.125,0.,(Packet("D",4,3.,1.,1.,8.),))
        self.assertEqual(seeded.step(seeded.initialize()).ledger[0].transfers,())
        with self.assertRaisesRegex(StepRefused,"radius and sequential owner"):
            stepper(0.125,0.,(Packet("D",3,3.,1.,1.,8.),))

    def test_four_crossings_and_independent_cell_force_budgets(self):
        pa,pb = sqrt(34)/9,sqrt(10)/3
        ta,tb = sqrt(34)/4,sqrt(10)
        expected = ((4,4,3,-tb,pb),(3,3,2,-ta,pa),
                    (3,2,3,ta,pa),(4,3,4,tb,pb))
        physical = {2:2*pa,3:2*(pb-pa),4:4/sqrt(3)-2*pb}
        diagnostics = []
        for q in (5,6,7,8):
            dt = 2.**-q
            kernel = stepper(dt)
            state0 = kernel.initialize()
            state = march(kernel,state0,8*2**q)
            rows = [leg for stage in state.ledger for leg in stage.transfers]
            self.assertEqual([(t.face,t.donor,t.receiver) for t in rows],
                             [x[:3] for x in expected])
            self.assertEqual(len(state.packets),1)
            last = state.packets[0]
            self.assertEqual((last.id,last.owner,last.weight,last.l2),("D",4,1.,8.))
            errors = [abs(last.r-sqrt(12)),abs(last.p-2/sqrt(3))]
            for t,(_,donor,receiver,when,p) in zip(rows,expected,strict=True):
                sign = receiver-donor
                self.assertEqual(t.debit,tuple(-v for v in t.credit))
                self.assertEqual((t.oriented[0],t.oriented[1],t.oriented[4]),
                                 (sign,sign*sqrt(2),sign*8))
                self.assertGreater(t.oriented[3],0)
                errors.extend((abs(t.t-when),abs(t.oriented[3]-p),abs(t.oriented[2]-sign*2)))
            for cell in (2,3,4):
                left = fsum(t.oriented[3] for t in rows if t.face == cell)
                right = fsum(t.oriented[3] for t in rows if t.face == cell+1)
                delta = last.p-state0.packets[0].p if cell == 4 else 0.
                integral = fsum(seg.value for stage in state.ledger for seg in stage.impulses
                                if seg.owner == cell)
                errors.extend((abs(integral-physical[cell]),abs(delta+right-left-integral)))
                energy0 = 2. if cell == 4 else 0.
                energy1 = sqrt(2+last.p**2+last.l2/last.r**2) if cell == 4 else 0.
                ef = fsum(t.oriented[2] for t in rows if t.face == cell+1) - fsum(
                    t.oriented[2] for t in rows if t.face == cell)
                errors.append(abs(energy1-energy0+ef))
            diagnostics.append(errors)
        # Same fine absolute ceiling as the reviewed characteristic witness.
        # Three halvings should improve by ~64, allowing root-phase variation.
        for i,(coarse,fine) in enumerate(zip(diagnostics[0],diagnostics[-1],strict=True)):
            with self.subTest(observable=i):
                self.assertLess(fine,5e-6)
                self.assertLessEqual(fine,coarse/20+2e-12)

    def test_late_veto_is_after_both_impulses_and_transfer(self):
        t0 = 25/8
        kernel = stepper(1/8,t0,(exact(t0,3),))
        before = kernel.initialize()
        encoded = kernel.encode(before)
        good = kernel.step(before)
        (transfer,) = good.ledger[-1].transfers
        self.assertEqual((transfer.face,transfer.donor,transfer.receiver),(4,3,4))
        (donor,receiver) = good.ledger[-1].impulses
        self.assertEqual((donor.owner,receiver.owner),(3,4))
        self.assertEqual(donor.stop,transfer.t)
        self.assertEqual(receiver.start,transfer.t)
        self.assertEqual(transfer.credit[0],1.)
        self.assertEqual(transfer.debit[0],-1.)
        # One short step, compared to independent orbit differences. Bounds
        # are substantially below either leg and do not claim exact equality.
        self.assertAlmostEqual(donor.value,0.005577248414406,delta=5e-5)
        self.assertAlmostEqual(receiver.value,0.012700368431424,delta=5e-5)
        self.assertAlmostEqual(good.packets[0].p,1.066792921820884,delta=5e-5)
        self.assertAlmostEqual(transfer.oriented[3],sqrt(10)/3,delta=5e-5)

        def veto(staged):
            self.assertEqual(staged,good)
            return False

        with self.assertRaisesRegex(StepRefused,"late veto"):
            kernel.step(before,veto=veto)
        self.assertEqual(kernel.encode(before),encoded)

    def test_guard_refuses_paths_not_only_endpoints(self):
        for s in (Packet("outer",4,3.7,1.,1.,0.),Packet("inner",2,1.55,-1.,1.,0.)):
            with self.subTest(s=s.id):
                kernel=stepper(0.25,0.,(s,))
                state=kernel.initialize()
                prior=kernel.encode(state)
                with self.assertRaisesRegex(StepRefused,"inactive guard"):
                    kernel.step(state)
                self.assertEqual(kernel.encode(state),prior)
        s = Packet("return",2,1.6,-0.1,1.,8.)
        kernel=stepper(1.,0.,(s,))
        prior=kernel.initialize()
        # Manufacture a cubic dip despite legal start, midpoint and endpoint.
        with patch.object(FrozenForceStepper,"_rhs",
                          side_effect=((-0.18,0.),(0.,0.),(0.95,0.))):
            with self.assertRaisesRegex(StepRefused,"inactive guard"):
                kernel.step(prior)
        self.assertEqual(prior,kernel.initialize())

    def test_restart_identity_and_duplicate_or_equal_valued_packets(self):
        dt=1/16
        split=65  # first common station strictly after the turn
        t0=-4.
        kernel=stepper(dt,t0,(exact(t0,4,"A"),exact(t0,4,"B")))
        start=kernel.initialize()
        state=march(kernel,start,split)
        encoded=kernel.encode(state)
        separate=stepper(dt,t0,(exact(t0,4,"B"),exact(t0,4,"A")))
        recovered=separate.resume(encoded,expected_step=split)
        self.assertEqual(separate.encode(march(separate,recovered,128-split)),
                         kernel.encode(march(kernel,start,128)))
        for alter,index in ((stepper(dt/2,t0,(exact(t0,4,"A"),exact(t0,4,"B"))),split),
                            (stepper(dt,t0,(exact(t0,4,"A"),exact(t0,4,"B")),beta=-.03),split),
                            (separate,split+1)):
            with self.assertRaisesRegex(StepRefused,"checkpoint"):
                alter.resume(encoded,expected_step=index)
        one=next(i for i,stage in enumerate(state.ledger) if stage.transfers)
        original=state.ledger[one]
        invalid=replace(original,transfers=(original.transfers[0],)+original.transfers)
        modified=replace(state,ledger=state.ledger[:one]+(invalid,)+state.ledger[one+1:])
        with self.assertRaisesRegex(StepRefused,"duplicate"):
            kernel.encode(modified)
        with self.assertRaisesRegex(StepRefused,"duplicate packet"):
            stepper(dt,t0,(exact(t0,4,"A"),exact(t0,4,"A")))

    def test_no_implicit_enable_and_frozen_background_refusal(self):
        with self.assertRaisesRegex(StepRefused,"explicit opt-in"):
            stepper(0.125,enabled=False)
        background=slice_at_rest()
        kernel=stepper(0.125,background=background)
        state=kernel.initialize()
        background[1].alpha[3]=0.95
        with self.assertRaisesRegex(StepRefused,"flat frozen"):
            kernel.step(state)
