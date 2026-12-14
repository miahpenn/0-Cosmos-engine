import json
from math import log
import unittest

from research.sd_track_a.model import Cohort, Held, State
from research.sd_track_a_p3.contract import (
    Checkpoint, Context, ContractError, CoverageStop, advance, decode, encode, stop_receipt,
)


class P3ContractTests(unittest.TestCase):
    def setUp(self):
        self.ctx=Context("a"*64,-.04)
        self.c=Checkpoint(1.,7,State(
            (1.,.005,log(1.029)/.08,.004,1e-6,1e-8,1e-11),
            Held(.03,90.42),(Cohort(.04,0.),),(Cohort(.03,0.),),
            (Cohort(.02,.8),Cohort(.02,.9))))

    def test_round_trip_order_and_bytes(self):
        raw=encode(self.ctx,self.c)
        got=decode(self.ctx,raw)
        self.assertEqual(got,self.c)
        self.assertEqual(encode(self.ctx,got),raw)
        self.assertEqual([x.q for x in got.state.hot_d],[.8,.9])

    def test_legacy_wrong_model_and_missing_cannot_load(self):
        raw=encode(self.ctx,self.c)
        with self.assertRaises(ContractError):
            decode(Context("b"*64,-.04),raw)
        with self.assertRaises(ContractError):
            decode(Context("a"*64,-.03),raw)
        for name,value in (("family_sha256","b"*64),("mode","legacy"),("schema","unknown")):
            d=json.loads(raw);d["binding"][name]=value
            with self.assertRaises(ContractError):
                decode(self.ctx,json.dumps(d))
        with self.assertRaises(ContractError):
            decode(self.ctx,b'{"state":[]}')
        with self.assertRaises(ContractError):
            decode(self.ctx,raw.replace(b'"completed_steps":7',b'"completed_steps":6,"completed_steps":7'))

    def test_invalid_momentum_and_nonfinite(self):
        raw=encode(self.ctx,self.c)
        for key,values in (("cold_d",[[.02,.1]]),("hot_d",[[.01,float("inf")]]),
                           ("free_s",[[True,0]])):
            d=json.loads(raw); d["state"][key]=values
            with self.assertRaises(ContractError):
                decode(self.ctx,json.dumps(d))

    def test_checked_step_matches_restart_and_no_transitions(self):
        def rhs(state,fam):
            self.assertIsNotNone(fam)
            return (.005,0,.001,0,0,0,0)
        current=advance(self.ctx,self.c,.01,rhs)
        restarted=advance(self.ctx,decode(self.ctx,encode(self.ctx,self.c)),.01,rhs)
        self.assertEqual(encode(self.ctx,current),encode(self.ctx,restarted))
        self.assertEqual(current.state.held,self.c.state.held)
        self.assertEqual(current.state.hot_d,self.c.state.hot_d)
        self.assertEqual(current.state.cold_d,self.c.state.cold_d)
        self.assertEqual(current.state.free_s,self.c.state.free_s)

    def test_midpoint_refuses_and_retains_original(self):
        calls=[]
        def rhs(state,fam):
            calls.append(state)
            return (0,0,.1,0,0,0,0)
        with self.assertRaises(CoverageStop) as stopped:
            advance(self.ctx,self.c,1.,rhs)
        e=stopped.exception
        self.assertEqual(e.stage,"midpoint")
        self.assertEqual(calls,[self.c.state])
        self.assertEqual(e.J,self.c.state.held.J)
        self.assertGreater(e.u,1.03)
        rec=stop_receipt(self.ctx,e)
        self.assertEqual(decode(self.ctx,json.dumps(rec["last_accepted"])),self.c)

    def test_endpoint_refuses_after_supported_midpoint(self):
        calls=[]
        def rhs(state,fam):
            calls.append(state)
            return (0,0,.02,0,0,0,0)
        with self.assertRaises(CoverageStop) as stopped:
            advance(self.ctx,self.c,1.,rhs)
        self.assertEqual(stopped.exception.stage,"endpoint")
        self.assertEqual(len(calls),2)
        self.assertIs(stopped.exception.accepted,self.c)

    def test_bad_join_action_even_when_u_in_range(self):
        d=json.loads(encode(self.ctx,self.c))
        d["state"]["held"]["J"]=90.431
        with self.assertRaises(CoverageStop) as stopped:
            decode(self.ctx,json.dumps(d))
        e=stopped.exception
        self.assertEqual((e.stage,e.J),("restore",90.431))
        self.assertIsNone(stop_receipt(self.ctx,e)["last_accepted"])

    def test_no_held_no_table_domain_stop(self):
        d=json.loads(encode(self.ctx,self.c))
        d["state"]["held"]=None
        d["state"]["background"][2]=1.
        c=decode(self.ctx,json.dumps(d))
        def rhs(state,fam):
            self.assertIsNone(fam)
            return (0,0,0,0,0,0,0)
        self.assertEqual(advance(self.ctx,c,.1,rhs).state,c.state)


if __name__=="__main__":
    unittest.main()
