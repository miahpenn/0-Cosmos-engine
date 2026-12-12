"""Stand-ins only. No wall, RHS, numerical diagnostics or timestepping."""
import ast
import os
from dataclasses import replace
import json
import sys
import unittest
from unittest.mock import patch
from pathlib import Path
from types import SimpleNamespace

import numpy as np
here=Path(os.environ.get('ENDPOINT_ACCEPTANCE_FIXTURE_ROOT',Path(__file__).resolve().parent))
source_tree=Path(os.environ.get('ENDPOINT_ACCEPTANCE_SOURCE_TREE',here/'tree'))
sys.path.insert(0,str(source_tree))
from engine import structured_production_acceptance as A
from engine.production_kernel import V55ProductionKernel

r=here.parent/'sd-g2-final-mixed-launch-c792c384'/'dry-endpoint-wall'
raw=lambda f:(r/f).read_bytes()
e=A.EndpointEvidence(raw('completion.json'),raw('preflight.json'),raw('attempt.json'),
    raw('wall-score.json'),raw('inert-wall-record.json'),raw('wall-result.npz'),
    raw('same-call-bands.npz'),raw('endpoint-input.npz'))
trust=A._digest(e.completion)
inputs,wall,receipt=A._wall(e,trust,inert=True)

class Acceptance(unittest.TestCase):
    def setUp(self):
        self.g=A._detached(inputs,np.full(8,1.25))
        # Initial H_eff is positive; this is an inert crossing fixture only.
        self.g.geometry.K=np.full(8,-0.75)
        self.g.tau=2.
        self.g.e_folds=3.
        self.g.ln_proper_volume_initial=-1.
        self.g.history=[{'sentinel':[1]}]
        self.g.handoffs=[{'nested':[2]}]
        self.steps=[]
        self.protect=[]
        def poison(*_,**__):
            raise AssertionError('real engine entry is forbidden in an inert test')
        for m,k in [(A.law,'wall_lapse_shape'),(A.law,'solve_wall_lapse'),
                    (A.cubic,'solve_production_cubic_wall')]+[
            (V55ProductionKernel,k) for k in ('_rhs','_wall_rhs','_geometry_stage_terms',
                                            '_solve_lapse_for_state','diagnostics','step')]:
            self.protect.append(patch.object(m,k,poison))
        for slot in self.protect:
            slot.start()
            self.addCleanup(slot.stop)

    def precheck(self,state,token,count):
        self.assertIsNot(state.grid,inputs.grid)
        self.assertIsNot(state.cycle,self.g.cycle)
        self.assertIsNot(state.cycle.events,self.g.cycle.events)
        self.assertEqual(token.kdot,wall.target_rate)
        self.assertEqual(state.geometry.alpha.tobytes(),wall.alpha.tobytes())
        self.cand=state
        for name in A._DIAG:
            count(name)
        return dict(H_eff=-.125,tau_rate=float(state.geometry.alpha[0]),cmc_kdot=token.kdot,
                    phi_outer=.1,R_sigma=.9,M_MS=.01,chi_sigma=.98,flux_T=0.,work_pR=0.,total_rho=[0.], nested={'x':[4]})

    def fail_handoff(self,*args):
        self.assertEqual(len(self.cand.cycle.events),1)
        self.cand.history[0]['sentinel'].append(9)
        self.cand.handoffs[0]['nested'].append(9)
        raise RuntimeError('forced downstream handoff failure')

    def ok_handoff(self,t,tau,obs,S,St,D,Dt):
        self.steps.append((t,tau,S,St,D,Dt))
        return ('handoff',t,tau)

    def run_accept(self,diag=None,handoff=None):
        return A._advance(self.g,inputs,wall,receipt,diag=diag or self.precheck,
                          handoff=handoff or self.ok_handoff,start_alpha_refreshed=1.75,
                          primary_rates=(-.1,.2))

    def test_crossing_failure_then_commit_detaches_everything(self):
        before=self.g.geometry.alpha.tobytes()
        with self.assertRaisesRegex(RuntimeError,'forced downstream'):
            self.run_accept(handoff=self.fail_handoff)
        self.assertEqual(self.g.cycle.events,[])
        self.assertEqual(self.g.history,[{'sentinel':[1]}])
        self.assertEqual(self.g.handoffs,[{'nested':[2]}])
        self.assertEqual((self.g.t,self.g.tau,self.g.e_folds),(0.,2.,3.))
        self.assertEqual(self.g.geometry.alpha.tobytes(),before)
        committed,report=self.run_accept()
        self.assertEqual(self.g.cycle.events,[])
        self.assertEqual(len(committed.cycle.events),1)
        self.assertEqual(committed.cycle.events[0].index,1)
        self.assertEqual(committed.cycle.events[0].kind,'turnaround')
        self.assertEqual(committed.cycle.events[0].tau,committed.tau)
        self.assertEqual(report["endpoint_wall_calls"],0)
        self.assertEqual(report["endpoint_diagnostic_geometry"],A._DIAG)
        self.assertEqual(len(committed.history),len(committed.handoffs))
        self.assertEqual(len(committed.history),2)

    def test_seeded_event_and_nested_aliases_survive_failure_and_post_commit_edits(self):
        from dataclasses import asdict
        # Seed an actual mutable ledger event. Alias it across history and
        # handoff, along with a nested mutable list, to test the transaction.
        old=self.g.cycle.observe(0,-1.,1.,1.,0.)
        nested={"event":old,"values":[{"x":3}]}
        self.g.history=[{"nested":nested}]
        self.g.handoffs=[{"nested":nested}]
        def snapshot():
            return A._digest(A._json({"events":[asdict(x) for x in self.g.cycle.events],
                "history_event":asdict(self.g.history[0]["nested"]["event"]),
                "handoff_event":asdict(self.g.handoffs[0]["nested"]["event"]),
                "history_nested":self.g.history[0]["nested"]["values"],
                "handoff_nested":self.g.handoffs[0]["nested"]["values"],
                "sizes":[len(self.g.cycle.events),len(self.g.history),len(self.g.handoffs)],
                "clock":[self.g.t,self.g.tau,self.g.e_folds]}))
        before=snapshot()
        def fail_after_observe(*args):
            events=self.cand.cycle.events
            self.assertEqual(len(events),2)
            self.assertIsNot(events[0],old)
            self.assertIs(self.cand.history[0]["nested"]["event"],events[0])
            self.assertIs(self.cand.handoffs[0]["nested"],self.cand.history[0]["nested"])
            events[0].kind="mutated inside failed handoff"
            self.cand.history[0]["nested"]["values"][0]["x"]=99
            self.cand.handoffs[0]["nested"]["values"].append({"x":100})
            raise RuntimeError("forced seeded handoff failure")
        with self.assertRaisesRegex(RuntimeError,"forced seeded"):
            self.run_accept(handoff=fail_after_observe)
        self.assertEqual(snapshot(),before)
        committed,_=self.run_accept()
        self.assertEqual(snapshot(),before)
        self.assertEqual((len(committed.cycle.events),len(committed.history),len(committed.handoffs)),(2,2,2))
        self.assertEqual(committed.cycle.events[-1].kind,"turnaround")
        self.assertEqual(committed.cycle.events[-1].index,1)
        self.assertEqual(committed.cycle.events[0].kind,"turnaround")
        committed.cycle.events[0].kind="edited after commit"
        committed.history[0]["nested"]["values"][0]["x"]=200
        committed.handoffs[0]["nested"]["values"].clear()
        self.assertEqual(snapshot(),before)

    def test_tau_uses_accepted_left_and_endpoint_centre_not_refreshed_or_kdot(self):
        self.g.scalars=replace(self.g.scalars,S=np.full(8,9.),D=np.full(8,8.))
        def sentinel_diag(state,token,count):
            result=self.precheck(state,token,count)
            result.update(S_dot=7.,D_dot=6.)
            return result
        c,_=self.run_accept(diag=sentinel_diag)
        want=2.+.5*A._DT*(1.25+wall.alpha[0])
        self.assertEqual(c.tau,want)
        self.assertNotEqual(want,2.+.5*A._DT*(1.75+wall.alpha[0]))
        self.assertNotEqual(want,2.+.5*A._DT*(1.25+wall.actual_face_lapse))
        self.assertEqual(c.e_folds,3.+.5*A._DT*(.25-.125))
        h=c.history[-1]
        self.assertEqual((h["tau_rate_start_accepted"],h["tau_rate_start_refreshed"],
                          h["tau_rate_start_refresh_delta"]),(1.25,1.75,.5))
        self.assertEqual(h["e_folds"],c.e_folds)
        self.assertNotIn("total_rho",h)
        self.assertEqual(self.steps,[(A._DT,want,float(c.scalars.S[0]),-.1,float(c.scalars.D[0]),.2)])
        self.assertNotEqual(c.scalars.S[0],self.g.scalars.S[0])
        self.assertNotEqual(c.scalars.D[0],self.g.scalars.D[0])

    def test_corrupt_clocks_stop_before_event(self):
        for key in ('tau_rate','cmc_kdot'):
            def bad(state,token,count):
                row=self.precheck(state,token,count)
                row[key]+=1
                return row
            with self.assertRaisesRegex(ValueError,'clock or rate'):
                self.run_accept(diag=bad)
        self.assertEqual(self.g.cycle.events,[])

    def test_diagnostic_mutation_and_missing_counter_fail_closed(self):
        def bad(state,token,count):
            obs=self.precheck(state,token,count)
            state.geometry.alpha=np.ones(8)
            return obs
        with self.assertRaisesRegex(ValueError,'operands changed'):
            self.run_accept(diag=bad)
        with self.assertRaisesRegex(ValueError,'geometry roster'):
            self.run_accept(diag=lambda s,t,c: {})

    def test_inert_terminal_cannot_authorize_real_acceptance(self):
        with self.assertRaisesRegex(ValueError,'receipt class'):
            A._wall(e,trust,inert=False)

    def test_each_mutated_receipt_or_payload_rejects(self):
        for key in ("preflight","attempt","score","wall_record","wall_npz","band_npz","endpoint_npz"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                A._wall(replace(e,**{key:getattr(e,key)+b" "}),trust,inert=True)

    def test_rehashed_terminal_cannot_bypass_independent_pin(self):
        item=json.loads(e.completion)
        item['status']='scored_wall_only'
        out=replace(e,completion=A._json(item))
        with self.assertRaisesRegex(ValueError,'untrusted'):
            A._wall(out,trust,inert=False)
        with self.assertRaisesRegex(ValueError,'receipt chain'):
            A._wall(out,A._digest(out.completion),inert=False)

    def test_full_adapter_routing_with_scored_wall_and_diagnostics_standins(self):
        base=here.parent
        sr=base/'sd-g2-n8-cubic-rhs-0ae49127'/'production'
        wr=base/'sd-g2-n8-cubic-wall-attempts-r2-b7ab8d41'/'production'
        row=base/'sd-g2-primary-held'/'live'/'consumers-result.json'
        raw_start=(wr/'input.npz').read_bytes()
        initial=A._input(A._arrays(raw_start,A._PARENT_INPUT))
        self.g=A._detached(initial,np.full(8,1.375))
        trust_start=A._digest(A._json(dict(
            physical_sha256=A.physical_state_sha256(A._from_state(self.g),backend='production'),
            accepted_alpha_sha256=A._digest(self.g.geometry.alpha.tobytes()),
            t=0.,tau=0.,e_folds=0.,ln_proper_volume_initial=None)))
        # Only these two functions are stand-ins: real endpoint admission
        # has no real scored wall yet, and numerical diagnostics stay held.
        fake=SimpleNamespace(_diagnostics_core=lambda state, *, profiles, scored_endpoint, diagnostic_geometry:
                             self.precheck(state,scored_endpoint,diagnostic_geometry))
        values=dict(trusted_completion=trust,primary_result=row.read_bytes(),
                    start_completion=(sr/'completion.json').read_bytes(),start_wall=(wr/'result.npz').read_bytes(),
                    start_input=raw_start,trusted_start_context=trust_start,
                    runtime_attestation=receipt['runtime_sha256'],source_attestation=receipt['source_sha256'])
        with patch.object(A,'_wall',return_value=(inputs,wall,receipt)) as load:
            c,report=A.accept_first_wall_endpoint(fake,self.g,e,**values)
            load.assert_called_once_with(e,trust,inert=False)
        self.assertEqual(c.tau,.5*A._DT*(1.375+wall.alpha[0]))
        with np.load(wr/'result.npz',allow_pickle=False) as zz:
            self.assertEqual(c.history[-1]['tau_rate_start_refreshed'],float(zz['alpha'][0]))
        self.assertEqual(c.history[-1]['cycle_event'],'turnaround')
        self.assertEqual(self.g.cycle.events,[])
        self.assertEqual(report['endpoint_completion_sha256'],trust)
        with patch.object(A,'_wall',return_value=(inputs,wall,receipt)):
            for key in ('runtime_attestation','source_attestation','trusted_start_context','start_input','primary_result','start_wall'):
                invalid=values.copy()
                invalid[key]=b'changed' if isinstance(invalid[key],bytes) else '0'*64
                with self.subTest(key=key),self.assertRaises(ValueError):
                    A.accept_first_wall_endpoint(fake,self.g,e,**invalid)

    def test_exact_diagnostic_cmc_branch_skips_legacy_refresh_only_when_prepared(self):
        # Run just the parsed CMC branch of the actual patched diagnostics.
        # It uses inert state/law, not an engine call.
        source=(source_tree/'engine/production_kernel.py').read_text()
        tree=ast.parse(source)
        fn=next(n for n in ast.walk(tree) if isinstance(n,ast.FunctionDef) and n.name=='_diagnostics_core')
        block=next(n for n in fn.body if isinstance(n,ast.If) and isinstance(n.body[0],ast.Assign)
                   and isinstance(n.body[0].targets[0],ast.Name) and n.body[0].targets[0].id=='cmc_kdot')
        code=compile(ast.Module(body=[block],type_ignores=[]),'<inert CMC branch>','exec')
        calls=[]
        def refresh(*_): calls.append('legacy');return None,9.
        args=dict(scored_endpoint=SimpleNamespace(kdot=wall.target_rate),grid=0,geom=0,
                  state=SimpleNamespace(scalars=0,matter=0),_wall=SimpleNamespace(
                      is_lattice_wall=lambda g:True,solve_wall_lapse=refresh))
        exec(code,args)
        self.assertEqual(args["cmc_kdot"],wall.target_rate)
        self.assertEqual(calls,[])
        args.update(scored_endpoint=None)
        exec(code,args)
        self.assertEqual((args["cmc_kdot"],calls),(9.,['legacy']))
        # No source-level step path decision changed.
        old=ast.parse((here.parent/'sd-g2-final-mixed-launch-c792c384/tree/engine/production_kernel.py').read_text())
        find=lambda t:next(x for x in ast.walk(t) if isinstance(x,ast.FunctionDef) and x.name=='step')
        self.assertEqual(ast.dump(find(old)),ast.dump(find(tree)))

if __name__=='__main__':
    unittest.main(verbosity=2)
