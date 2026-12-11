import base64,json,unittest
from pathlib import Path
from ledger_canary import candidate,request,confirm_transition,sha
dispatch=dict(run="run1",run_attempt=1,pick=1)
job=dispatch|dict(job="j1",check_run="check1",runner="r1",boot="b1")
state=dict(mode="inert_canary",phase="authorized",grant="a"*64,pins_sha256="d"*64,run=None,pick=0)
head="b"*40
class Provider:
    def __init__(self,lost=False):
        self.head=head
        self.records={}
        self.lost=lost
    def append(self,q,t):
        v=q["variables"]["input"]
        if self.head!=v["expectedHeadOid"]: raise ValueError("stale expected head")
        op=v["clientMutationId"]
        self.head=op[:40]
        self.records[op]={"op":op,"state":t["next"]}
        return None if self.lost else self.records[op]
    def read(self,op): return self.records.get(op)
def opened(provider):
    t=candidate(state,"open_pick",job=dispatch)
    return confirm_transition(provider,head,t)
def allocation(ack,j=job):
    return dict(status="inert_provider_verified",grant=state["grant"],open_op=ack["op"],worker=j)
def claim(ack,j=job,allocated=None):
    return candidate(ack["state"],"claim_worker",job=j,open_ack=ack,allocated=allocated or allocation(ack,j))
def fixture():
    provider=Provider()
    status,ack=opened(provider)
    assert status=="confirmed"
    status,bound=confirm_transition(provider,provider.head,claim(ack))
    assert status=="confirmed"
    ctx=bound["state"]
    p=dict(status="inert_verified",job=job,grant=state["grant"],
           allocation_sha256=sha(allocation(ack)),pins_sha256=state["pins_sha256"],
           raw_preflight_sha256="e"*64,raw_attempt_sha256="f"*64)
    return provider,ctx,p

class Tests(unittest.TestCase):
    def test_inert_seed(self):
        here=Path(__file__).resolve().parents[2]
        self.assertFalse((here/"research/production-n8-endpoint/launch-intent.json").exists())
        w=(here/".github/workflows/production-n8-endpoint-wall.yml").read_text()
        self.assertIn("contents: read",w); self.assertIn("exit 1",w); self.assertNotIn("uses:",w)
    def test_open_before_worker_exists(self):
        provider=Provider(); status,ack=opened(provider)
        self.assertEqual(status,"confirmed")
        self.assertEqual(ack["state"]["phase"],"pick_open_unclaimed")
        self.assertNotIn("owner",ack["state"])
        with self.assertRaises(ValueError): candidate(state,"open_pick",job=job)
        with self.assertRaisesRegex(ValueError,"stale"): opened(provider)
    def test_lost_initial_open_never_queues(self):
        provider=Provider(lost=True); status,evidence=opened(provider)
        self.assertEqual((status,evidence),("unresolved",True))
        recorded=next(iter(provider.records.values()))
        self.assertEqual(recorded["state"]["phase"],"pick_open_unclaimed")
        with self.assertRaises(ValueError):
            candidate(recorded["state"],"claim_worker",job=job,open_ack=None,allocated=allocation(recorded))
        with self.assertRaisesRegex(ValueError,"stale"): opened(provider)
        with self.assertRaises(ValueError):
            candidate(recorded["state"],"open_pick",job=dispatch|dict(run="fresh"))
    def test_duplicate_worker_claims_lose_atomically(self):
        provider=Provider(); _,ack=opened(provider); expected=provider.head
        first=claim(ack); rival=claim(ack,job|dict(job="rival",check_run="check2",runner="r2",boot="b2"))
        self.assertEqual(confirm_transition(provider,expected,first)[0],"confirmed")
        with self.assertRaisesRegex(ValueError,"stale"): confirm_transition(provider,expected,rival)
        with self.assertRaises(ValueError): candidate(first["next"],"claim_worker",job=job,open_ack=ack,allocated=allocation(ack))
    def test_mismatched_or_unverified_worker(self):
        _,ack=opened(Provider())
        for k in ("job","check_run","runner","boot","run"):
            with self.subTest(k=k), self.assertRaises(ValueError):
                claim(ack,job|{k:"wrong"},allocated=allocation(ack))
        with self.assertRaises(ValueError):
            claim(ack,allocated=allocation(ack)|dict(status="unverified"))
    def test_unclaimed_cannot_close_or_enter(self):
        _,ack=opened(Provider())
        for action in ("close_miss","reserve_inert_entry"):
            with self.assertRaises(ValueError): candidate(ack["state"],action,job=job)
    def test_claimed_miss_and_entry_compete(self):
        for miss_first in (True,False):
            provider,s,p=fixture(); expected=provider.head
            miss=candidate(s,"close_miss",job=job,preflight=p|dict(status="inert_confirmed_cpu_miss"))
            entry=candidate(s,"reserve_inert_entry",job=job,preflight=p)
            first,other=(miss,entry) if miss_first else (entry,miss)
            confirm_transition(provider,expected,first)
            with self.assertRaisesRegex(ValueError,"stale"): confirm_transition(provider,expected,other)
            if miss_first:
                self.assertEqual(candidate(first["next"],"open_pick",job=dispatch|dict(pick=2))["next"]["pick"],2)
                with self.assertRaises(ValueError): candidate(first["next"],"open_pick",job=dispatch|dict(pick=2,run="new"))
    def test_preflight_and_attempt_both_required(self):
        provider,s,p=fixture()
        for k in ("raw_attempt_sha256","raw_preflight_sha256","pins_sha256","allocation_sha256"):
            with self.subTest(k=k),self.assertRaises(ValueError):
                candidate(s,"reserve_inert_entry",job=job,preflight=p|{k:"bad"})
        t=candidate(s,"reserve_inert_entry",job=job,preflight=p)
        provider.lost=True
        self.assertEqual(confirm_transition(provider,provider.head,t),("unresolved",True))
    def test_request_exact_head_and_operation(self):
        t=candidate(state,"open_pick",job=dispatch)
        q=request("miahpenn/0-Cosmos-engine","research/endpoint-ledger-canary-inert",head,t)
        i=q["variables"]["input"]
        self.assertEqual(i["expectedHeadOid"],head)
        self.assertEqual(i["fileChanges"]["additions"][0]["path"],"operations/"+i["clientMutationId"]+".json")
        body=json.loads(base64.b64decode(i["fileChanges"]["additions"][0]["contents"]))
        self.assertEqual(body["expected_head"],head)
if __name__=="__main__": unittest.main()
