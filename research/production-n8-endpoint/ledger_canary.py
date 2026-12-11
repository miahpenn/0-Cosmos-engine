"""Inert transition and exact-head GraphQL request construction. No HTTP client."""
import hashlib,json,re
PIN=re.compile(r"[0-9a-f]{64}\Z")
OID=re.compile(r"[0-9a-f]{40}\Z")
MUTATION="""mutation AppendCanary($input: CreateCommitOnBranchInput!) {
  createCommitOnBranch(input: $input) { commit { oid } clientMutationId }
}"""
def raw(obj):
    return (json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
def sha(obj):
    return hashlib.sha256(raw(obj)).hexdigest()
def guard(x, msg):
    if not x: raise ValueError(msg)
DISPATCH=("run","run_attempt","pick")
WORKER=("job","check_run","runner","boot")

def identity(value,names):
    return {k:value[k] for k in names}

def candidate(state, action, *, job, preflight=None, open_ack=None, allocated=None):
    guard(state["mode"]=="inert_canary", "noncanary authority")
    guard(type(job["pick"]) is int and 1<=job["pick"]<=10 and type(job["run_attempt"]) is int and job["run_attempt"]==1,
          "invalid pick or attempt")
    guard(type(job.get("run")) is str and bool(job["run"]) and bool(PIN.fullmatch(state["grant"])), "dispatch or grant")
    s=state.copy()
    if action=="open_pick":
        # The controller has only dispatch fields, before allocating any worker.
        guard(set(job)==set(DISPATCH),"open must not predict worker identity")
        guard(state["phase"] in ("authorized","miss_closed") and job["pick"]==state["pick"]+1,"not next pick")
        guard(state["run"] in (None,job["run"]),"different dispatch")
        s.update(phase="pick_open_unclaimed",pick=job["pick"],run=job["run"],dispatch=job.copy())
        s.pop("owner",None)
    else:
        guard(set(job)==set(DISPATCH)|set(WORKER) and all(type(job.get(k)) is str and job[k] for k in WORKER),
              "missing worker identity")
        guard(raw(identity(job,DISPATCH))==raw(state["dispatch"]),"wrong dispatch or pick")
        if action=="claim_worker":
            # In live use these inputs come from verified controller/PAT and
            # provider reads, not from the claiming job's untrusted JSON.
            guard(state["phase"]=="pick_open_unclaimed","pick already claimed or closed")
            guard(isinstance(open_ack,dict) and open_ack.get("state")==state and
                  bool(PIN.fullmatch(open_ack.get("op",""))),"no confirmed controller open")
            guard(isinstance(allocated,dict) and allocated.get("status")=="inert_provider_verified" and
                  allocated.get("grant")==state["grant"] and allocated.get("open_op")==open_ack["op"] and
                  raw(allocated.get("worker"))==raw(job),"unverified allocated worker")
            s.update(phase="worker_claimed",owner=job.copy(),open_op=open_ack["op"],allocation_sha256=sha(allocated))
        elif action in ("close_miss","reserve_inert_entry"):
            guard(state["phase"]=="worker_claimed" and raw(state["owner"])==raw(job),"no matching worker claim")
            guard(isinstance(preflight,dict) and raw(preflight.get("job"))==raw(job) and
                  preflight.get("grant")==state["grant"] and preflight.get("allocation_sha256")==state["allocation_sha256"],
                  "preflight identity or claim")
            if action=="close_miss":
                guard(preflight.get("status")=="inert_confirmed_cpu_miss","missing confirmed CPU miss")
                s.update(phase="miss_closed",miss_receipt=sha(preflight))
            else:
                guard(preflight.get("status")=="inert_verified" and preflight.get("pins_sha256")==state.get("pins_sha256") and
                      all(PIN.fullmatch(preflight.get(k,"")) for k in ("raw_preflight_sha256","raw_attempt_sha256")),
                      "preflight or attempt pins")
                s.update(phase="inert_entry_reserved",preflight=sha(preflight))
        else: raise ValueError("bad action")
    return {"mode":"inert_canary","action":action,"previous":sha(state),"next":s}
def request(repository,branch,head,transition):
    import base64
    guard(branch.startswith("research/endpoint-ledger-canary-") and "/" in repository,"wrong canary branch")
    guard(OID.fullmatch(head) and transition["mode"]=="inert_canary","unbound prior head")
    body={"expected_head":head,"repository":repository,"branch":branch,"transition":transition}
    op=sha(body)
    encoded=base64.b64encode(raw(body)).decode()
    return {"query":MUTATION,"variables":{"input":{"branch":{"repositoryNameWithOwner":repository,"branchName":branch},
              "expectedHeadOid":head,"clientMutationId":op,"message":{"headline":"Inert endpoint canary "+op[:12]},
              "fileChanges":{"additions":[{"path":"operations/"+op+".json","contents":encoded}]}}}}
def confirm_transition(provider,head,t):
    """Stand-in only. Neither ambiguity nor readback alone can unlock a caller."""
    q=request("miahpenn/0-Cosmos-engine","research/endpoint-ledger-canary-inert",head,t)
    op=q["variables"]["input"]["clientMutationId"]
    response=provider.append(q,t)
    # Preserve the original uncertainty. A matching readback after a lost
    # response is evidence for reconciliation, not permission for execution.
    record=provider.read(op)
    if response is None:
        return "unresolved",record is not None
    guard(response==record and record["op"]==op and record["state"]==t["next"],"unbound confirmation")
    return "confirmed",record
