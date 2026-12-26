"""INERT DRAFT. Never advances a state. Calls the original score_arm only.
Runner must first execute the reviewed archive/host preflight; no authorization here.
"""
import argparse
import ast
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys

SOURCE_HASH = "2008b2b1922d2b752b7f7ab6e20abcd66a537193315b39aedab8631a3c06cc38"
CARD_HASH = "15ad6e00bde18a322a666120671b651efe7bd72b48666953554fba0078ed485b"
FRONTIERS_HASH = "eec33e0d63f9ae8d5026a72e2205f0786a6e4e074be4b20223156890df581dcd"
OLD_LOG_HASH = "dd588c56abcb2d173549f476e453e793d7cedc283af1abd40714858b1c209d3c"
OLD_ARCHIVE_HASH = "1f43f85bc82f2936cfb7fe89cce59a958452396647d850ba0ab7f0fe3c32c555"
ORIGINAL_ARCHIVE_HASH = "2247e602dda3e47478d742cf6388a2f377179caa5b3074367266d00bcab0e969"
ROSTER = [(a,n,p) for a in ("A","B","Curved") for n,p in ((64,8),(128,8),(256,8),(256,16))]
MISSING = {"Curved_n256_m8":1536, "Curved_n256_m16":1768}
def require(ok, why):
    if not ok:
        raise ValueError(why)
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def run_name(row): return f"{row[0]}_n{row[1]}_m{row[2]}"
def verify_source(source):
    source = Path(source).resolve()
    require(sha(source/"score_r5.py")==SOURCE_HASH,"scorer pin")
    require(sha(source/"CARD.md")==CARD_HASH,"card pin")
    # The runner must ALSO verify the ORIGINAL source archive SHA and every member
    # before this wrapper, not merely accept a regenerated SOURCE.sha256.
    for l in (source/"SOURCE.sha256").read_text().splitlines():
        d,p=l.split(maxsplit=1); f=(source/p).resolve()
        require(f.is_relative_to(source) and sha(f)==d,"source member: "+p)
    return source
def frontiers(path):
    require(sha(path)==FRONTIERS_HASH,"external frontier list pin")
    d={}
    for l in Path(path).read_text().splitlines():
        tag,name,j,h=l.split(); key=(name,int(j))
        require(tag=="FRONTIER" and key not in d and len(h)==64,"invalid frontier")
        d[key]=h
    require(len(d)==15988,"frontier count")
    return d
def verify_row(r, row, f):
    name=run_name(row); a,n,p=row
    require((r.get("run"),r.get("arm"),r.get("n"),r.get("per"))==(name,a,n,p),"wrong arm")
    require(type(r.get("accepted")) is int and type(r.get("expected")) is int,"incomplete scorer output")
    N=int(9*n*p/12); count=MISSING.get(name,N)
    require(r["expected"]==N and r["accepted"]==count,"incorrect saved-prefix extent")
    require(r.get("final")==f[(name,count)],"terminal frontier mismatch")
    require({j for rname,j in f if rname==name}==set(range(count+1)),"noncontiguous frontier")
    require(isinstance(r.get("failures"),list) and all(isinstance(x,str) for x in r["failures"]),"failure roster")
    require(("INCOMPLETE_OR_REFUSED" in r["failures"])==(count!=N),"incomplete prefix classification")
    require(all(k in r for k in ("wall_ledger","weak","exact_samples")),"missing scorer operands")
    if count==N:
        require(all(k in r for k in (("flux","profile") if a=="A" else ("characteristic",))),"missing full-arm metrics")
    else:
        require("characteristic" not in r,"truncated return may not be claimed")
    return r
def prior_rows(log,f):
    require(sha(log)==OLD_LOG_HASH,"prior scorer log pin")
    rows=[json.loads(l) for l in Path(log).read_text().splitlines()]
    expected=[r for r in ROSTER if run_name(r) not in MISSING]
    require(len(rows)==len(expected)==10,"prior scorer roster")
    return {run_name(k):verify_row(r,k,f) for k,r in zip(expected,rows)}
def load_scorer(source):
    # Only after preflight, never in controls.
    sys.path.insert(0,str(source))
    spec=importlib.util.spec_from_file_location("score_r5",source/"score_r5.py")
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    require(list(module.C.ROSTER)==ROSTER,"original roster changed")
    return module
def original_aggregate_code(path):
    """Extract the original main's unchanged statements AFTER arm collection.
    No replacement of any gate, floor, label, order or result construction.
    """
    require(sha(path)==SOURCE_HASH,"scorer source pin")
    t=ast.parse(Path(path).read_text(),filename=str(path))
    main=next(n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=="main")
    start=[i for i,s in enumerate(main.body) if isinstance(s,ast.Assign) and
           any(isinstance(v,ast.Name) and v.id=="failures" for v in s.targets)]
    require(len(start)==1 and isinstance(main.body[-1],ast.Return),"unexpected original main structure")
    block=ast.Module(body=main.body[start[0]:-1],type_ignores=[])
    return compile(ast.fix_missing_locations(block),str(path),"exec")
def write_new(path,obj):
    # No overwrite. Durable receipt is separately sealed and logged externally.
    path=Path(path)
    with path.open("x") as f:
        json.dump(obj,f,allow_nan=False,indent=1);f.write("\n");f.flush();os.fsync(f.fileno())
def run_arm(args):
    source=verify_source(args.source); f=frontiers(args.frontiers)
    require(args.arm in MISSING,"only the two missing arms")
    row=next(r for r in ROSTER if run_name(r)==args.arm)
    path=Path(args.results)/args.arm
    require(sorted(p.name for p in path.glob("*.npz"))==[f"{j:06d}.npz" for j in range(MISSING[args.arm]+1)],"prefix file roster")
    # Original scorer itself verifies every receipt hash, recurrence and all declared caps.
    scorer=load_scorer(source)
    result=verify_row(scorer.score_arm(path,f,*row),row,f)
    write_new(args.output,result)
    print("ARM_RESULT",args.arm,sha(args.output),flush=True)
    # 0 means complete *readback*, not physical pass. Scientific failures are retained.
def aggregate(args):
    source=verify_source(args.source); f=frontiers(args.frontiers)
    rows=prior_rows(args.prior_log,f)
    for name,p,h in zip(MISSING,[args.m8,args.m16],[args.m8_sha,args.m16_sha]):
        require(sha(p)==h,"externally logged new arm result digest")
        row=next(r for r in ROSTER if run_name(r)==name)
        rows[name]=verify_row(json.loads(Path(p).read_text()),row,f)
    require(set(rows)=={run_name(r) for r in ROSTER},"full roster not present")
    require(not (Path(args.output).parent/"wall-r5-score.json").exists(),"aggregate already present")
    require(Path(args.output).name=="wall-r5-score.json","wrong result name")
    scorer=load_scorer(source)
    scope=dict(vars(scorer),results=[rows[run_name(r)] for r in ROSTER],
               results_dir=Path(args.output).parent/"results")
    exec(original_aggregate_code(source/"score_r5.py"),scope)
    result=scope["result"];require(result["status"]=="FAIL","truncated original campaign cannot PASS")
    print("AGGREGATE_RESULT",sha(args.output),flush=True)
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--frontiers",type=Path,required=True)
    sub=p.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("arm");a.add_argument("--arm",choices=tuple(MISSING),required=True)
    a.add_argument("--results",type=Path,required=True);a.add_argument("--output",type=Path,required=True)
    b=sub.add_parser("aggregate");b.add_argument("--prior-log",type=Path,required=True)
    for key in ("m8","m16"):
        b.add_argument("--"+key,type=Path,required=True);b.add_argument("--"+key+"-sha",required=True)
    b.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.mode=="arm": run_arm(args)
    else: aggregate(args)
if __name__=="__main__":
    main()
