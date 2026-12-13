"""Synthetic only. No CLI option accepts capture, receipt or result paths."""
from fractions import Fraction as F
from pathlib import Path
from unittest.mock import patch
import hashlib, json, sys, tempfile, types, platform

HERE=Path(__file__).resolve().parent
EXTRA={'synthetic':'89bbc2b6bb9fd568503d4dff0d69a1793d88c40099335eb554180250c4594611',
       'checks_joined':'1cef8b41330ae411bc732c27e198b31528cee08207b0324889bcde86e111655e'}
def sha(b):
    return hashlib.sha256(b).hexdigest()
def check(cond,msg):
    if not cond:
        raise ValueError(msg)

HARNESS=sha(Path(__file__).read_bytes())
WORKER='2ef39459407867098473b8cf6c6db877a706990a814eefce5c9bd1e639e3979e'

def encode(obj):
    return json.dumps(obj,sort_keys=True,separators=(',',':'),allow_nan=False).encode('ascii')

def forbidden(*args):
    raise RuntimeError('Only synthetic pre-open is available')

def stage(tmp):
    # No real runtime imports, receipts, or preflight for these manufactured fixtures.
    for name in ('held','candidate','worker'):
        check(name not in sys.modules,'dirty process')
    held=sys.modules['held']=types.ModuleType('held')
    held.preopen=forbidden
    c=sys.modules['candidate']=types.ModuleType('candidate')
    c.digest,c.encode,c.need,c.PIN=sha,encode,check,None
    path=HERE/'worker.py'
    raw=path.read_bytes()
    check(sha(raw)==WORKER,'worker')
    w=sys.modules['worker']=types.ModuleType('worker')
    w.__file__=str(path)
    exec(compile(raw,str(path),'exec'),vars(w))
    root=tmp/'source'
    for k,pin in {**w.PINS,**EXTRA}.items():
        b=(HERE.parent/(k+'.py')).read_bytes()
        check(sha(b)==pin,k)
        path=root/(k+'.py')
        path.parent.mkdir(exist_ok=True,parents=True)
        path.write_bytes(b)
        compile(b,str(path),'exec')
    return w,root

def location(w,root,tmp,n):
    loc={str(i):str(tmp/str(i)) for i in (80,90)}
    worker=sha(Path(w.__file__).read_bytes())
    pin=sha(w.encode(dict(schema='q3a-source/2',root=str(root),pins=w.PINS,
                    git=w.MERGE,locations=loc,archive=HARNESS,worker=worker)))
    w.source_check(root,loc,HARNESS,worker,pin)
    return Path(loc[str(n)]),dict(source_pin=pin,locations=loc,archive=HARNESS,worker=worker)

def run(w,root,tmp,case):
    n,face=(80,300) if case=='clean' else (90,800)
    directory,kw=location(w,root,tmp,n)
    if case=='precheck':
        print('PRECHECK ONLY | worker, source pins, syntax and declaration | no numerical tests')
        return
    import numpy as np
    check(sys.platform=='linux' and np.__version__=='2.3.5','Linux and NumPy 2.3.5 required')
    print(json.dumps(dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),
          umath=sha(Path(np._core._multiarray_umath.__file__).read_bytes()),case=case,
          worker=kw['worker'],archive=HARNESS,source=w.PINS,fixtures=EXTRA)),flush=True)
    mods=w.load(root)
    sys.path.insert(0,str(root))
    check(not {'synthetic','checks_joined'} & sys.modules.keys(),'fixture preload')
    import checks_joined as parent
    global seal,PINS
    seal,PINS=mods['seal'],w.PINS
    check(parent.oracle is mods['oracle'] and parent.joined is mods['joined'],'wrong imports')
    bundle,cm,pair=parent.build('halo' if case=='halo' else None,onset=n)
    trusted=pair[0]
    check(len(bundle)==200 and trusted['runtime_pin']=='e'*64,'fixture')
    meta=w.encode(dict(completion=sha(cm),r=sha(bundle['r.npy']),sig=sha(bundle['sig.npy']),
        row_digest_list=json.loads(bundle['run_record.json'])['info']['row_sha256_list_sha256'],
        inventory_count=len(bundle)))
    expected=expected_scope(trusted,face,meta,sha(meta))
    (directory/'chunks').mkdir(parents=True)
    for name,data in bundle.items():
        (directory/name).write_bytes(data)
    (directory/mods['importer'].COMPLETION).write_bytes(cm)
    del bundle,data
    req=dict(onset=n,face=face,directory_id=w.directory_id(directory),completion=sha(cm))
    calls=[]
    def c(j,rows):
        check(j==face and len(rows)==4001 and [len(rows[-1][k][0]) for k in 'qpa']==[j+3,j+2,j+1],'projection')
        calls.append('C')
        return F(1),F(3),F(-2),F(1,7)
    def r(j,rows):
        check(j==face and len(rows)==4001,'R')
        calls.append('R')
        return F(-1),F(-3),F(2)
    def trace(j,rows):
        check(j==face and [t for t,_ in rows]==list(range(10000,14001)),'trace')
        calls.append('B')
        return F(1),(F(1,4000),)*4000
    def mock_preopen(files,candidate,assets,scope,pin,oracle):
        check(oracle is mods['oracle'] and scope==req and pin==sha(w.encode(req)),'handoff')
        calls.append('mock_preopen')
        return b'synthetic only'
    with (patch.object(w,'load',return_value=mods),patch.object(w,'PIN',trusted['runtime_pin']),
          patch.object(w.held,'preopen',side_effect=mock_preopen),
          patch.dict(mods['receipt'].FRESH,{n:sha(cm)}),
          patch.object(mods['receipt'],'load',return_value=pair),
          patch.object(mods['fixed_c'],'read',c),patch.object(mods['reader_r'],'read',r),
          patch.object(mods['enclosure'],'_trace',trace)):
        obs,row,ev,raw=w.review(root,{},b'',{},b'',b'',directory,req,sha(w.encode(req)),**kw)
    mods['seal'].check_scope(row['scope'],expected)
    scan=row['audit']['result']
    audit=json.loads(ev)
    check(audit['observation']==sha(obs) and audit['audit']==sha(w.encode(row['audit']))
          and audit['scope']==sha(w.encode(expected)) and row['admitted'] is False,'binding')
    if case=='halo':
        fault=scan['first']
        check(scan['status']=='MISMATCH' and [fault[k] for k in ('tick','field','cell','stage')]==
              [14000,'D',801,'force'] and calls==['mock_preopen'],'halo stop')
        check(raw is None and audit['arithmetic'] is None and not {'C','R','steps','B_update'} & row.keys(),'arithmetic')
    else:
        check(scan['status']=='LOCAL_BITS_AGREE' and calls==['mock_preopen','C','R','B'],'clean')
        result=read_exact(raw,audit['arithmetic'],expected)
        check(result==sha(w.encode(mods['seal'].arithmetic(row,expected))),'readback')
    print(json.dumps(dict(case=case,synthetic=True,scan=scan,calls=calls,skips=[],
          arithmetic=audit['arithmetic'],admitted=False,scoring=False),allow_nan=False))

# r7 offline readback functions for the synthetic metadata and exact trace.
from fractions import Fraction
need,digest=check,sha


def expected_scope(trusted,face,metadata,metadata_pin):
    # Independent reviewer inputs only. No worker row or audit argument.
    extra=seal.authenticated(metadata,metadata_pin)
    need(set(extra)=={'r','sig','row_digest_list','inventory_count','completion'} and
         extra['completion']==trusted['completion'] and type(extra['inventory_count']) is int
         and extra['inventory_count']==200 and all(seal.valid_hash(extra[k]) for k in
         ('r','sig','row_digest_list')),'independent metadata')
    identity=dict(trusted,hashes=dict(trusted['whole_sha256'],r=extra['r'],sig=extra['sig']),
                  reader='f6164531d0751ee178373eba28246206566e0e9de0eeb861849233fd5e72c160',
                  source='72cc3ead99ab1ec3878afe701524b85a22cdd452ec18d4a14f780495424eb767',
                  inventory_count=200,row_digest_list=extra['row_digest_list'])
    return dict(onset=trusted['onset'],completion=trusted['completion'],face=face,
                first_step=10000,last_step=13999,terminal=14000,identity=identity,
                methods={k+'.py':v for k,v in PINS.items() if '/' not in k})

def read_exact(raw,pin,scope):
    data=seal.authenticated(raw,pin)
    need(encode(data)==raw and set(data)=={'schema','scope','steps','result'} and
         data['schema']=='q3a-exact/1' and data['scope']==digest(encode(scope)),'artifact')
    def frac(s):
        need(type(s) is str,'fraction')
        x=Fraction(s)
        need(seal.fraction(x)==s,'noncanonical fraction')
        return x
    result=data['result']
    steps=tuple((t,frac(b)) for t,b in data['steps'])
    row=dict(result,steps=steps,C=tuple(map(frac,result['C'])),R=tuple(map(frac,result['R'])),
             B_update=frac(result['B_update']))
    need(encode(seal.arithmetic(row,scope))==encode(result),'arithmetic')
    return digest(encode(result))


if __name__=='__main__':
    check(len(sys.argv)==2 and sys.argv[1] in ('precheck','clean','halo'),'select one synthetic case')
    with tempfile.TemporaryDirectory() as temp:
        tmp=Path(temp).resolve()
        run(*stage(tmp),tmp,sys.argv[1])
