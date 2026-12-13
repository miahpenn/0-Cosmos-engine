"""Held review worker. No CLI, launch authority or receipt issuer."""
import os, sys, types
from pathlib import Path
from candidate import digest, encode, need, PIN
import held
PINS = {
    'oracle': '44e1b4b102ccf752cce24be5348d988c1eeacff15bba8e06c8b047010f8863a4',
    'receipt': 'dcb56999b4d5f5d8654e341009660fe1597612f7a1aeda69c4682f77eda9dbd2',
    'enclosure': 'a151d22a6b7f581874925ca6dfd1a1045a64bf28c0cfbcad2dc5f6adf758eaf2',
    'reader_r': '6f5bf5c2b7a84c16dcfa488cf091ad89276bc2448252557a378321800ffdd0da',
    'fixed_c': 'fe0e565c981e9e97ca585a086532101a69090290e0676a22779321023378cbf4',
    'joined': '055026125bc931906f6571775432bc9d7931aa7d3f02505a2df0ff0c44869e8c',
    'evidence/importer': '80f9bed842d218a95ab15a76b6aac6c6dc4aa3b894a0a72cc4fd9ae482ecf6d8',
    'evidence/seal': '1b44d9008b72400b234a7cb5d5c7618a16dbc71c9cd363828079d2ae44976efe',
}

MERGE = '404d5afa4f9c358bc9b199cf1fe6f07f17c3292f'

def disjoint(a,b):
    return a!=b and a not in b.parents and b not in a.parents

def source_check(root,locations,archive,worker,source_pin):
    need(type(locations) is dict and set(locations)=={'80','90'},'both locations')
    for h in (archive,worker):
        need(type(h) is str and len(h)==64 and all(c in '0123456789abcdef' for c in h),'package pin')
    captures = [Path(locations[k]) for k in ('80','90')]
    for path in [root,*captures]:
        need(path.is_absolute() and '..' not in path.parts,'absolute normalized paths')
    need(disjoint(*captures) and all(disjoint(root,c) for c in captures),'overlap')
    declaration=dict(schema='q3a-source/2',root=str(root),pins=PINS,git=MERGE,
                     locations=locations,archive=archive,worker=worker)
    need(source_pin==digest(encode(declaration)),'source pin')
    # External launcher authenticates archive and worker before import.
    need(digest(Path(__file__).read_bytes())==worker,'worker pin')
    for key in PINS:
        member=root/(key+'.py')
        for item in [*reversed(member.parents),member]:
            need(not item.is_symlink() and not getattr(item,'is_junction',lambda:False)(),'source redirect')
        need(member.resolve(strict=True)==member and member.is_file() and member.stat().st_nlink==1,'source alias')

def load(root):
    # Single-use interpreter. Check all source bytes before executing any.
    sources = {}
    for key,pin in PINS.items():
        path = Path(root).resolve() / (key+'.py')
        name = path.stem
        need(name not in sys.modules, 'dirty worker')
        raw = path.read_bytes()
        need(digest(raw)==pin, key)
        sources[name] = path, raw
    modules = {}
    for name,(path,raw) in sources.items():
        need(name not in sys.modules, 'unexpected import')
        mod = modules[name] = sys.modules[name] = types.ModuleType(name)
        mod.__file__ = str(path)
        exec(compile(raw,str(path),'exec'),vars(mod))
    return modules

def directory_id(path):
    path = Path(path)
    need(path.is_absolute() and '..' not in path.parts, 'absolute path')
    need(all(not p.is_symlink() and not getattr(p,'is_junction',lambda:False)()
             for p in (*path.parents,path)), 'redirect')
    info = path.stat()
    need(path.is_dir() and info.st_ino>0,'directory')
    return digest(encode(dict(schema='q3a-directory/1',path=str(path.resolve(strict=True)),
                              device=info.st_dev,inode=info.st_ino)))

def artifact(row,seal):
    scan=row['audit']['result']
    if scan.get('status')!='LOCAL_BITS_AGREE' or scan.get('first_ambiguity') is not None:
        need(not any(k in row for k in ('C','R','B_update','steps')),'unexpected arithmetic')
        return None
    need(encode(scan)==encode(dict(status='LOCAL_BITS_AGREE',first_ambiguity=None,
                                  coverage=seal.COVERAGE)),'coverage')
    result=seal.arithmetic(row,row['scope'])
    return encode(dict(schema='q3a-exact/1',scope=digest(encode(row['scope'])),result=result,
                       steps=[[t,seal.fraction(b)] for t,b in row['steps']]))

def review(root,files,candidate,assets,original,index,directory,request,external_pin,*,source_pin,locations,archive,worker):
    """Private, quiescent tree required. External pin must come from independent selection."""
    pid = os.getpid()
    root,directory = Path(root),Path(directory)
    locations=dict(locations)
    source_check(root,locations,archive,worker,source_pin)
    need(type(request) is dict and type(request['onset']) is int and request['onset'] in (80,90) and
         str(directory)==locations[str(request['onset'])],'capture locator')
    m = load(root)
    j,o,r = m['joined'],m['oracle'],m['receipt']
    funcs = (o.review,o.scan,j.candidate)
    req = dict(request)
    n,f = req['onset'],req['face']
    need(type(n) is int and n in (80,90) and type(f) is int and f in (300,800),'selection')
    trusted,_ = r.load(original,index,n)
    need(req['completion']==r.FRESH[n]==trusted['completion'] and
         trusted['runtime_pin']==PIN and digest(encode(req))==external_pin,'external selection')
    methods = j.methods()
    need(methods['joined.py']==PINS['joined'],'join')
    def worker_guard():
        need(os.getpid()==pid and j.oracle is r.oracle is sys.modules['oracle'] is o
             and all(x is y for x,y in zip(funcs,(o.review,o.scan,j.candidate))),'worker changed')
    def guard():
        worker_guard()
        need(directory_id(directory)==req['directory_id'],'directory changed')
    worker_guard()
    obs = held.preopen(files,candidate,assets,req,external_pin,o)
    guard()
    bundle,completion = m['importer'].joined_inputs(directory,n,req['completion'])
    guard()
    row = j.candidate(bundle,completion,original,index,n,f)
    guard()
    scope,audit = row['scope'],row['audit']
    ident = audit['identity']
    need(encode({k:ident[k] for k in trusted})==encode(trusted),'receipt identity')
    # Internal shape check only. Independent scope is supplied separately to reconcile.
    internal = dict(onset=n,face=f,completion=req['completion'],methods=methods,
                    first_step=10000,last_step=13999,terminal=14000,identity=ident)
    m['seal'].check_scope(scope,internal)
    need(audit['oracle']==PINS['oracle'] and audit['admitted'] is row['admitted'] is False
         and row['status']=='INDETERMINATE' and audit['runtime_equivalence']=='UNPROVEN','audit')
    raw=artifact(row,m['seal'])
    evidence = encode(dict(arithmetic=None if raw is None else digest(raw),schema='q3a-worker-draft/2',source_pin=source_pin,observation=digest(obs),
                           request=external_pin,scope=digest(encode(scope)),
                           audit=digest(encode(audit)),sources=PINS,admitted=False,scoring=False))
    return obs,row,evidence,raw
