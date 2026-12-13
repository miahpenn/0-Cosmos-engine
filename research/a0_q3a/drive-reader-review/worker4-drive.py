"""Four-row held review worker for plan r4. No CLI, launch authority or receipt issuer.
After release this worker can open a capture: never invoke it on real inputs without the
owner's go, an authenticated launcher (launch5.py) and independent review.

One process, one module load, one same-child A/B observation, one release, then four
held dispositions in the fixed order 80/300, 80/800, 90/300, 90/800."""
import os
import stat
import sys
import types
from pathlib import Path
from candidate import digest, encode, need
import held4

PINS = {  # unchanged from r7 worker.py 2ef39459 (PR #641 merge 404d5afa)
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
ROW_ERRORS = (ValueError, KeyError, TypeError, IndexError, ArithmeticError, OSError, MemoryError)


class StopAttempt(Exception):
    """Attempt-level stop. Never caught as a row block."""


def guard_need(ok, why):
    if not ok:
        raise StopAttempt(why)


def disjoint(a, b):
    return a!=b and a not in b.parents and b not in a.parents


def source_check(root, sources, destinations, support, archive, worker, source_pin):
    """Canonical q3a-source/4 declaration: adapter root, transport sources, local
    destinations, adapter pins, support-module pins, archive and worker digests."""
    for d in (sources, destinations):
        need(type(d) is dict and set(d)=={'80','90'},'both onsets')
    need(type(support) is dict and set(support)=={'candidate','held','held4'},'support pins')
    for h in (archive, worker, *support.values()):
        need(held4.valid(h),'package pin')
    paths = [Path(root)] + [Path(d[k]) for d in (sources,destinations) for k in ('80','90')]
    for p in paths:
        need(p.is_absolute() and '..' not in p.parts,'absolute normalized paths')
    for i,p in enumerate(paths):
        for q in paths[i+1:]:
            need(disjoint(p,q),'overlap')
    declaration = dict(schema='q3a-source/4',root=str(root),pins=PINS,git=MERGE,support=support,
                       sources=sources,destinations=destinations,archive=archive,worker=worker)
    need(source_pin==digest(encode(declaration)),'source pin')
    need(digest(Path(__file__).read_bytes())==worker,'worker pin')
    for key in PINS:
        member = Path(root)/(key+'.py')
        for item in [*reversed(member.parents),member]:
            need(not item.is_symlink(),'source redirect')
        need(member.resolve(strict=True)==member and member.is_file() and member.stat().st_nlink==1,'source alias')


def load(root):
    # As r7 worker.load: check all source bytes before executing any.
    sources = {}
    for key,pin in PINS.items():
        path = Path(root).resolve()/(key+'.py')
        name = path.stem
        need(name not in sys.modules,'dirty worker')
        raw = path.read_bytes()
        need(digest(raw)==pin,key)
        sources[name] = path,raw
    modules = {}
    for name,(path,raw) in sources.items():
        need(name not in sys.modules,'unexpected import')
        mod = modules[name] = sys.modules[name] = types.ModuleType(name)
        mod.__file__ = str(path)
        exec(compile(raw,str(path),'exec'),vars(mod))
    return modules


def directory_id(path):
    # As r7 worker.directory_id. Identifies the directory, not its contents.
    path = Path(path)
    need(path.is_absolute() and '..' not in path.parts,'absolute path')
    need(all(not p.is_symlink() for p in (*path.parents,path)),'redirect')
    info = path.stat()
    need(path.is_dir() and info.st_ino>0,'directory')
    return digest(encode(dict(schema='q3a-directory/1',path=str(path.resolve(strict=True)),
                              device=info.st_dev,inode=info.st_ino)))


DIR_FLAGS = os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW|os.O_CLOEXEC


def path_key(path):
    # The directory the path names right now, without following a final symlink.
    info = os.lstat(path)
    need(stat.S_ISDIR(info.st_mode),'directory')
    return info.st_dev,info.st_ino


def hold_directory(path, pinned):
    """Open the pinned destination before release and keep it open to the end. While this
    fd is open its inode cannot be freed, so a replacement directory can never share it."""
    need(directory_id(path)==pinned,'directory changed')
    fd = os.open(path,DIR_FLAGS)
    try:
        info = os.fstat(fd)
        need(stat.S_ISDIR(info.st_mode) and (info.st_dev,info.st_ino)==path_key(path),'directory changed')
    except BaseException:
        os.close(fd)
        raise
    return fd,(info.st_dev,info.st_ino)


def same_directory(path, fd, key, pinned):
    # True only if the path still names the very directory held open since before release.
    info = os.fstat(fd)
    return ((info.st_dev,info.st_ino)==key and info.st_nlink>0 and path_key(path)==key
            and directory_id(path)==pinned)


def populate(source, destination, dirfd, completion_pin, importer, *, drive_source=None):
    """After release only. Copy the members the pinned completion lists into the pinned,
    still-empty destination, writing through the held directory fd. Source bytes are
    transport: trust comes from the pins."""
    source = Path(source)
    need(not os.listdir(dirfd),'destination not empty')
    def read_source(name):
        if drive_source is not None:
            return drive_source.read(name)
        return (source/name).read_bytes()
    raw = read_source(importer.COMPLETION)
    need(digest(raw)==completion_pin,'wrong completion')
    cm = importer.parse(raw)
    entries = cm['files']
    need(type(entries) is list and len(entries)==len(importer.MEMBERS)
         and {e['path'] for e in entries}==set(importer.MEMBERS),'completion inventory')
    if drive_source is not None:
        drive_source.bind_manifest(raw, cm)
    os.mkdir('chunks',0o700,dir_fd=dirfd)
    def write(name, data):
        fd = os.open(name,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW|os.O_CLOEXEC,0o400,dir_fd=dirfd)
        try:
            view = memoryview(data)
            while view:
                view = view[os.write(fd,view):]
            os.fsync(fd)
        finally:
            os.close(fd)
    for e in entries:
        data = read_source(e['path'])
        need(len(data)==e['bytes'] and digest(data)==e['sha256'],'member digest')
        write(e['path'],data)
        del data
    write(importer.COMPLETION,raw)
    os.fsync(dirfd)
    return len(entries)+1


def artifact(row, seal):
    # Unchanged from r7 worker.artifact.
    scan = row['audit']['result']
    if scan.get('status')!='LOCAL_BITS_AGREE' or scan.get('first_ambiguity') is not None:
        need(not any(k in row for k in ('C','R','B_update','steps')),'unexpected arithmetic')
        return None
    need(encode(scan)==encode(dict(status='LOCAL_BITS_AGREE',first_ambiguity=None,
                                  coverage=seal.COVERAGE)),'coverage')
    result = seal.arithmetic(row,row['scope'])
    return encode(dict(schema='q3a-exact/1',scope=digest(encode(row['scope'])),result=result,
                       steps=[[t,seal.fraction(b)] for t,b in row['steps']]))


def review4(root, refs, candidate, assets, original, index, request, external_pin, context,
            release, *, sources, destinations, support, source_pin, archive, worker, drive_sources=None):
    """Return (observation, dispositions). release(observation) blocks until the supervisor
    has durably accepted that exact observation, and raises if it does not. Both destination
    directories are opened before preopen and held open to the end; every guard compares the
    path with the held fd (device, inode, link count) and the pinned directory id."""
    pid = os.getpid()
    root = Path(root)
    source_check(root,sources,destinations,support,archive,worker,source_pin)
    held4.check_request(request)
    need(digest(encode(request))==external_pin,'external selection')
    m = load(root)
    j,o,r,imp = m['joined'],m['oracle'],m['receipt'],m['importer']
    funcs = (o.review,o.scan,j.candidate,imp.joined_inputs)
    for n in ('80','90'):
        trusted,_ = r.load(original,index,int(n))
        need(request['completions'][n]==r.FRESH[int(n)]==trusted['completion']
             and trusted['runtime_pin']==held4.c.PIN,'receipt selection')
    methods = j.methods()
    need(methods['joined.py']==PINS['joined'],'join')
    held = {}
    try:
        for n in ('80','90'):
            held[n] = hold_directory(destinations[n],request['directory_ids'][n])
        return _review(refs,candidate,assets,original,index,request,external_pin,context,release,
                       sources,destinations,source_pin,held,j,o,r,imp,m,funcs,methods,pid,drive_sources)
    finally:
        for fd,_ in held.values():
            os.close(fd)


def _review(refs, candidate, assets, original, index, request, external_pin, context, release,
            sources, destinations, source_pin, held, j, o, r, imp, m, funcs, methods, pid, drive_sources):
    def worker_guard():
        guard_need(os.getpid()==pid and j.oracle is r.oracle is sys.modules['oracle'] is o
                   and all(x is y for x,y in zip(funcs,(o.review,o.scan,j.candidate,imp.joined_inputs))),
                   'worker changed')
    def dir_guard(n):
        fd,key = held[n]
        try:
            same = same_directory(destinations[n],fd,key,request['directory_ids'][n])
        except ROW_ERRORS:
            same = False
        guard_need(same,'directory changed')
    worker_guard()
    for n in ('80','90'):
        dir_guard(n)
    obs = held4.preopen4(refs,candidate,assets,request,external_pin,o,context)
    worker_guard()
    for n in ('80','90'):
        dir_guard(n)
    release(obs)                       # no capture-side access of any kind before this returns
    worker_guard()
    out = []
    def record(n, f, disposition, reason=None, row=None, raw=None):
        scope = None if row is None else row['scope']
        audit = None if row is None else row['audit']
        evidence = encode(dict(schema='q3a-worker-draft/4',attempt=request['attempt'],row=[int(n),f],
                               disposition=disposition,reason=reason,source_pin=source_pin,
                               observation=digest(obs),request=external_pin,
                               scope=None if scope is None else digest(encode(scope)),
                               audit=None if audit is None else digest(encode(audit)),
                               arithmetic=None if raw is None else digest(raw),
                               sources=PINS,admitted=False,scoring=False))
        out.append(dict(row=[int(n),f],disposition=disposition,reason=reason,
                        held=row,evidence=evidence,exact=raw))
    for n in ('80','90'):
        dir_guard(n)
        bundle = None
        try:
            drive_source = None if drive_sources is None else drive_sources[n]
            populate(sources[n],destinations[n],held[n][0],request['completions'][n],imp,
                     drive_source=drive_source)
            dir_guard(n)
            bundle,completion = imp.joined_inputs(destinations[n],int(n),request['completions'][n])
            dir_guard(n)
        except ROW_ERRORS as exc:
            dir_guard(n)               # a changed directory stops the attempt; it is never a row block
            for f in (300,800):
                record(n,f,'BLOCKED',f'stage/import: {type(exc).__name__}: {exc}'[:300])
            continue
        for f in (300,800):
            try:
                row = j.candidate(bundle,completion,original,index,int(n),f)
            except ROW_ERRORS as exc:
                worker_guard()
                record(n,f,'BLOCKED',f'adapter: {type(exc).__name__}: {exc}'[:300])
                continue
            worker_guard()
            dir_guard(n)
            scope,audit = row['scope'],row['audit']
            try:
                ident = audit['identity']
                trusted,_ = r.load(original,index,int(n))
                need(encode({k:ident[k] for k in trusted})==encode(trusted),'receipt identity')
                internal = dict(onset=int(n),face=f,completion=request['completions'][n],methods=methods,
                                first_step=10000,last_step=13999,terminal=14000,identity=ident)
                m['seal'].check_scope(scope,internal)
                need(audit['oracle']==PINS['oracle'] and audit['admitted'] is row['admitted'] is False
                     and row['status']=='INDETERMINATE' and audit['runtime_equivalence']=='UNPROVEN','audit')
                raw = artifact(row,m['seal'])
            except ROW_ERRORS as exc:
                record(n,f,'BLOCKED',f'held check: {type(exc).__name__}: {exc}'[:300],row=row)
                continue
            record(n,f,'HELD_CLEAN' if raw is not None else 'HELD_SCAN_STOP',
                   None if raw is not None else 'force or stage not established',row=row,raw=raw)
        del bundle
    need([d['row'] for d in out]==held4.ROWS,'four dispositions')
    worker_guard()
    return obs,out
