"""Synthetic only. No CLI inputs, private observations, or live authority."""
from pathlib import Path
from fractions import Fraction as F
from unittest.mock import patch
import json, multiprocessing as mp, os, secrets, sqlite3, sys, tempfile, hashlib

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bridge as b
from bridge import check, encode as enc, sha

LIMIT = 512 * 1024
SCRIPT = sha(Path(__file__).read_bytes())
BRIDGE = 'e8458f35a4a2356c7c3030a0a900a264d27da309e1fd8c72fc594f83573f018e'

def decode(raw):
    check(0 < len(raw) <= LIMIT, 'frame size')
    x = json.loads(raw)
    check(enc(x) == raw, 'canonical frame')
    return x

def receive(pipe):
    check(pipe.poll(120), 'timeout')
    return pipe.recv_bytes(LIMIT)

def journal(tmp):
    db = sqlite3.connect(tmp / 'runs.sqlite', timeout=5)
    db.execute('PRAGMA synchronous=FULL')
    db.execute('CREATE TABLE IF NOT EXISTS runs(id TEXT PRIMARY KEY,state TEXT,obs BLOB,final BLOB)')
    return db

def reserve(db, launch):
    with db:
        db.execute("INSERT INTO runs VALUES (?, 'RESERVED', NULL, NULL)", (launch,))

def transition(db, launch, old, new, obs=None, final=None):
    with db:
        n = db.execute('UPDATE runs SET state=?,obs=coalesce(?,obs),final=coalesce(?,final) WHERE id=? AND state=?',
                       (new, obs, final, launch, old)).rowcount
        check(n == 1, 'consumed transition')

def observation(ctx, pid):
    return enc(dict(synthetic=True, mock_ab=True, pid=pid, context=ctx))

def child(pipe, tmp, plan, pair, reject):
    # Only parent-created synthetic metadata passes into the fresh worker.
    ctx = decode(receive(pipe))
    check(ctx['launch'] == sha(enc(plan)) and ctx['script'] == SCRIPT, 'launch')
    w, root = b.stage(tmp / 'child')
    mods = w.load(root)
    directory = tmp / 'fixture'
    req, kw = plan['request'], plan['source']
    events = []
    def spy(name, fn):
        def call(*a, **kw):
            events.append(name)
            return fn(*a, **kw)
        return call
    def gate(files, candidate, assets, scope, pin, oracle):
        check(oracle is mods['oracle'] and scope == req and pin == sha(enc(req)), 'oracle or request')
        raw = observation(ctx, os.getpid())
        if reject:
            raw = observation(dict(ctx, challenge='stale'), os.getpid())
        pipe.send_bytes(raw)
        msg = decode(receive(pipe))
        if msg == {'stop': True}:
            raise PermissionError('synthetic reject')
        check(msg == {'release': sha(raw)}, 'release channel')
        db = journal(tmp)
        saved = db.execute('SELECT state,obs FROM runs WHERE id=?', (ctx['launch'],)).fetchone()
        db.close()
        check(saved == ('RELEASING', raw) and not events, 'release order')
        return raw
    def c(face, rows):
        check(face == 300 and len(rows) == 4001 and
              [len(rows[-1][k][0]) for k in 'qpa'] == [303,302,301], 'projection')
        return F(1),F(3),F(-2),F(1,7)
    def r(face, rows):
        check(face == 300 and len(rows) == 4001, 'R projection')
        return F(-1),F(-3),F(2)
    def trace(face, rows):
        check(face == 300 and [i for i,_ in rows] == list(range(10000,14001)), 'ticks')
        n = plan['total']
        return F(n), (F(n,4000),)*4000
    imp, o, rec = mods['importer'],mods['oracle'],mods['receipt']
    try:
        with (patch.object(w,'load',return_value=mods), patch.object(w,'PIN',pair[0]['runtime_pin']),
              patch.object(w.held,'preopen',gate), patch.dict(rec.FRESH,{80:req['completion']}),
              patch.object(rec,'load',return_value=pair),
              patch.object(w,'directory_id',spy('directory',w.directory_id)),
              patch.object(imp,'joined_inputs',spy('import',imp.joined_inputs)),
              patch.object(imp,'read_one',spy('open',imp.read_one)),
              patch.object(o,'scan',spy('scan',o.scan)),
              patch.object(mods['fixed_c'],'read',spy('C',c)),
              patch.object(mods['reader_r'],'read',spy('R',r)),
              patch.object(mods['enclosure'],'_trace',spy('B',trace))):
            obs,row,ev,raw = w.review(root,{},b'',{},b'',b'',directory,req,sha(enc(req)),**kw)
    except PermissionError:
        check(reject and not events,'touch before release')
        pipe.send_bytes(enc(dict(rejected=True,events=events)))
        pipe.close()
        return
    check(not reject and row['admitted'] is False and row['status']=='INDETERMINATE','status')
    check(events == ['directory','import'] + ['open']*201 + ['directory','scan','C','R','B','directory'],'event order')
    # Carry the exact raw artifact and the separately serialized worker result.
    pipe.send_bytes(enc(dict(observation=sha(obs), context=ctx, scope=row['scope'],audit=row['audit'],
                             evidence=ev.decode('ascii'),exact=raw.decode('ascii'),
                             result=mods['seal'].arithmetic(row,row['scope']),events=events)))
    pipe.close()

def independent(scope,n):
    # Derive the expected trace directly from the fixture declaration.
    step = '1/4000' if n == 1 else '1/2000'
    wire = ''.join(f'{i} {step}\n' for i in range(10000,14000)).encode()
    return dict(C=['1/1','3/1','-2/1','1/7'],R=['-1/1','-3/1','2/1'],B_update=f'{n}/1',
                trace_sha256=sha(wire),scoped_trace_sha256=sha(b'Q3a/r2\0'+enc(scope)+b'\0'+wire))

def verify(raw,obs,ctx,plan,expected):
    d = decode(raw)
    check(set(d)==set('observation context scope audit evidence exact result events'.split()),'final fields')
    check(d['observation']==sha(obs) and enc(d['context'])==enc(ctx),'foreign attempt')
    check(d['events']==['directory','import']+['open']*201+['directory','scan','C','R','B','directory'],'access order')
    b.seal.check_scope(d['scope'],expected)
    audit = d['audit']
    check(enc(audit['identity'])==enc(expected['identity']) and audit['oracle']==b.PINS['oracle']
          and audit['admitted'] is False and audit['runtime_equivalence']=='UNPROVEN','audit')
    check(enc(audit['result'])==enc(dict(status='LOCAL_BITS_AGREE',first_ambiguity=None,
                                         coverage=b.seal.COVERAGE)), 'clean scan')
    ev = d['evidence'].encode('ascii')
    exact = d['exact'].encode('ascii')
    check(ev==enc(dict(schema='q3a-worker-draft/2',source_pin=plan['source']['source_pin'],
          observation=sha(obs),request=sha(enc(plan['request'])),scope=sha(enc(expected)),
          audit=sha(enc(audit)),sources=b.PINS,admitted=False,scoring=False,arithmetic=sha(exact))),'evidence')
    want = independent(expected,plan['total'])
    result = b.read_exact(exact,sha(exact),expected)
    check(result==sha(enc(want)) and enc(d['result'])==enc(want),'fixture result')
    # Test-only reducer inputs, never usable for real evidence.
    data=decode(exact)
    row=dict(scope=expected,audit=audit,admitted=False,status='INDETERMINATE',
             steps=tuple((i,F(v)) for i,v in data['steps']),**d['result'])
    row.update(C=tuple(map(F,row['C'])),R=tuple(map(F,row['R'])),B_update=F(row['B_update']))
    h=sha(b'manufactured')
    pre=enc(dict(schema='q3a-candidate-review/1',profile=h,checks=h,measurement=h,
                 runtime_pin='e'*64,checks_met=True,max_ulp_matches=True,libm_same_max=True,word_differences=0))
    rr=enc(dict(schema='q3a-process-review/1',preflight=sha(pre),profile=h,runtime_pin='e'*64,
                same_process_checks=True,process_evidence=sha(ev),scope=sha(enc(expected)),
                audit=sha(enc(audit)),result=result))
    out=b.seal.reduce_row(row,expected,pre,sha(pre),rr,sha(rr))
    check(out['seal_sha256']==sha(out['seal_bytes']) and not out['admitted'] and not out['scoring']
          and decode(out['seal_bytes'])['result']==want,'held seal')
    return dict(scan=audit['result'],exact=sha(exact),result=result,held_seal=out['seal_sha256'],
                B=want['B_update'],trace=want['trace_sha256'],opens=d['events'].count('open'))

def run(tmp):
    import numpy as np
    check(sys.platform=='linux' and np.__version__=='2.3.5' and b.HARNESS==BRIDGE,'platform or bridge')
    w, root = b.stage(tmp/'parent')
    mods = w.load(root)
    b.PINS,b.seal = w.PINS,mods['seal']
    sys.path.insert(0,str(root))
    import checks_joined
    bundle,cm,pair = checks_joined.build(onset=80)
    check(len(bundle)==200 and pair[0]['runtime_pin']=='e'*64,'synthetic trust')
    meta=enc(dict(completion=sha(cm),r=sha(bundle['r.npy']),sig=sha(bundle['sig.npy']),
                  row_digest_list=json.loads(bundle['run_record.json'])['info']['row_sha256_list_sha256'],
                  inventory_count=len(bundle)))
    expected=b.expected_scope(pair[0],300,meta,sha(meta))
    directory=tmp/'fixture'
    (directory/'chunks').mkdir(parents=True)
    for name,data in bundle.items():
        (directory/name).write_bytes(data)
    (directory/mods['importer'].COMPLETION).write_bytes(cm)
    del bundle,data
    req=dict(onset=80,face=300,directory_id=w.directory_id(directory),completion=sha(cm))
    locations={'80':str(directory),'90':str(tmp/'unused')}
    source=sha(enc(dict(schema='q3a-source/2',root=str(tmp/'child'/'source'),pins=w.PINS,git=w.MERGE,
                         locations=locations,archive=BRIDGE,worker=b.WORKER)))
    kw=dict(source_pin=source,locations=locations,archive=BRIDGE,worker=b.WORKER)
    db=journal(tmp)
    spawn=mp.get_context('spawn')
    print(enc(dict(script=SCRIPT,bridge=BRIDGE,worker=b.WORKER,numpy=np.__version__,
                   python=sys.version,umath=sha(Path(np._core._multiarray_umath.__file__).read_bytes()),
                   synthetic=True,preopen='mock',arithmetic='instrumented')).decode(),flush=True)
    previous=None
    for n in (0,1,2):
        reject=n==0
        plan=dict(request=req,source=kw,total=n,instance=secrets.token_hex(32))
        launch=sha(enc(plan))
        reserve(db,launch)
        ctx=dict(launch=launch,instance=plan['instance'],challenge=secrets.token_hex(32),
                 script=SCRIPT,request=sha(enc(req)),source=source,scope=sha(enc(expected)))
        pipe,endpoint=spawn.Pipe()
        p=spawn.Process(target=child,args=(endpoint,tmp,plan,pair,reject))
        p.start()
        endpoint.close()
        try:
            pipe.send_bytes(enc(ctx))
            obs=receive(pipe)
            valid=obs==observation(ctx,p.pid) and p.is_alive()
            if not valid:
                check(reject and obs==observation(dict(ctx,challenge='stale'),p.pid),'bad observation')
                pipe.send_bytes(enc({'stop':True}))
            else:
                check(not reject,'stale admitted')
                transition(db,launch,'RESERVED','ACCEPTED',obs=obs)
                transition(db,launch,'ACCEPTED','RELEASING')
                pipe.send_bytes(enc(dict(release=sha(obs))))
            final=receive(pipe)
            p.join(120)
            check(p.exitcode==0,'child exit')
            check(pipe.poll(5),'missing EOF')
            try:
                pipe.recv_bytes(LIMIT)
                raise ValueError('extra child message')
            except EOFError:
                pass
            if reject:
                check(final==enc(dict(rejected=True,events=[])),'early access')
                transition(db,launch,'RESERVED','REJECTED')
                report=dict(stale_rejected=True,events=[],releases=0)
            else:
                report=verify(final,obs,ctx,plan,expected)
                if previous is not None:
                    old=decode(previous)
                    swapped=decode(final)
                    swapped['exact']=old['exact']
                    swapped['result']=old['result']
                    ev=decode(swapped['evidence'].encode())
                    ev['arithmetic']=sha(old['exact'].encode())
                    swapped['evidence']=enc(ev).decode()
                    # Keep the current observation and even rehash the substituted artifact.
                    for reason,bad in [('foreign attempt',previous),('fixture result',enc(swapped)),
                                       ('canonical frame',final+b' ')]:
                        try:
                            verify(bad,obs,ctx,plan,expected)
                        except ValueError as exc:
                            check(str(exc)==reason,'unexpected rejection')
                        else:
                            raise ValueError('accepted substitution')
                    report.update(foreign_frame_rejected=True,rehash_swap_rejected=True,trailing_rejected=True)
                transition(db,launch,'RELEASING','HELD',final=final)
                previous=final
                report.update(releases=1,observation=sha(obs),final=sha(final))
            db.close()
            db=journal(tmp)
            try:
                reserve(db,launch)
                raise ValueError('duplicate reservation')
            except sqlite3.IntegrityError:
                pass
            saved=db.execute('SELECT state,obs,final FROM runs WHERE id=?',(launch,)).fetchone()
            check(saved==(('REJECTED',None,None) if reject else ('HELD',obs,final)),'journal')
            print(enc(dict(report,case=n,exit=p.exitcode,duplicate_rejected=True,
                           launch=launch,admitted=False,scoring=False)).decode(),flush=True)
        finally:
            if p.is_alive():
                p.kill()
                p.join()
            pipe.close()
    db.close()

if __name__=='__main__':
    check(len(sys.argv)==1,'no external input')
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp).resolve())
