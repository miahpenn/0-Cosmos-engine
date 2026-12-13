"""Offline, evidence-only A0 force and stage comparison. No capture importer."""
import hashlib
import json
import platform
from pathlib import Path
import numpy as np

H, DR, W, N = 0.025, 0.05, 802, 2400
F64 = np.dtype('<f8')
CONTRACT = '82752926f84da6769679691f765d636c510a680cc88130f1aa12185f51087233'
SOURCE = '72cc3ead99ab1ec3878afe701524b85a22cdd452ec18d4a14f780495424eb767'
LEDGER = 'f6164531d0751ee178373eba28246206566e0e9de0eeb861849233fd5e72c160'
SHAPES = dict(trajectory=(4003,4,N), q3_cache=(4001,2,W), q3_drift=(4000,2,W),
              r=(N,), sig=(N,))
COVERAGE = dict(cache_ticks=[10000,14000], drift_steps=[10000,13999],
                cells=[0,801], halo=802, fields=['S','D'], force_count=6417604,
                comparisons_per_update_stage=6416000)

def require(ok, what):
    if not ok:
        raise ValueError(what)

def digest(b):
    return hashlib.sha256(b).hexdigest()

def checked(b, expected):
    require(digest(b) == expected, 'digest mismatch')
    return b

def bits(a):
    return a.view('<u8')

def core(s,d,r):
    """Evaluate full-row local nonlinearities. Only the interior stencil is returned."""
    def lap(u):
        z = r * u
        left = np.empty(W)
        left[0] = -z[0]
        left[1:] = z[:W-1]
        return ((z[1:W+1] - 2*z[:W]) + left) / (DR**2) / r[:W]
    # Keep NumPy array power full width. Do not replace it by x*x*x.
    gs = (s + 0.5*s**3) + ((1.5*s)*d)*d
    gd = (-d + ((1.5*s)*s)*d) + 0.5*d**3
    return np.stack([lap(s)-gs[:W], lap(d)-gd[:W]])

def force_candidates(base, q, prior_q, previous_drift, sigma):
    if previous_drift is not None:
        out = base - sigma[:W]*previous_drift
        return out, out
    # Only the sign of the missing finite half-step velocity can matter.
    # A strict displacement determines that sign. Ties admit both signs.
    lo = np.where(q[:,:W] < prior_q[:,:W], -1., 1.)
    hi = np.where(q[:,:W] > prior_q[:,:W], 1., -1.)
    return base - sigma[:W]*lo, base - sigma[:W]*hi

class Mismatch(Exception):
    pass

def compare(actual, a, b, tick, stage):
    require(np.isfinite(a).all() and np.isfinite(b).all(), 'nonfinite prediction')
    x,y,z = bits(actual),bits(a),bits(b)
    miss = (x != y) & (x != z)
    def item(mask):
        f,i = divmod(int(mask.argmax()),W)
        return dict(tick=tick,stage=stage,field='SD'[f],cell=i,
                    actual=actual[f,i].item().hex(),
                    candidates=[a[f,i].item().hex(),b[f,i].item().hex()])
    if miss.any():
        raise Mismatch(item(miss))
    ambiguous = y != z
    return item(ambiguous) if ambiguous.any() else None

def scan(t, cache, drift, r, sig, onset):
    """Synthetic-capable kernel. No receipt or admission is issued here."""
    require(onset in (80,90), 'onset')
    for (k,shape),x in zip(SHAPES.items(),(t,cache,drift,r,sig)):
        require(isinstance(x,np.ndarray) and x.shape == shape and
                x.dtype.str == '<f8' and x.strides[-1] == 8,k)
        require(np.isfinite(x).all(), k+' nonfinite')
    require(np.array_equal(bits(r),bits((np.arange(N)+.5)*DR)), 'radius')
    require(not bits(sig[:803]).any(), 'tube sigma must be positive zero')
    require(np.max(np.abs(sig-.3*np.clip((r-onset)/30,0,1)**2)) < 1e-14, 'onset profile')
    uncertain = None
    count = 0
    def force(k):
        nonlocal uncertain,count
        q = t[k+1,:2]
        a,b = force_candidates(core(*q,r),q,t[k,:2],drift[k-1] if k else None,sig)
        issue = compare(cache[k],a,b,10000+k,'force')
        uncertain = uncertain or issue
        count += 2*W
    try:
        with np.errstate(over='raise',invalid='raise',divide='raise',under='ignore'):
            force(0)
            for k in range(4000):
                tick = 10000+k
                v = drift[k]
                expected = t[k+1,2:,:W] + (0.5*H)*cache[k]
                compare(v,expected,expected,tick,'kick1')
                expected = t[k+1,:2,:W] + H*v
                compare(t[k+2,:2,:W],expected,expected,tick,'drift')
                force(k+1)
                expected = v + (0.5*H)*cache[k+1]
                compare(t[k+2,2:,:W],expected,expected,tick,'kick2')
    except Mismatch as exc:
        return dict(status='MISMATCH',first=exc.args[0],first_ambiguity=uncertain)
    require(count == COVERAGE['force_count'],'incomplete scan')
    return dict(status='INDETERMINATE' if uncertain else 'LOCAL_BITS_AGREE',
                first_ambiguity=uncertain,coverage=COVERAGE.copy())

def unique(pairs):
    require(len(dict(pairs)) == len(pairs),'duplicate JSON key')
    return dict(pairs)

CODE = {
  "contract": "82752926f84da6769679691f765d636c510a680cc88130f1aa12185f51087233",
  "capture_source": "72cc3ead99ab1ec3878afe701524b85a22cdd452ec18d4a14f780495424eb767",
  "q3a_spec": "a12da5e20afc912fd5dfa4c2d6237d9a1aefd62a77e6ee6c98a62744f680f0c1",
  "q3a_gate": "0a653d1a3a74be2f3af13a789bea0b62f1d5856fb456f0461c8a8974b86de811",
  "readback_verify": "9331f62493d4743030de601fd9429b17c507fd80bb6a59ee8d7282dc53d3f837",
  "driver": "7f1f911ab3223890f30b3354270815bd29f8b2087abc858c4285f2043b4dde5a"
}
START = dict(trajectory=9999, q3_cache=10000, q3_drift=10000)
SMALL = {'r.npy','sig.npy','run_record.json','tick_row_sha256.txt','SHA256SUMS'}
NPZ='f3675f7111507a530b78694979d5c37f6ef57cfb7dfaec46270cab6d9a43cf95'

def decode(b):
    require(type(b) is bytes, 'immutable JSON required')
    return json.loads(b,object_pairs_hook=unique)

def validsha(v):
    return type(v) is str and len(v)==64 and all(c in '0123456789abcdef' for c in v)

def bind(proof, trusted):
    """Authenticate raw verify-bundle stdout against independent external inputs.
    trusted must be supplied separately from the bundle, never inferred from it.
    Returns hashes derived from the actual listed records, not a caller's verified flag.
    """
    for k in ('completion','runtime_pin','stdout_sha256'):
        require(validsha(trusted[k]),k)
    require(trusted['verifier']==CODE['readback_verify'] and
            trusted['contract']==CONTRACT and trusted['onset'] in (80,90) and
            type(trusted['exit']) is int and trusted['exit']==0,'external pins or exit')
    v=decode(checked(proof['stdout'],trusted['stdout_sha256']))
    require(v['command']=='verify-bundle' and v['result']=='BUNDLE VERIFIED'
            and v['findings']==[] and v['contract_sha256']==CONTRACT
            and v['completion_sha256']==trusted['completion']
            and v['records']=={k:'READBACK VERIFIED' for k in START},'verifier result')
    cm=decode(checked(proof['completion'],trusted['completion']))
    require(cm['schema']=='a0-completion-manifest/1' and cm['kind']=='capture'
            and cm.get('inert',False) is False and cm['contract_sha256']==CONTRACT
            and cm['pin_sha256']==trusted['runtime_pin'] and cm['onset']==trusted['onset']
            and set(cm['records'])==set(START),'completion identity')
    entries={e['path']:e for e in cm['files']}
    require(len(entries)==len(cm['files'])==v['files'],'inventory')
    require(SMALL <= entries.keys(), 'missing mandatory small file')
    wanted=SMALL.copy()
    for name in START:
        wanted.add('chunks/'+name+'.manifest.json')
        wanted.update('chunks/%s.chunk%04d.bin'%(name,i)
                      for i in range(1+(SHAPES[name][0]+63)//64))
    require(set(entries)==wanted,'unexpected inventory')
    for name,key in [('SHA256SUMS','sums'),('tick_row_sha256.txt','ticks')]:
        raw=proof[key]
        require(type(raw) is bytes and len(raw)==entries[name]['bytes'],name+' length')
        checked(raw,entries[name]['sha256'])
    sums=''.join(entries[path]['sha256']+'  '+path+'\n'
                 for path in sorted(wanted-{'SHA256SUMS'})).encode()
    require(proof['sums']==sums,'SHA256SUMS content')
    require(not {'INCOMPLETE.json','completion_manifest.REJECTED.json'} & entries.keys(),'rejected')
    def listed(path,b):
        require(entries[path]['bytes']==len(b),'listed size')
        return decode(checked(b,entries[path]['sha256']))
    run=listed('run_record.json',proof['run'])
    require(run['small_files']=={k:entries[k]['sha256'] for k in
            ('r.npy','sig.npy','tick_row_sha256.txt')},'small-file join')
    info=run['info']
    require([info[k] for k in ('boundaries','steps','last_boundary','trajectory_rows')]
            ==[14002,14001,14001,4003],'capture counts')
    require(run['kind']=='capture' and run.get('inert',False) is False and
            run['pin_sha256']==trusted['runtime_pin'] and run['onset']==trusted['onset']
            and run['code']==CODE and run['contract_sha256']==CONTRACT and
            run['npz_sha256']==NPZ and run['gate']['pass'] is True and
            [run['n_steps'],run['dr'],run['dt'],run['rmax'],run['T']]==[14001,DR,H,120,350.025],
            'run binding')
    for k in ('runtime_equal','same_container','same_code','threads_ok','numeric_ok'):
        require(run['gate']['verdicts'][k] is True,'failed gate '+k)
    hashes={k:entries[k+'.npy']['sha256'] for k in ('r','sig')}
    manifest={}
    for name,start in START.items():
        rec=cm['records'][name]
        require(rec['manifest']=='chunks/'+name+'.manifest.json','manifest path')
        b=proof['manifests'][name]
        m=listed(rec['manifest'],checked(b,rec['manifest_sha256']))
        shape=SHAPES[name]
        require(m['schema']=='a0-readback-manifest/1' and m['name']==name
                and m['shape']==list(shape) and m['descr']=='<f8'
                and m['fortran_order'] is False and m['rows_per_chunk']==64
                and (m['tick_start'],m['tick_end'])==(start,start+shape[0]-1),
                name+' metadata')
        require(m['whole_sha256']==rec['whole_sha256']==run['records'][name]['whole_sha256']
                and rec['manifest_sha256']==run['records'][name]['manifest_sha256'],name+' join')
        hashes[name]=m['whole_sha256']
        manifest[name]=m
    require(all(validsha(v) for v in hashes.values()),'record digests')
    return hashes,manifest,entries,info['row_sha256_list_sha256']

def array(name,b,sha,m,entries):
    import io
    shape=SHAPES[name]
    require(type(b) is bytes and b.startswith(b'\x93NUMPY\x01\x00'),name)
    checked(b,sha)
    off=10+int.from_bytes(b[8:10],'little')
    require(len(b)==off+int(np.prod(shape))*8,name+' byte count')
    fp=io.BytesIO(b[:off])
    fp.seek(8)
    got,order,dtype=np.lib.format.read_array_header_1_0(fp)
    require(got==shape and not order and dtype.str=='<f8' and fp.tell()==off,name+' header')
    if m is None:
        require(len(b)==entries[name+'.npy']['bytes'],name+' listed length')
    else:
        row=shape[1]*shape[2]*8
        require(m['source_bytes']==len(b) and m['header_len']==off and m['row_bytes']==row
                and len(m['chunks'])==1+(shape[0]+63)//64,name+' plan')
        for i,c in enumerate(m['chunks']):
            require(c['file']=='%s.chunk%04d.bin'%(name,i),'chunk path')
            k=(i-1)*64
            count=min(64,shape[0]-k)
            start=START[name]+k
            want=('rows',off+k*row,count*row,start,start+count-1) if i else ('header',0,off,None,None)
            require(i==c['index'] and want==tuple(c[v] for v in
                    ('kind','offset','length','tick_start','tick_end')),name+' chunk plan')
            entry=entries['chunks/'+c['file']]
            require(entry['bytes']==want[2] and entry['sha256']==c['sha256']==
                    digest(memoryview(b)[want[1]:want[1]+want[2]]),name+' chunk digest')
    return np.frombuffer(b,dtype=F64,offset=off).reshape(shape)

def review(files, proof, trusted):
    """No file discovery. Any exception blocks use. Diagnostic only."""
    hashes,manifests,entries,row_pin=bind(proof,trusted)
    require(set(files)==set(SHAPES),'array inventory')
    arrays=[array(k,files[k],hashes[k],manifests.get(k),entries) for k in SHAPES]
    rows=[digest(memoryview(row).cast('B')) for row in arrays[0]]
    ticks=''.join(f'{t} {sha}\n' for t,sha in enumerate(rows,START['trajectory'])).encode()
    require(ticks==proof['ticks'],'trajectory row binding')
    require(digest('\n'.join(rows).encode())==row_pin,'row digest-list binding')
    result=scan(*arrays,trusted['onset'])
    return dict(result=result,identity=dict(trusted,hashes=hashes,reader=LEDGER,source=SOURCE,
                inventory_count=len(entries),row_digest_list=row_pin),
                oracle=digest(Path(__file__).read_bytes()),numpy=np.__version__,
                python=platform.python_version(),platform=platform.platform(),
                runtime_equivalence='UNPROVEN',admitted=False,donor='UNRESOLVED',
                q3a_allowance='NOT_EVALUATED',validated_totals=False)
