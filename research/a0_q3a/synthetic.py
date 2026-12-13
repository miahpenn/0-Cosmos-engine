"""In-memory synthetic data only. Does not run the remote verifier or perform a storage dry load."""
import io, json, unittest
import numpy as np
import oracle as o
R=(np.arange(2400)+.5)*.05

def encode(x):
    return json.dumps(x,sort_keys=True).encode()

def npy(a):
    stream=io.BytesIO()
    np.save(stream,a,allow_pickle=False)
    return stream.getvalue()

def fixture(files,onset,edit=None,fault=None):
    entries=[]
    def add(name,b):
        sha=o.digest(b)
        entries.append(dict(path=name,bytes=len(b),sha256=sha))
        return sha
    pin='e'*64
    for key in ('r','sig'):
        add(key+'.npy',files[key])
    rec={}; manifests={}
    for k,start in o.START.items():
        raw=files[k]; off=10+int.from_bytes(raw[8:10],'little')
        shape=o.SHAPES[k]; row=8*shape[1]*shape[2]
        chunks=[]
        def chunk(pos,size,first,last):
            i=len(chunks)
            f=f'{k}.chunk{i:04d}.bin'
            sha=add('chunks/'+f,memoryview(raw)[pos:pos+size])
            chunks.append(dict(index=i,kind='rows' if i else 'header',offset=pos,length=size,
                               file=f,sha256=sha,tick_start=first,tick_end=last))
        chunk(0,off,None,None)
        for i in range(0,shape[0],64):
            n=min(shape[0]-i,64)
            chunk(off+i*row,n*row,start+i,start+i+n-1)
        m=dict(schema='a0-readback-manifest/1',name=k,source_bytes=len(raw),header_len=off,
               descr='<f8',fortran_order=False,shape=list(shape),row_bytes=row,rows_per_chunk=64,
               tick_start=start,tick_end=start+shape[0]-1,whole_sha256=o.digest(raw),chunks=chunks)
        if edit and k=='q3_cache':
            edit(m)
        manifests[k]=encode(m)
        path='chunks/'+k+'.manifest.json'
        rec[k]=dict(manifest=path,manifest_sha256=add(path,manifests[k]),whole_sha256=m['whole_sha256'])
    tr=memoryview(files['trajectory'])
    base=10+int.from_bytes(tr[8:10],'little')
    rows=[o.digest(tr[k:k+76800]) for k in range(base,len(tr),76800)]
    if fault=='ticks':
        rows[-1]='a'*64
    ticks=b''.join(('%d %s\n'%(9999+i,h)).encode() for i,h in enumerate(rows))
    add('tick_row_sha256.txt',ticks)
    small={e['path']:e['sha256'] for e in entries if '/' not in e['path']}
    info=dict(boundaries=14002,steps=14001,last_boundary=14001,trajectory_rows=4003,
              row_sha256_list_sha256=o.digest('\n'.join(rows).encode()))
    if fault=='list':
        info['row_sha256_list_sha256']='3'*64
    common=dict(kind='capture',onset=onset,pin_sha256=pin,contract_sha256=o.CONTRACT,records=rec)
    run=encode(dict(common,info=info,small_files=small,code=o.CODE,npz_sha256=o.NPZ,dr=.05,dt=.025,T=350.025,n_steps=14001,
               rmax=120,gate=dict(**{'pass':True},verdicts=dict(runtime_equal=True,same_container=True,
                   same_code=True,threads_ok=True,numeric_ok=True))))
    add('run_record.json',run)
    sums=''.join(sorted([e['sha256']+'  '+e['path']+'\n' for e in entries],
                        key=lambda line:line[66:])).encode()
    if fault=='sums':
        sums=sums.replace(b'r.npy\n',b'x.npy\n')
    add('SHA256SUMS',sums)
    cm=encode(dict(common,schema='a0-completion-manifest/1',files=entries))
    stdout=encode(dict(command='verify-bundle',result='BUNDLE VERIFIED',files=len(entries),
               findings=[],contract_sha256=o.CONTRACT,completion_sha256=o.digest(cm),
               records={k:'READBACK VERIFIED' for k in rec}))+b'\n'
    return (dict(stdout=stdout,completion=cm,run=run,manifests=manifests,ticks=ticks,sums=sums),
            dict(verifier=o.CODE['readback_verify'],exit=0,completion=o.digest(cm),onset=onset,
                 contract=o.CONTRACT,runtime_pin=pin,stdout_sha256=o.digest(stdout)))


