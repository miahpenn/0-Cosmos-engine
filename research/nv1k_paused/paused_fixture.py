"""Run the healthy P16 mapper through a CPU-paused preflight only."""
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import time
import uuid

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from session import capability_control, run_vm

path=HERE.parent/'nv1k_p16'/'verity_fixture_r6.py'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='fa92eedcc3de21342f5aa172cf2aec0c4f64677836c508ead53e4d5ee980d183'
spec=importlib.util.spec_from_file_location('p16',path)
p=importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)

def main(assets,evidence, *, guest_boot=False):
    receipt = evidence / ('guest-cleanup.json' if guest_boot else 'paused-cleanup.json')
    scope=json.loads((evidence/'opening.json').read_text())
    boot=Path('/proc/sys/kernel/random/boot_id').read_text().strip()
    p.require(scope['boot_id']==boot and scope['cpu_verdict']=='MATCH','scope mismatch')
    try:
        capability_control()
    except OSError as exc:
        receipt.write_text(json.dumps(dict(
            scope=scope['scope'],boot_id=boot,stage='descriptor-capability',
            errno=exc.errno,resources_acquired=[],qemu_started=False))+'\n')
        raise
    outer=time.monotonic()+400
    work=outer-240
    def command(*args):return p.cmd(work,15,*args)
    token=uuid.uuid4().hex
    root=Path(tempfile.mkdtemp(prefix='nv1k-paused-'+token+'-'))
    good,_,tree=p.fixture()
    gp,hp=root/'good.raw',root/'tree.raw'
    p.write_new(gp,good);p.write_new(hp,tree)
    command('/usr/sbin/veritysetup','verify',*p.OPTIONS,gp,hp,p.ROOT)
    owner=p.Ownership()
    releases=[]
    record={'scope':scope['scope'],'boot_id':boot,'token':token,'root':p.ROOT,'guest_cpu_execution_authorized':guest_boot}
    def attach(file):
        backing=os.open(file,os.O_RDONLY|os.O_NOFOLLOW)
        identity=p.file_identity(backing)
        p.require(not command('/usr/sbin/losetup','--associated',file),'existing loop')
        owner.begin(('loop',str(file),identity))
        dev=command('/usr/sbin/losetup','--find','--show','--read-only','--offset','0','--sizelimit',str(identity[2]),file)
        p.require(dev.startswith('/dev/loop') and dev[9:].isdigit(),'unexpected loop')
        fd=os.open(dev,os.O_RDONLY|os.O_NOFOLLOW)
        rec=(dev,fd,backing,identity,p.block_identity(fd),int(dev[9:]))
        p.verify_loop(rec);owner.adopt('loop',rec)
        return rec
    try:
        h=attach(hp); d=attach(gp)
        name='nv1k-paused-'+token
        uid='NV1K-PAUSED-'+token
        mapped=Path('/dev/mapper')/name
        table=['0','2048','verity','1',p.devno(d[0]),p.devno(h[0]),'4096','4096','256','0','sha256',p.ROOT,p.SALT.hex()]
        p.require(not os.path.lexists(mapped) and not any(r[0]==name or r[1]==uid for r in p.dm_inventory(command)),'existing map')
        owner.begin(('mapper',name,uid))
        command('/usr/sbin/dmsetup','create',name,'--uuid',uid,'--readonly','--readahead','none','--table',' '.join(table))
        fd=os.open(mapped,os.O_RDONLY|os.O_DIRECT)
        rec=(name,uid,mapped,fd,p.block_identity(fd),table)
        p.verify_mapper(rec,command);owner.adopt('mapper',rec)
        p.require(p.mapper_status(rec,command)=='V' and b''.join(p.direct_block(fd,n) for n in range(256))==good,'healthy mapper')
        p.require(time.monotonic()+240<=outer,'insufficient launch reserve')
        record['mapper_uuid']=uid
        record['qemu']=run_vm(fd,assets,evidence,token,guest_boot=guest_boot)
        p.require(p.mapper_status(rec,lambda *a:p.cmd(outer-140,10,*a))=='V','post-read status')
        record['post_status']='V'
    finally:
        deadline=min(outer,time.monotonic()+140)
        def release(kind,r):
            end=min(deadline,time.monotonic()+(55 if kind=='mapper' else 30))
            run=lambda *a:p.cmd(end,12,*a)
            if kind=='mapper':
                p.verify_mapper(r,run);os.close(r[3]);run('/usr/sbin/dmsetup','remove','--uuid',r[1])
                p.require(not os.path.lexists(r[2]) and not any(x[0]==r[0] or x[1]==r[1] or x[2]==r[4] for x in p.dm_inventory(run)),'map release')
            else:
                p.verify_loop(r);fcntl.ioctl(r[1],p.LOOP_CLR_FD,0);os.close(r[1])
                p.wait_for_loop_release(r,end);os.close(r[2])
            releases.append([kind,r[0]])
        failures=owner.close(release)
        if not failures:
            gp.unlink();hp.unlink();root.rmdir()
        record.update(releases=releases,cleanup_errors=failures,temporary_rule_created=False,
                      scratch_absent=not root.exists(),closing_boot=Path('/proc/sys/kernel/random/boot_id').read_text().strip())
        receipt.write_text(json.dumps(record,sort_keys=True)+'\n')
        p.require(not failures and time.monotonic()<deadline,'cleanup incomplete')
    p.require(record['closing_boot']==boot and [r[0] for r in releases]==['mapper','loop','loop'],'cleanup scope mismatch')

if __name__=='__main__':
    args = sys.argv[1:]
    if len(args) == 2:
        main(Path(args[0]), Path(args[1]))
    elif len(args) == 3 and args[2] == '--authorized-guest-boot':
        main(Path(args[0]), Path(args[1]), guest_boot=True)
    else:
        raise SystemExit('expected assets, evidence, and optional guest authorization')
