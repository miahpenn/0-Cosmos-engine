"""Own one paused QEMU child and compare its loader and disk evidence."""
import ctypes
import errno
import fcntl
import hashlib
import json
import os
import resource
import signal
import socket
import stat
import subprocess
import tempfile
import time
from contextlib import ExitStack
from pathlib import Path
from guest_result import GuestEvents, MAX_SERIAL_BYTES, verify_guest_result
from no_guest import deny_kvm_run
from fw_read import loader_entries
from loader_check import check_loader
from paused_transport import KERNEL, INITRAMFS, QEMU, qemu_command, sealed_asset

def require(ok, msg):
    if not ok: raise RuntimeError(msg)

def compare(pid, ours, theirs):
    libc=ctypes.CDLL(None,use_errno=True)
    result=libc.syscall(312,os.getpid(),pid,0,ours,theirs)
    if result < 0: raise OSError(ctypes.get_errno(),'KCMP_FILE')
    return result == 0

def capability_control():
    with tempfile.TemporaryFile() as f, open('/proc/self/fd/'+str(f.fileno()),'rb') as reopened:
        dup=os.dup(f.fileno())
        try:
            require(compare(os.getpid(), f.fileno(),dup) and
                    not compare(os.getpid(), f.fileno(),reopened.fileno()),'KCMP controls')
        finally: os.close(dup)

def limit_guest_output():
    _, hard = resource.getrlimit(resource.RLIMIT_FSIZE)
    limit = MAX_SERIAL_BYTES if hard == resource.RLIM_INFINITY else min(hard, MAX_SERIAL_BYTES)
    resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))


def run_vm(mapper, assets, evidence, nonce, *, guest_boot=False):
    boot=time.monotonic()
    def timeout(*_): raise TimeoutError('QEMU exceeded 90s')
    old=signal.signal(signal.SIGALRM,timeout)
    signal.setitimer(signal.ITIMER_REAL,90)
    try:
        with ExitStack() as stack:
            kernel=stack.enter_context(sealed_asset(assets/'vmlinuz',KERNEL))
            initrd=stack.enter_context(sealed_asset(assets/'guest.cpio',INITRAMFS))
            exe=stack.enter_context(open('/usr/bin/qemu-system-x86_64','rb'))
            require(hashlib.file_digest(exe,'sha256').hexdigest()==QEMU,'QEMU pin')
            argv,fds=qemu_command(exe.fileno(),kernel,initrd,mapper,nonce)
            parent,child=socket.socketpair()
            stack.callback(parent.close); stack.callback(child.close)
            # A private connected FD, never a listening test or management endpoint.
            argv+=['-chardev',f'socket,id=pausedtest,fd={child.fileno()}', '-qtest','chardev:pausedtest','-qtest-log','none' if guest_boot else '/dev/null']
            if guest_boot:
                serial = stack.enter_context(tempfile.TemporaryFile())
                argv[argv.index('-serial') + 1] = f'file:/proc/self/fd/{serial.fileno()}'
                fds += (serial.fileno(),)
            stderr=stack.enter_context(open(evidence/'qemu.stderr','xb'))
            proc=None
            try:
                proc=subprocess.Popen(argv,pass_fds=fds+(child.fileno(),),stdin=subprocess.PIPE,
                    stdout=subprocess.PIPE,stderr=stderr,start_new_session=True,preexec_fn=limit_guest_output if guest_boot else deny_kvm_run)
                child.close()
                chan=stack.enter_context(parent.makefile('rwb'))
                def response():
                    line=proc.stdout.readline(256*1024)
                    require(line.endswith(b'\n'),'missing QMP response')
                    return json.loads(line)
                require('QMP' in response(),'QMP greeting')
                lifecycle=GuestEvents()
                transcript=[]
                allowed = {'qmp_capabilities', 'query-status', 'query-kvm', 'query-fdsets',
                           'query-block', 'query-named-block-nodes', 'quit'}
                if guest_boot:
                    allowed.add('cont')
                def query(name, args=None):
                    require(name in allowed, 'unapproved command')
                    msg={'execute':name}
                    if args is not None: msg['arguments']=args
                    proc.stdin.write(json.dumps(msg).encode()+b'\n');proc.stdin.flush()
                    while True:
                        r=response()
                        if 'event' in r:
                            lifecycle.observe(r, paused_quit=not guest_boot and name == 'quit')
                        else:
                            transcript.append([name,r])
                            require('return' in r,'QMP failure '+str(r));return r['return']
                query('qmp_capabilities')
                def paused():
                    s=query('query-status')
                    require(s['running'] is False and s['status']=='prelaunch','not prelaunch')
                paused()
                require(query('query-kvm')['enabled'] is True,'KVM inactive')
                expected_dev=os.fstat(mapper).st_rdev
                sets=query('query-fdsets')
                require(len(sets)==1 and sets[0]['fdset-id']==1 and len(sets[0]['fds'])==1,'fdset scope')
                registered=sets[0]['fds'][0]['fd']
                def descriptors():
                    found=[]
                    for p in Path(f'/proc/{proc.pid}/fd').iterdir():
                        try: s=p.stat()
                        except FileNotFoundError: continue
                        if stat.S_ISBLK(s.st_mode):
                            require(s.st_rdev==expected_dev,'unexpected block device')
                            fd=int(p.name)
                            info=Path(f'/proc/{proc.pid}/fdinfo/{fd}').read_text().splitlines()
                            flags=int(next(x.split()[1] for x in info if x.startswith('flags:')),8)
                            require(flags & os.O_ACCMODE==os.O_RDONLY and compare(proc.pid,mapper,fd),
                                    'block open description mismatch')
                            found.append(fd)
                    return sorted(found)
                before=descriptors()
                require(os.stat(f'/proc/{proc.pid}/exe')[:2] == os.fstat(exe.fileno())[:2], 'running QEMU executable differs')
                require(registered in before and len(before)==2,'backend descriptor is ambiguous')
                nodes={n['node-name']:n for n in query('query-named-block-nodes')}
                require(set(nodes)=={'verified','payload'} and nodes['verified']['drv']=='host_device'
                     and nodes['verified']['file']=='/dev/fdset/1' and nodes['payload']['drv']=='raw'
                     and all(n['ro'] for n in nodes.values()),'block graph mismatch')
                attached=[x['inserted'] for x in query('query-block') if 'inserted' in x]
                require(len(attached)==1 and attached[0]['node-name']=='payload','attached disk mismatch')
                # Registration lifetime may extend until the active duplicate closes. The
                # active descriptor is independently the sole non-registration block FD.
                backend=next(fd for fd in before if fd!=registered)
                line=argv[argv.index('-append')+1]
                k=(assets/'vmlinuz').read_bytes(); i=(assets/'guest.cpio').read_bytes()
                entries=loader_entries(chan,len(k),len(i),len(line)+1)
                check_loader(k,i,entries,line)
                for name in ('kernel','setup','initrd','cmdline'):
                    (evidence/('fw-'+name+'.bin')).write_bytes(entries[name])
                require(descriptors()==before,'block FD set changed')
                paused()
                guest = None
                if guest_boot:
                    # The firmware test transport is closed before enabling the guest CPU.
                    chan.close()
                    parent.close()
                    lifecycle.released = True
                    query('cont')
                    allowed.remove('cont')
                    for raw in iter(lambda: proc.stdout.readline(256 * 1024), b''):
                        require(raw.endswith(b'\n'), 'partial guest QMP event')
                        event = json.loads(raw)
                        require('event' in event, 'unexpected guest QMP response')
                        lifecycle.observe(event)
                    exit_code = proc.wait(timeout=5)
                    serial.seek(0)
                    data = serial.read(MAX_SERIAL_BYTES + 1)
                    (evidence / 'guest-serial.log').write_bytes(data)
                    guest = dict(result=verify_guest_result(data, nonce, lifecycle.shutdowns, exit_code),
                                 shutdowns=lifecycle.shutdowns, serial_sha256=hashlib.sha256(data).hexdigest())
                else:
                    query('quit')
                    require(proc.wait(timeout=5) == 0, 'unclean QEMU quit')
                return dict(registered_fd=registered,backend_fd=backend,mapper_rdev=expected_dev,
                    kcmp_file=0,kernel_sha256=KERNEL,initramfs_sha256=INITRAMFS,
                    firmware={n:hashlib.sha256(v).hexdigest() for n,v in entries.items() if isinstance(v,bytes)},
                    qmp_events=lifecycle.events,qmp_transcript=transcript,command_line=line,
                    firmware_addresses={n:v for n,v in entries.items() if type(v) is int},
                    held_block_fds=before,guest=guest,seccomp_kvm_run_denied=not guest_boot,exit_code=proc.returncode,elapsed=time.monotonic()-boot)
            finally:
                signal.setitimer(signal.ITIMER_REAL,0)
                if proc is None:
                    os.write(2,b'QUARANTINE: launch acknowledgement lost; retain backing\n')
                    os._exit(73)
                try:
                    if proc.poll() is None:
                        proc.kill()
                        proc.wait(timeout=10)
                except BaseException:
                    os.write(2,b'QUARANTINE: exit unknown; retain backing\n')
                    os._exit(73)
                proc.stdin.close();proc.stdout.close()
    finally:
        signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)
