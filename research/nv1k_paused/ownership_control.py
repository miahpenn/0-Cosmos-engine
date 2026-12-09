"""Inject loss of the acknowledgement after creation of an inert child."""
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch
import subprocess
import session

def check(assets):
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        pid=os.fork()
        if pid==0:
            popen=subprocess.Popen
            def lost(*a,**kw):
                p=popen(['/bin/true'])
                (root/'created').write_text(str(p.pid))
                raise TimeoutError('lost process acknowledgement')
            try:
                with patch.object(session,'open',create=True,side_effect=lambda path,*a,**kw:
                    open(sys.executable if str(path)=='/usr/bin/qemu-system-x86_64' else path,*a,**kw)), \
                    patch.object(session,'QEMU',session.hashlib.sha256(Path(sys.executable).read_bytes()).hexdigest()), \
                    patch.object(session,'qemu_command',return_value=([],())),patch.object(session.subprocess,'Popen',lost):
                    session.run_vm(-1,assets,root,'f'*32)
            finally:
                (root/'released').touch()
                os._exit(1)
        _,st=os.waitpid(pid,0)
        assert os.waitstatus_to_exitcode(st)==73 and (root/'created').is_file() and not (root/'released').exists()
if __name__=='__main__':
    check(Path(sys.argv[1]));print('Lost acknowledgement after child creation quarantined; zero backing releases.')
