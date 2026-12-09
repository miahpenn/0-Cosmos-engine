"""Build deterministic uncompressed newc from the pinned static BusyBox and init."""
import hashlib
import sys
from pathlib import Path

def build(busybox, init):
    data = bytearray()
    entries = [(name, 0o40755, b'') for name in ('bin', 'dev', 'proc', 'sys')]
    entries += [('dev/console', 0o20600, b''), ('bin/busybox', 0o100755, busybox),
                ('init', 0o100755, init), ('TRAILER!!!', 0, b'')]
    for ino, (name, mode, body) in enumerate(entries, 1):
        encoded = name.encode() + b'\0'
        major, minor = (5, 1) if name == 'dev/console' else (0, 0)
        fields = (ino, mode, 0, 0, 1, 0, len(body), 0, 0, major, minor, len(encoded), 0)
        data.extend(b'070701' + ''.join(f'{x:08x}' for x in fields).encode() + encoded)
        data.extend(bytes(-len(data) % 4))
        data.extend(body)
        data.extend(bytes(-len(data) % 4))
    data.extend(bytes(-len(data) % 512))
    return data

if __name__ == '__main__':
    box, init, out = map(Path, sys.argv[1:])
    out.write_bytes(build(box.read_bytes(), init.read_bytes()))
    print(hashlib.sha256(out.read_bytes()).hexdigest())
