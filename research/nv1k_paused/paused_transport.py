"""Descriptor transport portion of the proposed guest launcher."""
import contextlib
import fcntl
import hashlib
import os
import re
import stat

KERNEL = '83c9ad01c3198d234cdf451e416bb10f969c369b04855be1b5bcf9133b0c13cd'
INITRAMFS = 'c7e4c22916ee479b1163314b4c25d1e00c0db80649f131c1ead2c03668b188da'
QEMU = '774bfda7b6e41beece5b3abff3568b08b268e0df126eb3b301c1d533a25f2510'
SEALS = fcntl.F_SEAL_WRITE | fcntl.F_SEAL_GROW | fcntl.F_SEAL_SHRINK | fcntl.F_SEAL_SEAL

@contextlib.contextmanager
def sealed_asset(path, expected):
    fd = os.memfd_create('guest-asset', os.MFD_CLOEXEC | os.MFD_ALLOW_SEALING)
    try:
        with open(path, 'rb') as source, os.fdopen(os.dup(fd), 'wb') as target:
            while chunk := source.read(1 << 20):
                target.write(chunk)
        fcntl.fcntl(fd, fcntl.F_ADD_SEALS, SEALS)
        with open(f'/proc/self/fd/{fd}', 'rb') as checked:
            if hashlib.file_digest(checked, 'sha256').hexdigest() != expected:
                raise ValueError('sealed asset digest mismatch')
        yield fd
    finally:
        os.close(fd)

def qemu_command(executable, kernel, initramfs, mapper, nonce):
    """Caller holds the verified mapper description through reap and rechecks its verity table."""
    if not re.fullmatch('[a-f0-9]{32}', nonce):
        raise ValueError('invalid nonce')
    if not stat.S_ISBLK(os.fstat(mapper).st_mode) or fcntl.fcntl(mapper, fcntl.F_GETFL) & os.O_ACCMODE != os.O_RDONLY:
        raise ValueError('expected a read-only block descriptor')
    return ([f'/proc/self/fd/{executable}', '-S', '-nodefaults', '-no-user-config', '-no-reboot',
             '-machine', 'q35,accel=kvm', '-cpu', 'host', '-m', '256M', '-smp', '1',
             '-display', 'none', '-monitor', 'none', '-serial', 'none', '-qmp', 'stdio', '-nic', 'none',
             '-kernel', f'/proc/self/fd/{kernel}', '-initrd', f'/proc/self/fd/{initramfs}',
             '-append', f'console=ttyS0 rdinit=/init panic=0 guest_nonce={nonce}',
             '-add-fd', f'fd={mapper},set=1',
             '-blockdev', 'driver=host_device,node-name=verified,filename=/dev/fdset/1,read-only=on,cache.direct=on',
             '-blockdev', 'driver=raw,node-name=payload,file=verified,read-only=on',
             '-device', 'virtio-blk-pci,drive=payload'], (executable, kernel, initramfs, mapper))
