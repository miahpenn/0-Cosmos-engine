"""Compare typed x86 fw_cfg loader entries, with only the loader's expected setup edits."""
import hashlib
import struct
from pathlib import Path

KERNEL_SHA = '83c9ad01c3198d234cdf451e416bb10f969c369b04855be1b5bcf9133b0c13cd'
INITRD_SHA = 'c7e4c22916ee479b1163314b4c25d1e00c0db80649f131c1ead2c03668b188da'

def check_loader(kernel, initrd, entries, cmdline):
    def require(ok, why):
        if not ok:
            raise ValueError(why)
    require(hashlib.sha256(kernel).hexdigest() == KERNEL_SHA, 'kernel selection')
    require(hashlib.sha256(initrd).hexdigest() == INITRD_SHA, 'initramfs selection')
    cut = ((kernel[0x1f1] or 4) + 1) * 512
    setup = bytearray(kernel[:cut])
    require(cut == 20480 and setup[0x202:0x206] == b'HdrS', 'kernel header')
    require(entries['cmdline'] == cmdline.encode('ascii') + b'\0', 'command line')
    require(entries['cmdline_addr'] == 0x20000, 'command-line address')
    addr = entries['initrd_addr']
    require(addr % 4096 == 0 and addr >= 0x100000 + len(kernel)-cut
            and addr + len(initrd) <= 256 * 1024**2, 'initrd range')
    struct.pack_into('<I', setup, 0x228, entries['cmdline_addr'])
    setup[0x210] = 0xb0
    setup[0x211] |= 0x80
    struct.pack_into('<H', setup, 0x224, 0xfe00)
    struct.pack_into('<II', setup, 0x218, addr, len(initrd))
    require(entries['setup'] == setup, 'setup readback')
    require(entries['kernel'] == kernel[cut:], 'kernel payload readback')
    require(entries['initrd'] == initrd, 'initramfs readback')
