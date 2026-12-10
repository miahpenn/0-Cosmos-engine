import sys
from pathlib import Path
from loader_check import check_loader

if __name__ == "__main__":
    root = Path(sys.argv[1])
    k = (root/'vmlinuz').read_bytes()
    i = (root/'guest.cpio').read_bytes()
    setup = bytearray(k[:20480])
    for offset, value in [(0x210,b'\xb0'), (0x211,bytes([setup[0x211]|128])),
                          (0x224,b'\x00\xfe'), (0x228,b'\x00\x00\x02\x00'),
                          (0x218,(0xf000000).to_bytes(4,'little')+len(i).to_bytes(4,'little'))]:
        setup[offset:offset+len(value)] = value
    cmd='console=ttyS0'
    entries=dict(setup=setup,kernel=k[20480:],initrd=i,initrd_addr=0xf000000,cmdline_addr=0x20000,cmdline=cmd.encode()+b'\0')
    check_loader(k,i,entries,cmd)
    for name in ('setup','kernel','initrd','cmdline'):
        altered = bytearray(entries[name])
        altered[-1] ^= 1
        try: check_loader(k,i,entries|{name:altered},cmd)
        except ValueError:continue
        raise RuntimeError('accepted mutation in '+name)
    print('synthetic loader controls: matched complete payloads; rejected all four mutations')
