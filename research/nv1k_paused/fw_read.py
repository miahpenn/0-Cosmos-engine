"""Read only the fixed Linux boot loader entries in a disposable paused Q35 VM."""
import base64
import struct

def loader_entries(channel, kernel_length, initrd_length, cmdline_length):
    # DMA descriptor and transfer buffer occupy reserved test scratch in guest RAM.
    desc, buf = 0x2000000, 0x2100000
    def request(s):
        channel.write(s.encode('ascii')+b'\n')
        channel.flush()
        line = channel.readline(500000)
        if not line.endswith(b'\n') or not (line == b'OK\n' or line.startswith(b'OK ')):
            raise ValueError('incomplete firmware readback')
        return line[2:].strip()
    def read_entry(selector, size):
        result = bytearray()
        while len(result)<size:
            length = min(size-len(result),262144)
            flags = 2 if result else (selector << 16) | 10
            dma = struct.pack('>IIQ', flags, length, buf)
            request(f'b64write {desc} 16 '+base64.b64encode(dma).decode('ascii'))
            request('outl 0x514 0')
            request(f'outl 0x518 {int.from_bytes(desc.to_bytes(4,"big"),"little")}')
            status=base64.b64decode(request(f'b64read {desc} 4'),validate=True)
            if status != bytes(4): raise ValueError('firmware DMA did not complete')
            chunk=base64.b64decode(request(f'b64read {buf} {length}'),validate=True)
            if len(chunk)!=length: raise ValueError('short firmware payload')
            result.extend(chunk)
        return bytes(result)
    entries = {}
    for name, size_key, data_key, expected in (
        ('setup',0x17,0x18,20480),('kernel',8,0x11,kernel_length-20480),
        ('initrd',0xb,0x12,initrd_length),('cmdline',0x14,0x15,cmdline_length)):
        size=int.from_bytes(read_entry(size_key,4),'little')
        if size != expected: raise ValueError('unexpected firmware entry size: '+name)
        entries[name]=read_entry(data_key,size)
    for name,selector in [('cmdline_addr',0x13),('initrd_addr',0xa)]:
        entries[name]=int.from_bytes(read_entry(selector,4),'little')
    return entries
