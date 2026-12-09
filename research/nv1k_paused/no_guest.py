"""Install a child-only, inherited Linux seccomp filter that denies KVM_RUN."""
import ctypes
import errno
import os

class Comparison(ctypes.Structure):
    _fields_=[('arg',ctypes.c_uint),('op',ctypes.c_uint),('a',ctypes.c_uint64),('b',ctypes.c_uint64)]

def deny_kvm_run():
    lib=ctypes.CDLL('libseccomp.so.2')
    lib.seccomp_init.argtypes=[ctypes.c_uint32];lib.seccomp_init.restype=ctypes.c_void_p
    lib.seccomp_syscall_resolve_name.argtypes=[ctypes.c_char_p]
    lib.seccomp_rule_add_array.argtypes=[ctypes.c_void_p,ctypes.c_uint32,ctypes.c_int,ctypes.c_uint,ctypes.POINTER(Comparison)]
    lib.seccomp_load.argtypes=[ctypes.c_void_p];lib.seccomp_release.argtypes=[ctypes.c_void_p]
    ctx=lib.seccomp_init(0x7fff0000)
    if not ctx: raise OSError('seccomp_init')
    try:
        # ioctl's request is an unsigned int. Ignore upper argument bits.
        cmp=Comparison(1,7,0xffffffff,0xae80)
        nr=lib.seccomp_syscall_resolve_name(b'ioctl')
        if nr<0 or lib.seccomp_rule_add_array(ctx,0x00050000|errno.EPERM,nr,1,ctypes.byref(cmp))!=0 or lib.seccomp_load(ctx)!=0:
            raise OSError('KVM_RUN filter installation failed')
    finally:lib.seccomp_release(ctx)
