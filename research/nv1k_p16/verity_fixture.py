"""P16 PROPOSAL ONLY: deterministic inert dm-verity fixture, not a guest or Native test.

Do not execute before independent review and explicit adoption of this exact code.
No imports from the repository. No package installation. No VM creation.
"""
import errno
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import uuid

B = 4096
N = 256
SALT = bytes(range(32))
ROOT = "160c3562e929e391bfa278869d46d740594c81f6e6e06a826e1c7ac043f6a59d"
GOOD = "3064068284d6f2bfb4711dc2f6209652a7dfceed01ca7732e633c50aea6b57e2"
BAD = "7327184c208c0d5c015aa510aaef21f36e88e64827d6f652cf06fcdd14ca9d83"
TREE = "f08eb4d71a06880d0aa01ec700c215d18f2babcddd35cf499843f99f4d27f16a"
OPTIONS = ["--no-superblock", "--format=1", "--hash=sha256",
           "--data-block-size=4096", "--hash-block-size=4096",
           "--data-blocks=256", "--salt=" + SALT.hex()]


def require(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fixture():
    blocks = [bytes([i]) * B for i in range(N)]
    good = b"".join(blocks)
    bad = bytes([good[0] ^ 1]) + good[1:]
    def digest(data):
        return hashlib.sha256(SALT + data).digest()
    leaves = [b"".join(digest(b) for b in blocks[i:i+128])
              for i in (0, 128)]
    top = b"".join(digest(leaf) for leaf in leaves).ljust(B, b"\0")
    tree = top + b"".join(leaves)
    require(sha(good) == GOOD and sha(bad) == BAD, "fixture data hash mismatch")
    require(digest(top).hex() == ROOT and sha(tree) == TREE, "independent tree mismatch")
    require(len(tree) == 3 * B, "tree size mismatch")
    return good, bad, tree


def cmd(*args):
    argv = list(map(str, args))
    print("COMMAND", repr(argv), flush=True)
    result = subprocess.run(argv, check=False, capture_output=True,
                            text=True, timeout=40, env={
                                "PATH": "/usr/sbin:/usr/bin:/sbin:/bin",
                                "LC_ALL": "C",
                            })
    print("RETURN", result.returncode, repr(result.stdout), repr(result.stderr), flush=True)
    require(result.returncode == 0, "command failed: " + repr(argv))
    return result.stdout.strip()


def write_new(path, data):
    with path.open("xb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    require(path.read_bytes() == data, "fixture write mismatch")


def devno(path):
    d = os.stat(path).st_rdev
    return f"{os.major(d)}:{os.minor(d)}"


def run():
    require(os.geteuid() == 0, "requires separately authorized runner-local root")
    for feature in ("avx2", "avx512f", "avx512cd"):
        flags = [set(line.split(":", 1)[1].split())
                 for line in Path("/proc/cpuinfo").read_text().splitlines()
                 if line.split(":", 1)[0].strip() == "flags"]
        require(flags and all(feature in f for f in flags), "CPU gate: " + feature)
    require(all(Path(p).exists() for p in ("/dev/mapper/control", "/dev/kvm")),
            "device gate")
    good, bad, tree = fixture()
    token = uuid.uuid4().hex
    root = Path(tempfile.mkdtemp(prefix="nv1k-p16-" + token + "-", dir="/tmp"))
    print("FIXTURE ROOT", root, "EXPECTED ROOT HASH", ROOT, flush=True)
    cleanup = []
    primary = None
    cleanup_errors = []
    try:
        gp, bp, hp, rh = [root / n for n in ("good.raw", "bad.raw", "tree.raw", "root.txt")]
        write_new(gp, good)
        write_new(bp, bad)
        write_new(hp, bytes(len(tree)))
        cmd("/usr/sbin/veritysetup", "format", *OPTIONS,
            "--root-hash-file=" + str(rh), gp, hp)
        require(rh.read_text().strip() == ROOT, "formatter root differs from fixed root")
        require(hp.read_bytes() == tree, "formatter hash tree differs from independent tree")
        cmd("/usr/sbin/veritysetup", "verify", *OPTIONS, gp, hp, ROOT)
        print("PASS userspace format and verify against independent fixed root", flush=True)
        # Keep hash and each data device on distinct read-only loop mappings.
        def attach(path):
            dev = cmd("/usr/sbin/losetup", "--find", "--show", "--read-only", "--nooverlap", path)
            require(dev.startswith("/dev/loop") and dev[9:].isdigit(), "unexpected loop device")
            cleanup.append(("/usr/sbin/losetup", "--detach", dev))
            backing = cmd("/usr/sbin/losetup", "--list", "--noheadings", "--output", "BACK-FILE", dev)
            require(Path(backing).resolve() == path.resolve(), "loop backing mismatch")
            require(cmd("/usr/sbin/blockdev", "--getro", dev) == "1", "loop writable")
            return dev
        hashdev = attach(hp)
        for label, path in (("good", gp), ("bad", bp)):
            datadev = attach(path)
            name = "nv1k-p16-" + token + "-" + label
            mapped = Path("/dev/mapper") / name
            require(not os.path.lexists(mapped), "unexpected existing mapper name")
            # If activation fails or return is lost, stop; never retry this attempt.
            cmd("/usr/sbin/veritysetup", "open", *OPTIONS, datadev, name, hashdev, ROOT)
            cleanup.append(("/usr/sbin/veritysetup", "close", name))
            require(cmd("/usr/sbin/blockdev", "--getro", mapped) == "1", "verity map writable")
            table = cmd("/usr/sbin/dmsetup", "table", name).split()
            expected = ["0", str(N*B//512), "verity", "1", devno(datadev), devno(hashdev),
                        str(B), str(B), str(N), "0", "sha256", ROOT, SALT.hex()]
            require(table[:13] == expected and table[13:] in ([], ["0"]), "verity table mismatch")
            fd = os.open(mapped, os.O_RDONLY | os.O_CLOEXEC)
            try:
                if label == "good":
                    data = b"".join(os.pread(fd, B, i*B) for i in range(N))
                    require(data == good, "mapped bytes differ")
                    print("PASS good mapped data", sha(data), flush=True)
                else:
                    # This is only a pass if the actual read fails with EIO.
                    try:
                        received = os.pread(fd, B, 0)
                    except OSError as exc:
                        require(exc.errno == errno.EIO, "unexpected read errno")
                        print("PASS corrupt data refused by kernel: EIO", flush=True)
                    else:
                        raise RuntimeError("corrupt mapped read returned " + str(len(received)) + " bytes")
            finally:
                os.close(fd)
            status = cmd("/usr/sbin/dmsetup", "status", name).split()
            require(len(status) >= 4 and status[2:4] == ["verity", "V" if label == "good" else "C"],
                    "unexpected mapper integrity status")
        require(sha(gp.read_bytes()) == GOOD and sha(bp.read_bytes()) == BAD
                and sha(hp.read_bytes()) == TREE, "backing bytes changed")
    except BaseException as exc:
        primary = exc
        print("PRIMARY FAILURE", repr(exc), flush=True)
    finally:
        # Detach only known resources, in reverse order. Never clear a failed or
        # uncertain attempt based on cleanup success. Files retained until VM disposal.
        for argv in reversed(cleanup):
            try:
                cmd(*argv)
            except BaseException as exc:
                cleanup_errors.append(repr(exc))
                print("CLEANUP FAILURE", repr(exc), flush=True)
        print("TERMINAL", "complete" if primary is None and not cleanup_errors else "blocked",
              "primary", repr(primary), "cleanup_errors", cleanup_errors,
              "scientific_admission=false R01-R12=OPEN no guest", flush=True)
    if primary is not None:
        raise primary
    require(not cleanup_errors, "cleanup failed")


if __name__ == "__main__":
    require(sys.argv[1:] == ["--authorized-inert-storage-only"], "proposal: no execution by default")
    run()
