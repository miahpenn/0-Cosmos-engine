"""P16 r6 PROPOSAL ONLY: deterministic inert dm-verity fixture, not a guest or Native test.

Do not execute before independent review and explicit adoption of this exact code.
No imports from the repository. No package installation. No VM creation.
"""
import errno
import fcntl
from fnmatch import fnmatchcase
import mmap
import stat
import struct
import hashlib
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile
import time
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


STORAGE_SECONDS = 480
REPORT_SECONDS = 30
CLEANUP_SECONDS = 240
COMMAND_SECONDS = 40
MAPPER_RELEASE_SECONDS = 55
MAPPER_COMMAND_SECONDS = 12
LOOP_RELEASE_SECONDS = 30
SETTLE_INTERVAL_SECONDS = 0.25


def time_left(deadline, now):
    remaining = deadline - now
    if remaining <= 0:
        raise TimeoutError("P16 phase deadline expired")
    return remaining


def phase_deadlines(storage_deadline, now):
    remaining = time_left(storage_deadline, now)
    require(remaining <= STORAGE_SECONDS, "storage deadline exceeds step allocation")
    evidence_deadline = storage_deadline - REPORT_SECONDS
    work_deadline = evidence_deadline - CLEANUP_SECONDS
    time_left(work_deadline, now)
    return work_deadline, evidence_deadline


def cmd(deadline, command_limit, *args):
    argv = list(map(str, args))
    print("COMMAND", repr(argv), flush=True)
    timeout = min(command_limit, time_left(deadline, time.monotonic()))
    result = subprocess.run(
        argv, check=False, capture_output=True, text=True, timeout=timeout,
        env={"PATH": "/usr/sbin:/usr/bin:/sbin:/bin", "LC_ALL": "C"},
    )
    print("RETURN", result.returncode, repr(result.stdout), repr(result.stderr), flush=True)
    require(result.returncode == 0, "command failed: " + repr(argv))
    time_left(deadline, time.monotonic())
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



# Linux loop_info64, fixed-width native-endian UAPI layout on x86_64.
LOOP_INFO = struct.Struct("=5Q4I64s64s32s2Q")
LOOP_GET_STATUS64 = 0x4C05
LOOP_CLR_FD = 0x4C01
BLKROGET = 0x125e
BLKGETSIZE64 = 0x80081272


def read_ioctl(fd, code, fmt):
    buf = bytearray(struct.calcsize(fmt))
    fcntl.ioctl(fd, code, buf, True)
    return struct.unpack(fmt, buf)[0]


def block_identity(fd):
    st = os.fstat(fd)
    require(stat.S_ISBLK(st.st_mode), "not a block device")
    return st.st_rdev


def file_identity(fd):
    st = os.fstat(fd)
    require(stat.S_ISREG(st.st_mode) and st.st_nlink == 1 and st.st_uid == 0,
            "not a private single-link root-owned file")
    return (st.st_dev, st.st_ino, st.st_size)


def check_loop(info, expected, number, size, ro):
    dev, inode, _rdev, offset, limit, num, _crypt, _keys, flags = info[:9]
    require((dev, inode) == expected[:2], "loop backing dev/inode mismatch")
    require((offset, limit, num) == (0, expected[2], number),
            "loop offset/size/number mismatch")
    require((flags & 1) == 1 and ro == 1 and size == expected[2],
            "loop readonly or capacity mismatch")


def loop_info(fd):
    buf = bytearray(LOOP_INFO.size)
    fcntl.ioctl(fd, LOOP_GET_STATUS64, buf, True)
    return LOOP_INFO.unpack(buf)


def verify_loop(rec):
    dev, fd, backing_fd, file_id, rdev, number = rec
    require(file_identity(backing_fd) == file_id, "backing fd identity changed")
    require(block_identity(fd) == rdev and os.stat(dev).st_rdev == rdev,
            "loop device identity changed")
    check_loop(loop_info(fd), file_id, number,
               read_ioctl(fd, BLKGETSIZE64, "=Q"), read_ioctl(fd, BLKROGET, "=i"))


def loop_unbound(rec):
    dev, _fd, _backing_fd, expected, rdev, number = rec
    try:
        probe = os.open(dev, os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC)
    except OSError as exc:
        if exc.errno in (errno.ENOENT, errno.ENXIO):
            return False
        raise
    try:
        require(block_identity(probe) == rdev, "loop cleanup device changed")
        try:
            info = loop_info(probe)
        except OSError as exc:
            if exc.errno == errno.ENXIO:
                return True
            raise
        check_loop(info, expected, number, read_ioctl(probe, BLKGETSIZE64, "=Q"),
                   read_ioctl(probe, BLKROGET, "=i"))
        return False
    finally:
        os.close(probe)


def wait_for_loop_release(rec, deadline):
    while True:
        time_left(deadline, time.monotonic())
        unbound = loop_unbound(rec)
        remaining = time_left(deadline, time.monotonic())
        if unbound:
            return
        time.sleep(min(SETTLE_INTERVAL_SECONDS, remaining))


def dm_inventory(command):
    # Failure to enumerate is not evidence of absence.
    output = command("/usr/sbin/dmsetup", "info", "-c", "--noheadings",
                     "--separator", "|", "-o", "name,uuid,major,minor")
    if output == "No devices found":
        return []
    rows = output.splitlines()
    result = []
    for line in rows:
        fields = tuple(x.strip() for x in line.split("|"))
        require(len(fields) == 4 and fields[0] and fields[2].isdigit()
                and fields[3].isdigit(), "unparseable mapper inventory")
        result.append((fields[0], fields[1], os.makedev(int(fields[2]), int(fields[3]))))
    return result


def verify_mapper(rec, command):
    name, uid, mapped, fd, rdev, expected = rec
    require(block_identity(fd) == rdev and os.stat(mapped).st_rdev == rdev,
            "mapper FD/path mismatch")
    require([r for r in dm_inventory(command) if r[0] == name or r[1] == uid or r[2] == rdev]
            == [(name, uid, rdev)], "mapper name/UUID/dev mismatch")
    table = command("/usr/sbin/dmsetup", "table", "--uuid", uid).split()
    require(table[:13] == expected and table[13:] in ([], ["0"]),
            "verity table mismatch")
    require(read_ioctl(fd, BLKROGET, "=i") == 1 and
            read_ioctl(fd, BLKGETSIZE64, "=Q") == N*B, "mapper readonly/capacity mismatch")


def mapper_status(rec, command):
    verify_mapper(rec, command)
    status = command("/usr/sbin/dmsetup", "status", "--uuid", rec[1]).split()
    require(status[:3] == ["0", str(N*B//512), "verity"] and len(status) >= 4,
            "unexpected mapper status")
    verify_mapper(rec, command)
    require(status[3] in ("V", "C"), "unknown mapper status")
    return status[3]


def direct_block(fd, index):
    # Anonymous mmap supplies a page-aligned destination; no buffered read-ahead.
    with mmap.mmap(-1, B) as buf:
        n = os.preadv(fd, [buf], index * B)
        require(n == B, "short direct block read")
        return bytes(buf)


def bad_arm(rec, good, read, status):
    fd = rec[3]
    require(status(rec) == "V", "bad arm already corrupted before unaffected read")
    require(read(fd, 128) == good[128*B:129*B], "unaffected block mismatch")
    require(status(rec) == "V", "bad arm already corrupted before bad read")
    try:
        read(fd, 0)
    except OSError as exc:
        require(exc.errno == errno.EIO, "unexpected bad read errno")
    else:
        raise RuntimeError("corrupt read returned successfully")
    require(status(rec) == "C", "missing V-to-C transition")
    print("PASS same mapper: unaffected exact, V, intended direct EIO, C", flush=True)


class Ownership:
    """Uncertain acquire or cleanup means quarantine, not speculative release."""
    def __init__(self):
        self.pending = None
        self.owned = []

    def begin(self, identity):
        require(self.pending is None, "previous acquisition uncertain")
        self.pending = identity
        print("ACQUIRE INTENT", repr(identity), flush=True)

    def adopt(self, kind, rec):
        require(self.pending is not None, "no acquisition intent")
        self.owned.append((kind, rec))
        self.pending = None

    def close(self, release):
        if self.pending is not None:
            return ["uncertain acquisition " + repr(self.pending)]
        while self.owned:
            kind, rec = self.owned[-1]
            try:
                release(kind, rec)
            except BaseException as exc:
                return ["uncertain cleanup " + repr((kind, rec, exc))]
            self.owned.pop()
        return []


LVM_RULE_SHA256 = "4107716d0cb0b46a62091a21e2f10443f4347d6a71935d2f2deaf75e81826ab9"
BCACHE_RULE = "69-bcache.rules"
BCACHE_RULE_SHA256 = "74a317af45465004b4f7d0abb313f85c3b3fc7bb67bae16a3c11b8718891fcd3"
PROBE_SKIP_PROPERTIES = (
    "DM_UDEV_DISABLE_DISK_RULES_FLAG=1",
    "DM_UDEV_DISABLE_OTHER_RULES_FLAG=1",
)


def effective_udev_rules():
    effective = {}
    for directory in ("/usr/lib/udev/rules.d", "/usr/local/lib/udev/rules.d",
                      "/run/udev/rules.d", "/etc/udev/rules.d"):
        effective.update({path.name: path for path in Path(directory).glob("*.rules")})
    return effective


def check_other_rule_writes(effective, basename, fixture_uuid):
    key = b"DM_UDEV_DISABLE_OTHER_RULES_FLAG"
    write = re.compile(rb"ENV\{" + key + rb"\}\s*(?:[+:\-]=|=(?!=))")
    imports = re.compile(rb'IMPORT\{(?:db|parent)\}\s*(?:==|!=|=)\s*"([^"]+)"')
    for name in sorted(effective):
        if not basename < name < BCACHE_RULE:
            continue
        path = effective[name]
        data = path.read_bytes()
        digest = sha(data)
        # Reviewed LVM bytes skip their OTHER assignments for this UUID.
        if (name == "56-lvm.rules" and digest == LVM_RULE_SHA256 and
                fixture_uuid.startswith("NV1K-P16-R4-")):
            continue
        logical_line = b""
        for number, raw in enumerate(data.splitlines(), 1):
            line = raw.strip()
            if line.startswith(b"#"):
                continue
            if not logical_line:
                start = number
            if line.endswith(b"\\"):
                logical_line += line[:-1]
                continue
            logical_line += line
            if write.search(logical_line) or any(
                    fnmatchcase(key, match) for match in imports.findall(logical_line)):
                print("UDEV OTHER RULE WRITE", str(path), digest, start,
                      repr(logical_line), flush=True)
                raise RuntimeError("unreviewed OTHER write before bcache")
            logical_line = b""


def check_bcache_rule(effective, probe):
    # The packaged rule takes line 6 -> 30 when OTHER is set, bypassing
    # both the probe-bcache and bcache-export-cached imports.
    path = effective.get(BCACHE_RULE)
    require(path is not None and probe.name < BCACHE_RULE, "missing or misordered bcache rule")
    digest = sha(path.read_bytes())
    print("UDEV BCACHE RULE", str(path), digest, flush=True)
    require(digest == BCACHE_RULE_SHA256, "unreviewed effective bcache rule")


def check_intervening_rules(effective, identity, probe, fixture_uuid):
    flag = b"DM_UDEV_DISABLE_DISK_RULES_FLAG"
    intervening = sorted(name for name in effective if identity.name < name < probe.name)
    blocked = False
    predecessors = []
    # Noble multipath-tools 0.9.4-5ubuntu8.2 skips from line 3 to 111
    # for the fixture UUID.
    reviewed_multipath = (
        "56-dm-mpath.rules",
        "56ca2bc19339291d06d19e86422967066b818ec19be776b721eb6e0fa109415e",
    )
    # The hosted layout adds sg3-utils and kpartx. The top-level dm disk
    # takes the SCSI rule's 5 -> 22 and 32 -> 115 jumps. The fixture
    # UUID takes the partition rule's 5 -> 39 jump.
    reviewed_hosted = [
        ("55-scsi-sg3_id.rules",
         "92e699f8c8240023cbe3b992c288e26af3e784db1777dc98ac0754329aa3475e"),
        reviewed_multipath,
        ("56-dm-parts.rules",
         "f10ec92c2556a8b99df202b167fdc3e7d0858b5507b5af93b7ae192326e50fcf"),
    ]
    for name in intervening:
        path = effective[name]
        data = path.read_bytes()
        digest = sha(data)
        # Noble lvm2 2.03.16-3ubuntu3 and -3ubuntu3.2. Line 18 jumps
        # to line 52 for this UUID, bypassing the assignment at line 48.
        known_lvm = (name == "56-lvm.rules" and
                     digest == LVM_RULE_SHA256)
        applicability = "unverified"
        if known_lvm:
            if identity.name != "55-dm.rules":
                applicability = "unexpected identity rule"
            elif not fixture_uuid.startswith("NV1K-P16-R4-"):
                applicability = "unexpected fixture UUID"
            elif predecessors not in ([], [reviewed_multipath], reviewed_hosted):
                applicability = "unreviewed preceding rules"
            else:
                applicability = "skipped by line 18 -> 52"
            print("UDEV LVM RULE ORDER", ascii([
                (str(effective[prior]), prior_digest)
                for prior, prior_digest in predecessors
            ]), "applicability", applicability, flush=True)
        predecessors.append((name, digest))
        for number, line in enumerate(data.splitlines(), 1):
            if line.lstrip().startswith(b"#") or flag not in line:
                continue
            print("UDEV FLAG RULE", ascii(str(path)), "sha256", digest,
                  "line", number, ascii(line), "fixture_uuid", ascii(fixture_uuid),
                  "applicability", applicability,
                  flush=True)
            if applicability != "skipped by line 18 -> 52":
                blocked = True
    require(not blocked, "intervening disk probe flag rule; see UDEV FLAG RULE records")


class TrialObservations:
    """Own one trace instance and one UUID-specific udev rule."""
    def __init__(self, token):
        self.token = token
        self.bad_uuid = "NV1K-P16-R4-" + token + "-bad"
        self.trace = Path("/sys/kernel/tracing/instances") / ("p16-" + token)
        self.trace_owned = False
        self.rule = None
        self.rule_bytes = None
        self.rule_identity = None
        self.online = None
        self.active = False
        self.good = None

    @staticmethod
    def config(path, text):
        path.write_text(text + "\n", encoding="ascii")

    def mark(self, event):
        if self.active:
            self.config(self.trace / "trace_marker", f"P16 {self.token} {event}")

    def start(self, command):
        # udev uses lexical order and higher-priority directories override
        # the same basename. Support only a known identity / probe layout.
        effective = effective_udev_rules()
        layouts = [("55-dm.rules", "60-persistent-storage-dm.rules", "56"),
                   ("10-dm.rules", "13-dm-disk.rules", "12")]
        found = [(effective[i], effective[p], n) for i, p, n in layouts
                 if i in effective and p in effective]
        require(len(found) == 1, "unknown device-mapper udev rule layout")
        identity, probe, prefix = found[0]
        identity_bytes, probe_bytes = identity.read_bytes(), probe.read_bytes()
        rule_guard(identity_bytes, probe_bytes)
        check_intervening_rules(effective, identity, probe, self.bad_uuid)
        print("UDEV RULE SOURCES", identity, sha(identity_bytes), probe, sha(probe_bytes), flush=True)
        self.online = cpu_set(Path("/sys/devices/system/cpu/online").read_text(encoding="ascii"))

        self.trace.mkdir()
        self.trace_owned = True
        self.config(self.trace / "tracing_on", "0")
        self.config(self.trace / "trace_clock", "mono")
        require("[mono]" in (self.trace / "trace_clock").read_text(), "trace clock mismatch")
        self.config(self.trace / "buffer_size_kb", "128")
        majors = re.findall(r"(?m)^\s*(\d+)\s+device-mapper\s*$", Path("/proc/devices").read_text())
        require(len(majors) == 1, "device-mapper major unavailable")
        lower = int(majors[0]) << 20
        event = self.trace / "events/block/block_bio_queue"
        fmt = (event / "format").read_text(encoding="ascii")
        require(all(field in fmt for field in ("dev;", "sector;", "nr_sector;", "rwbs[")),
                "unexpected block trace format")
        print("BLOCK TRACE FORMAT", repr(fmt), flush=True)
        self.config(event / "filter", f"dev >= {lower} && dev < {lower + (1 << 20)}")
        self.config(event / "enable", "1")
        self.config(self.trace / "tracing_on", "1")
        self.active = True
        self.mark("trace-ready")

        self.publish_rule(command, Path("/run/udev/rules.d"), prefix, probe)

    def publish_rule(self, command, directory, prefix, probe):
        try:
            directory.mkdir()
        except FileExistsError:
            require(directory.is_dir() and not directory.is_symlink(), "invalid udev rule directory")
        rule = directory / (prefix + "-nv1k-p16-" + self.token + ".rules")
        data = (f'SUBSYSTEM=="block", KERNEL=="dm-*", ENV{{DM_UUID}}=="{self.bad_uuid}", '
                'ENV{DM_UDEV_DISABLE_DISK_RULES_FLAG}="1", '
                'ENV{DM_UDEV_DISABLE_OTHER_RULES_FLAG}="1"\n').encode("ascii")
        with tempfile.TemporaryDirectory(prefix=".nv1k-p16-", dir=directory) as work:
            staged = Path(work) / rule.name
            with staged.open("xb") as stream:
                identity = file_identity(stream.fileno())[:2]
                stream.write(data)
            command("/usr/bin/udevadm", "verify", staged)
            require(staged.read_bytes() == data, "staged udev rule readback mismatch")
            effective = effective_udev_rules()
            require(rule.name not in effective, "fixture udev rule basename already exists")
            check_bcache_rule(effective, probe)
            check_other_rule_writes(effective, rule.name, self.bad_uuid)
            # Hard-link the complete, verified inode without replacing a live rule.
            os.link(staged, rule, follow_symlinks=False)
            self.rule, self.rule_bytes, self.rule_identity = rule, data, identity
        require(rule.read_bytes() == data, "published udev rule readback mismatch")
        command("/usr/bin/udevadm", "control", "--reload")
        print("UDEV FIXTURE RULE", self.bad_uuid, rule.name, sha(data), flush=True)

    def mapper(self, rec, command):
        name, uid, _, _, rdev, _ = rec
        self.mark(f"mapper {uid} {os.major(rdev)},{os.minor(rdev)}")
        if uid == self.bad_uuid:
            info = command("/usr/bin/udevadm", "info", "--query=property",
                           "--path=/sys/dev/block/" + f"{os.major(rdev)}:{os.minor(rdev)}")
            props = info.splitlines()
            for expected in ("DM_UUID=" + uid, *PROBE_SKIP_PROPERTIES):
                key = expected.partition("=")[0] + "="
                require([value for value in props if value.startswith(key)] == [expected],
                        "bad mapper missing exact udev property " + expected)
            print("P16 UDEV PROBE SKIP", f"DM_UUID={uid}", *PROBE_SKIP_PROPERTIES, flush=True)

    def stop(self, command, mapper_clear):
        errors = []
        try:
            if self.rule is not None:
                require(mapper_clear, "leaving scoped rule in place; mapper ownership or removal uncertain")
                st = self.rule.lstat()
                require(stat.S_ISREG(st.st_mode) and st.st_uid == 0 and st.st_nlink == 1 and
                        (st.st_dev, st.st_ino) == self.rule_identity and
                        self.rule.read_bytes() == self.rule_bytes,
                        "udev rule ownership changed")
                self.rule.unlink()
                command("/usr/bin/udevadm", "control", "--reload")
                require(not os.path.lexists(self.rule), "udev rule removal unconfirmed")
                print("P16 UDEV RULE REMOVED", self.bad_uuid, sha(self.rule_bytes), flush=True)
        except BaseException as exc:
            errors.append("udev rule cleanup " + repr(exc))
        if self.trace_owned:
            try:
                if self.active:
                    self.mark("trace-end")
                    self.config(self.trace / "tracing_on", "0")
                    self.active = False
                    stats = {p.parent.name: p.read_text(encoding="ascii")
                             for p in (self.trace / "per_cpu").glob("cpu*/stats")}
                    with (self.trace / "trace").open(encoding="ascii") as f:
                        evidence = f.read(700_001)
                    require(len(evidence) <= 700_000, "trace evidence too large")
                    print("P16 BLOCK TRACE", repr(evidence), flush=True)
                    after = cpu_set(Path("/sys/devices/system/cpu/online").read_text(encoding="ascii"))
                    print("P16 TRACE COVERAGE", repr(sorted(self.online)), repr(sorted(after)), flush=True)
                    print("P16 TRACE STATS", repr(stats), flush=True)
                    require(self.online == after and {f"cpu{i}" for i in after} <= set(stats) and all(re.search(r"(?m)^overrun:\s*0\s*$", s) and
                                          re.search(r"(?m)^commit overrun:\s*0\s*$", s) and
                                          re.search(r"(?m)^dropped events:\s*0\s*$", s)
                                          for s in stats.values()), "trace has drops or unavailable counters")
                    if self.good is not None:
                        maj, minor = os.major(self.good), os.minor(self.good)
                        require(good_control(evidence, self.token, os.getpid(), maj, minor),
                                "trace did not capture the fixture's good mapper read")
                        print("P16 TRACE GOOD READ VERIFIED", os.getpid(), maj, minor, flush=True)
            except BaseException as exc:
                errors.append("trace evidence " + repr(exc))
            try:
                self.trace.rmdir()
            except BaseException as exc:
                errors.append("trace instance cleanup " + repr(exc))
        return errors


def rule_guard(identity, probe):
    def lines(data):
        return [line.split(b"#", 1)[0].strip() for line in data.splitlines()
                if line.split(b"#", 1)[0].strip()]
    identities = lines(identity)
    require(any(re.search(rb'ENV\{DM_UUID\}="[?$]|IMPORT\{db\}="DM_UUID"|IMPORT\{program\}="[^"]*dmsetup info[^"]*uuid', l)
                for l in identities), "installed identity rule has no recognized UUID source")
    rules = lines(probe)
    guards = [(i, re.fullmatch(rb'ENV\{DM_UDEV_DISABLE_DISK_RULES_FLAG\}(?:=="1"|!=""),\s*GOTO="(dm_end|persistent_storage_dm_end)"', l))
              for i, l in enumerate(rules)]
    guards = [(i, m) for i, m in guards if m]
    probes = [i for i, l in enumerate(rules)
              if re.search(rb'IMPORT\{(?:builtin|program)\}="(?:[^"]*/)?blkid(?:\s|")', l)]
    require(len(guards) == 1 and probes, "installed rule has no recognized guarded blkid probe")
    i, m = guards[0]
    target = b'LABEL="' + m[1] + b'"'
    require(rules.count(target) == 1 and i < min(probes) <= max(probes) < rules.index(target),
            "installed disk skip does not jump over every blkid probe")


def cpu_set(text):
    result = set()
    for part in text.strip().split(","):
        m = re.fullmatch(r"([0-9]+)(?:-([0-9]+))?", part)
        require(m, "malformed online CPU set")
        lo, hi = int(m[1]), int(m[2] or m[1])
        require(0 <= lo <= hi < 65536, "invalid online CPU range")
        values = set(range(lo, hi + 1))
        require(not result & values, "duplicate online CPU")
        result.update(values)
    return result


def good_control(trace, token, pid, major, minor):
    begin = f"P16 {token} good-read-start"
    end = f"P16 {token} good-read-end"
    lines = trace.splitlines()
    starts = [i for i, line in enumerate(lines) if line.endswith(begin)]
    ends = [i for i, line in enumerate(lines) if line.endswith(end)]
    if len(starts) != 1 or len(ends) != 1 or starts[0] >= ends[0]:
        return False
    for line in lines[starts[0]+1:ends[0]]:
        if (re.search(rf"-{pid}\s+\[\d+\]", line) and
                re.search(rf"\bblock_bio_queue:\s+{major},{minor}\s+R\S*\s+.*?\b0 \+ 8\b", line)):
            return True
    return False


def run(storage_deadline):
    deadline, evidence_deadline = phase_deadlines(storage_deadline, time.monotonic())

    def check_time():
        time_left(deadline, time.monotonic())

    def command(*args):
        return cmd(deadline, COMMAND_SECONDS, *args)

    def read(fd, index):
        check_time()
        data = direct_block(fd, index)
        check_time()
        return data

    require(os.geteuid() == 0, "requires separately authorized runner-local root")
    require(os.uname().machine == "x86_64" and LOOP_INFO.size == 232, "loop ABI mismatch")
    for feature in ("avx2", "avx512f", "avx512cd"):
        flags = [set(line.split(":", 1)[1].split())
                 for line in Path("/proc/cpuinfo").read_text().splitlines()
                 if line.split(":", 1)[0].strip() == "flags"]
        require(flags and all(feature in f for f in flags), "CPU gate: " + feature)
    good, bad, tree = fixture()
    check_time()
    token = uuid.uuid4().hex
    root = Path(tempfile.mkdtemp(prefix="nv1k-p16-r4-" + token + "-", dir="/tmp"))
    print("FIXTURE ROOT", root, "EXPECTED ROOT HASH", ROOT, flush=True)
    own = Ownership()
    held = []
    loop_numbers = set()
    primary = None
    cleanup_errors = []
    observations = TrialObservations(token)
    try:
        observations.start(command)
        gp, bp, hp, rh = [root / n for n in ("good.raw", "bad.raw", "tree.raw", "root.txt")]
        write_new(gp, good)
        write_new(bp, bad)
        write_new(hp, bytes(len(tree)))
        command("/usr/sbin/veritysetup", "format", *OPTIONS,
            "--root-hash-file=" + str(rh), gp, hp)
        require(rh.read_text().strip() == ROOT, "formatter root differs")
        require(hp.read_bytes() == tree, "formatter tree differs")
        command("/usr/sbin/veritysetup", "verify", *OPTIONS, gp, hp, ROOT)
        print("PASS userspace format/verify", flush=True)

        def attach(path):
            check_time()
            backing_fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC)
            held.append(backing_fd)
            file_id = file_identity(backing_fd)
            require(not command("/usr/sbin/losetup", "--associated", path),
                    "preexisting loop for new backing")
            check_time()
            own.begin(("loop", str(path), file_id))
            # No --nooverlap (which may reuse an existing association).
            dev = command("/usr/sbin/losetup", "--find", "--show", "--read-only",
                      "--offset", "0", "--sizelimit", str(file_id[2]), path)
            require(dev.startswith("/dev/loop") and dev[9:].isdigit(), "unexpected loop path")
            number = int(dev[9:])
            require(number not in loop_numbers, "loop number reused")
            fd = os.open(dev, os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC)
            held.append(fd)
            rec = (dev, fd, backing_fd, file_id, block_identity(fd), number)
            verify_loop(rec)
            require((os.stat(path).st_dev, os.stat(path).st_ino) == file_id[:2],
                    "backing path changed")
            loop_numbers.add(number)
            own.adopt("loop", rec)
            print("OWNED LOOP", dev, file_id, number, flush=True)
            return rec

        hrec = attach(hp)
        for label, path in (("good", gp), ("bad", bp)):
            drec = attach(path)
            verify_loop(drec)
            verify_loop(hrec)
            name = "nv1k-p16-r4-" + token + "-" + label
            uid = "NV1K-P16-R4-" + token + "-" + label
            mapped = Path("/dev/mapper") / name
            require(not os.path.lexists(mapped) and not any(
                r[0] == name or r[1] == uid for r in dm_inventory(command)), "existing map identity")
            expected = ["0", str(N*B//512), "verity", "1", devno(drec[0]), devno(hrec[0]),
                        str(B), str(B), str(N), "0", "sha256", ROOT, SALT.hex()]
            check_time()
            own.begin(("mapper", str(mapped), uid, tuple(expected)))
            # Explicit UUID and read-ahead=none; do not rely on an inferred UUID.
            observations.mark(f"activate {uid}")
            command("/usr/sbin/dmsetup", "create", name, "--uuid", uid, "--readonly",
                "--readahead", "none", "--table", " ".join(expected))
            fd = os.open(mapped, os.O_RDONLY | os.O_CLOEXEC | os.O_DIRECT)
            held.append(fd)
            rec = (name, uid, mapped, fd, block_identity(fd), expected)
            verify_mapper(rec, command)
            own.adopt("mapper", rec)
            observations.mapper(rec, command)
            if label == "good":
                require(mapper_status(rec, command) == "V", "good pre-status")
                observations.good = rec[4]
                observations.mark("good-read-start")
                data = b"".join(read(fd, i) for i in range(N))
                observations.mark("good-read-end")
                require(data == good and mapper_status(rec, command) == "V", "good read or status")
                print("PASS good mapped data", sha(data), flush=True)
            else:
                def marked_status(mapper):
                    status = mapper_status(mapper, command)
                    observations.mark("bad-status " + status)
                    return status

                def marked_read(descriptor, index):
                    observations.mark(f"bad-read-start {index}")
                    try:
                        return read(descriptor, index)
                    except OSError as exc:
                        observations.mark(f"bad-read-errno {index} {exc.errno}")
                        raise
                    finally:
                        observations.mark(f"bad-read-end {index}")

                bad_arm(rec, good, marked_read, marked_status)
        require(sha(gp.read_bytes()) == GOOD and sha(bp.read_bytes()) == BAD
                and sha(hp.read_bytes()) == TREE, "backing bytes changed")
        check_time()
    except BaseException as exc:
        primary = exc
        print("PRIMARY FAILURE", repr(exc), flush=True)
    finally:
        cleanup_end = min(time.monotonic() + CLEANUP_SECONDS, evidence_deadline)
        deadline = cleanup_end

        def close_held(fd):
            require(fd in held, "fd not owned")
            held.remove(fd)
            os.close(fd)

        def release(kind, rec):
            limit = MAPPER_RELEASE_SECONDS if kind == "mapper" else LOOP_RELEASE_SECONDS
            release_end = min(cleanup_end, time.monotonic() + limit)
            time_left(release_end, time.monotonic())

            def cleanup_command(*args):
                return cmd(release_end, MAPPER_COMMAND_SECONDS, *args)

            if kind == "mapper":
                verify_mapper(rec, cleanup_command)
                name, uid, mapped, fd, rdev, _ = rec
                close_held(fd)
                # UUID selector prevents a name-only cleanup. No force/deferred/retry.
                cleanup_command("/usr/sbin/dmsetup", "remove", "--uuid", uid)
                require(not os.path.lexists(mapped) and not any(
                    r[0] == name or r[1] == uid or r[2] == rdev
                    for r in dm_inventory(cleanup_command)), "mapper removal not confirmed")
            else:
                verify_loop(rec)
                _, fd, backing_fd, _, _, _ = rec
                # Clear the verified open loop device, not a reopened path.
                time_left(release_end, time.monotonic())
                fcntl.ioctl(fd, LOOP_CLR_FD, 0)
                close_held(fd)
                wait_for_loop_release(rec, release_end)
                close_held(backing_fd)
            time_left(release_end, time.monotonic())
            print("CONFIRMED RELEASE", kind, rec[0], flush=True)

        cleanup_errors.extend(own.close(release))
        # Unknown acquisitions block all dependency cleanup. Closing known local
        # descriptors is not a claim of removing kernel resources.
        for fd in held[:]:
            try:
                close_held(fd)
            except BaseException as exc:
                cleanup_errors.append("fd close " + repr(exc))
        cleanup_errors.extend(observations.stop(
            lambda *args: cmd(cleanup_end, MAPPER_COMMAND_SECONDS, *args),
            own.pending is None and not any(kind == "mapper" for kind, _ in own.owned)))
        if not cleanup_errors:
            try:
                check_time()
            except TimeoutError as exc:
                cleanup_errors.append("cleanup time unconfirmed " + repr(exc))
        if cleanup_errors:
            print("QUARANTINE ENTIRE DISPOSABLE RUNNER; no redispatch",
                  str(root), "pending", repr(own.pending), "retained", repr(own.owned),
                  flush=True)
        print("TERMINAL", "complete" if primary is None and not cleanup_errors else "blocked",
              "primary", repr(primary), "cleanup_errors", cleanup_errors,
              "scratch_retained", str(root), "runner_disposal_required",
              "scientific_admission=false R01-R12=OPEN no guest", flush=True)
    if primary is not None:
        raise primary
    require(not cleanup_errors, "cleanup failed")


if __name__ == "__main__":
    require(len(sys.argv) == 4 and
            sys.argv[1:3] == ["--authorized-inert-storage-only", "--storage-deadline-monotonic-ns"],
            "proposal: require explicit storage mode and launcher deadline")
    raw_deadline = sys.argv[3]
    require(0 < len(raw_deadline) <= 20 and raw_deadline.isascii()
            and raw_deadline.isdecimal() and raw_deadline[0] != "0",
            "invalid absolute launcher deadline")
    run(int(raw_deadline) / 1_000_000_000)
