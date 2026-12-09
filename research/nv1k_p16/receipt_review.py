"""P16 storage receipt offline integration candidate. Never launches, signs, publishes or edits."""
from ast import literal_eval
from dataclasses import dataclass
from hashlib import sha1, sha256
import re

REPO = "miahpenn/0-Cosmos-engine"
REF = "refs/heads/main"
PATH = "research/nv1k_p16/verity_fixture_r6.py"
PIN = "af6668b60147f169201ba3829f67d3fa05db8c8cf805ae779bc2c95d43705159"
BLOB = "5093521c98f5f8a855b869230c84b2922e9dd40f"
ROOT_HASH = "160c3562e929e391bfa278869d46d740594c81f6e6e06a826e1c7ac043f6a59d"
GOOD = "3064068284d6f2bfb4711dc2f6209652a7dfceed01ca7732e633c50aea6b57e2"
NS = 1_000_000_000

class Rejected(ValueError):
    pass

def require(ok, reason):
    if not ok:
        raise Rejected(reason)

@dataclass(frozen=True)
class Scope:
    repo: str
    ref: str
    head: str
    run_id: str
    run_attempt: int
    pick: int
    provider_job_id: str
    boot_id: str

def check_scope(s):
    require(s.repo == REPO and s.ref == REF and
            re.fullmatch(r"[0-9a-f]{40}", s.head) and
            re.fullmatch(r"[1-9][0-9]*", s.run_id) and
            re.fullmatch(r"[1-9][0-9]*", s.provider_job_id) and
            re.fullmatch(r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}", s.boot_id) and
            type(s.run_attempt) is int and s.run_attempt == 1 and
            type(s.pick) is int and 1 <= s.pick <= 10, "scope")

@dataclass(frozen=True)
class Plan:
    scope: Scope
    step_entered_ns: int
    staging_checked_ns: int
    work_deadline_ns: int
    receipt_deadline_ns: int
    hard_deadline_ns: int

def build_plan(expected, observed, observed_path, staged_bytes, step_entered_ns, now_ns):
    """Compare separately held scope and selected staged bytes; no execution."""
    require(expected == observed, "attempt identity mismatch")
    require(type(expected) is Scope and type(observed) is Scope, "scope type")
    check_scope(expected)
    check_scope(observed)
    require(observed_path == PATH and type(staged_bytes) is bytes, "fixture path or bytes")
    require(sha256(staged_bytes).hexdigest() == PIN and
            sha1(f"blob {len(staged_bytes)}\0".encode("ascii") + staged_bytes).hexdigest() == BLOB,
            "fixture pin mismatch")
    require(type(step_entered_ns) is int and type(now_ns) is int and
            0 < step_entered_ns <= now_ns < step_entered_ns + 210 * NS, "no work budget")
    hard = step_entered_ns + 480 * NS
    return Plan(expected, step_entered_ns, now_ns, hard - 270 * NS, hard - 30 * NS, hard)

@dataclass(frozen=True)
class Capture:
    scope: Scope
    # Populated only by a future trusted local launcher, not by fixture stdout.
    invoked_ns: int
    waited_ns: int
    result_observed_ns: int
    argv_fixture_args: tuple[str, ...]
    exit_code: int | None
    stdout: bytes | None
    stderr: bytes | None

def read_complete(stdout):
    require(type(stdout) is bytes and 0 < len(stdout) <= 2_000_000 and
            stdout.endswith(b"\n"), "missing, partial or oversized stdout")
    try:
        s = stdout.decode("ascii")
    except UnicodeDecodeError as e:
        raise Rejected("malformed stdout") from e
    require(all(c == "\n" or " " <= c <= "~" for c in s), "control byte in stdout")
    lines = s.split("\n")[:-1]
    root = re.fullmatch(
        r"FIXTURE ROOT (/tmp/nv1k-p16-r4-([0-9a-f]{32})-[a-z0-9_]{8}) EXPECTED ROOT HASH " + ROOT_HASH,
        lines[0])
    require(root, "invalid fixture root record")
    scratch, token = root.groups()
    terminal = ("TERMINAL complete primary None cleanup_errors [] scratch_retained " +
                scratch + " runner_disposal_required scientific_admission=false R01-R12=OPEN no guest")
    require(lines[-1] == terminal, "missing complete terminal/scratch record")
    require(not any(line.startswith(("PRIMARY FAILURE", "QUARANTINE")) for line in lines),
            "failure event contradicts complete")
    labels = {"FIXTURE ROOT": 1, "TERMINAL": 1, "ACQUIRE INTENT": 5,
              "OWNED LOOP": 3, "CONFIRMED RELEASE": 5, "PASS": 3}
    for key, count in labels.items():
        require(sum(line.startswith(key + " ") for line in lines) == count, "event count: " + key)
    passes = ["PASS userspace format/verify", "PASS good mapped data " + GOOD,
              "PASS same mapper: unaffected exact, V, intended direct EIO, C"]
    require([line for line in lines if line.startswith("PASS ")] == passes, "read pass sequence")
    seen = []
    for j, line in enumerate(lines):
        if line.startswith("OWNED LOOP "):
            m = re.fullmatch(r"OWNED LOOP (/dev/loop([0-9]+)) \([0-9]+, [0-9]+, ([0-9]+)\) ([0-9]+)", line)
            require(m and m[2] == m[4], "invalid owned loop")
            seen.append((j, m[1], int(m[3])))
    require(len({device for _, device, _ in seen}) == 3 and
            [size for _, _, size in seen] == [12288, 1048576, 1048576], "loop roles invalid")
    map_good, map_bad = ("nv1k-p16-r4-" + token + "-" + arm for arm in ("good", "bad"))
    expected = [f"CONFIRMED RELEASE mapper {map_bad}", f"CONFIRMED RELEASE loop {seen[2][1]}",
                f"CONFIRMED RELEASE mapper {map_good}", f"CONFIRMED RELEASE loop {seen[1][1]}",
                f"CONFIRMED RELEASE loop {seen[0][1]}"]
    rel = [(j, line) for j, line in enumerate(lines) if line.startswith("CONFIRMED RELEASE ")]
    require([line for _, line in rel] == expected and rel[0][0] > lines.index(passes[-1]),
            "release order or identity")
    rule_setup = [line.split() for line in lines if line.startswith("UDEV FIXTURE RULE ")]
    rule_removed = [line.split() for line in lines if line.startswith("P16 UDEV RULE REMOVED ")]
    trace_verify = [line for line in lines if re.fullmatch(r"P16 TRACE GOOD READ VERIFIED [0-9]+ [0-9]+ [0-9]+", line)]
    bad_uuid = f"NV1K-P16-R4-{token}-bad"
    require(len(rule_setup) == len(rule_removed) == len(trace_verify) == 1 and
            len(rule_setup[0]) == len(rule_removed[0]) == 6 and
            rule_setup[0][3] == rule_removed[0][4] == bad_uuid and
            re.fullmatch(r"[0-9a-f]{64}", rule_setup[0][5]) and
            rule_removed[0][5] == rule_setup[0][5] and
            lines.index(" ".join(rule_removed[0])) > rel[-1][0] and
            lines.index(trace_verify[0]) > rel[-1][0], "missing rule or passive trace evidence")
    verify_observations(lines, token, trace_verify[0])
    intent = [(j, line) for j, line in enumerate(lines) if line.startswith("ACQUIRE INTENT ")]
    # Validate the exact role/name prefixes without treating untrusted table
    # strings inside the diagnostic payload as separate observations.
    prefixes = [
        f"ACQUIRE INTENT ('loop', '{scratch}/tree.raw', (",
        f"ACQUIRE INTENT ('loop', '{scratch}/good.raw', (",
        f"ACQUIRE INTENT ('mapper', '/dev/mapper/{map_good}', 'NV1K-P16-R4-{token}-good', (",
        f"ACQUIRE INTENT ('loop', '{scratch}/bad.raw', (",
        f"ACQUIRE INTENT ('mapper', '/dev/mapper/{map_bad}', 'NV1K-P16-R4-{token}-bad', (",
    ]
    require(all(line.startswith(prefix) for (_, line), prefix in zip(intent, prefixes)),
            "acquisition identity")
    require(lines.index(passes[0]) < intent[0][0] < seen[0][0] < intent[1][0] <
            seen[1][0] < intent[2][0] < lines.index(passes[1]) < intent[3][0] <
            seen[2][0] < intent[4][0] < lines.index(passes[2]), "acquire/read order")
    return scratch, token, expected

def verify_observations(lines, token, summary):
    def one(prefix):
        values = [line[len(prefix):] for line in lines if line.startswith(prefix)]
        require(len(values) == 1, "missing or duplicate " + prefix)
        return values[0]

    trace = literal_eval(one("P16 BLOCK TRACE "))
    stats = literal_eval(one("P16 TRACE STATS "))
    m = re.fullmatch(r"(\[[0-9, ]+\]) (\[[0-9, ]+\])", one("P16 TRACE COVERAGE "))
    require(m and literal_eval(m[1]) == literal_eval(m[2]), "trace online CPU set changed")
    cpus = literal_eval(m[1])
    require(cpus == sorted(set(cpus)) and {f"cpu{i}" for i in cpus} <= set(stats) and
            all(re.search(r"(?m)^overrun:\s*0\s*$", stat) and
                re.search(r"(?m)^commit overrun:\s*0\s*$", stat) and
                re.search(r"(?m)^dropped events:\s*0\s*$", stat)
                for stat in stats.values()), "trace lost events or CPU coverage")
    uid = f"NV1K-P16-R4-{token}"
    bcache = one("UDEV BCACHE RULE ").rsplit(" ", 1)
    require(len(bcache) == 2 and bcache[0].endswith("/69-bcache.rules") and
            bcache[1] == "74a317af45465004b4f7d0abb313f85c3b3fc7bb67bae16a3c11b8718891fcd3",
            "missing exact effective bcache rule evidence")
    require(one("P16 UDEV PROBE SKIP ") == (f"DM_UUID={uid}-bad DM_UDEV_DISABLE_DISK_RULES_FLAG=1 "
            "DM_UDEV_DISABLE_OTHER_RULES_FLAG=1"),
            "missing exact udev probe skip property")
    pid, maj, minor = summary.split()[-3:]
    rows = trace.splitlines()
    def marker(event, started=0):
        hits = [i for i in range(started, len(rows))
                if rows[i].endswith(f"tracing_mark_write: P16 {token} {event}")]
        require(hits, "missing trace marker: " + event)
        i = hits[0]
        require(re.search(rf"-{pid}\s+\[\d+\]", rows[i]), "trace marker PID mismatch")
        return i + 1
    pos = marker("trace-ready")
    pos = marker(f"activate {uid}-good", pos)
    pos = marker(f"mapper {uid}-good {maj},{minor}", pos)
    good_start = marker("good-read-start", pos)
    good_end = marker("good-read-end", good_start)
    require(any(re.search(rf"-{pid}\s+\[\d+\]", line) and
                re.search(rf"\bblock_bio_queue:\s+{maj},{minor}\s+R\S*\s+0 \+ 8\s", line)
                for line in rows[good_start:good_end - 1]), "missing exact good-mapper BIO")
    pos = marker(f"activate {uid}-bad", good_end)
    bad_activation = pos
    maps = [(i+1, re.search(rf"tracing_mark_write: P16 {token} mapper {uid}-bad (\d+),(\d+)$", row))
            for i, row in enumerate(rows) if i >= pos]
    maps = [(i,m) for i,m in maps if m]
    require(len(maps) == 1 and (maps[0][1][1], maps[0][1][2]) != (maj, minor), "bad mapper identity mismatch")
    pos = marker(f"mapper {uid}-bad {maps[0][1][1]},{maps[0][1][2]}", pos)
    for event in ("bad-status V", "bad-read-start 128", "bad-read-end 128", "bad-status V"):
        pos = marker(event, pos)
    bad_start = marker("bad-read-start 0", pos)
    bad_errno = marker("bad-read-errno 0 5", bad_start)
    bad_end = marker("bad-read-end 0", bad_errno)
    bad_status = marker("bad-status C", bad_end)
    marker("trace-end", bad_status)

    bad_major, bad_minor = maps[0][1][1], maps[0][1][2]
    bad_bio = re.compile(rf"\bblock_bio_queue:\s+{bad_major},{bad_minor}\s+R\S*\s+(\d+) \+ (\d+)\s")
    exact_reads = 0
    for index in range(bad_activation, bad_status):
        row = rows[index]
        match = bad_bio.search(row)
        if not match:
            continue
        sector, count = map(int, match.groups())
        if sector >= 8 or count == 0:
            continue
        require(bad_start <= index < bad_errno - 1 and sector == 0 and count == 8 and
                re.search(rf"-{pid}\s+\[\d+\]", row),
                "competing bad-mapper block-zero BIO")
        exact_reads += 1
    require(exact_reads == 1, "missing or duplicate exact bad-mapper block-zero BIO")


def candidate(plan, capture):
    require(type(plan) is Plan and type(capture) is Capture and plan.scope == capture.scope, "attempt identity mismatch")
    check_scope(capture.scope)
    s = plan.step_entered_ns
    require(type(s) is int and s > 0 and plan.hard_deadline_ns == s + 480 * NS and
            plan.receipt_deadline_ns == s + 450 * NS and plan.work_deadline_ns == s + 210 * NS,
            "deadline mismatch")
    times = (plan.staging_checked_ns,capture.invoked_ns,capture.waited_ns,capture.result_observed_ns)
    require(all(type(t) is int for t in times) and
            s <= times[0] <= times[1] < plan.work_deadline_ns and
            times[1] <= times[2] <= times[3] < plan.receipt_deadline_ns, "late or invalid capture")
    require(capture.argv_fixture_args == (
        "--authorized-inert-storage-only", "--storage-deadline-monotonic-ns", str(plan.hard_deadline_ns)),
        "invocation deadline mismatch")
    require(type(capture.exit_code) is int and capture.exit_code == 0 and capture.stderr == b"",
            "process failed or return unknown")
    scratch, token, releases = read_complete(capture.stdout)
    return {"schema": "p16-r4-OFFLINE-CONSISTENCY-ONLY", "scope": vars(plan.scope),
            "fixture": [PATH, BLOB, PIN], "root": ROOT_HASH, "capture_times_ns": [s, *times],
            "deadlines_ns": [plan.work_deadline_ns, plan.receipt_deadline_ns, plan.hard_deadline_ns],
            "stdout_sha256": sha256(capture.stdout).hexdigest(), "scratch": scratch, "fixture_token": token,
            "releases": releases, "scratch_policy_claim": "retain_until_disposable_runner_disposal",
            "authority": False, "provenance_authenticated": False, "publication_confirmed": False,
            "may_retry": False, "scientific_admission": False}
