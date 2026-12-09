"""Run the reviewed storage fixture once on the qualifying disposable Actions runner."""
from hashlib import sha256
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

# Python isolated mode excludes script directories. This directory is selected
# by the exact checkout and the workflow checks the reader's bytes before sudo.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from receipt_review import BLOB, NS, PATH, PIN, read_complete, require


def digest(data):
    return sha256(data).hexdigest()


def save(path, data):
    with path.open("xb") as output:
        output.write(data)
        output.flush()
        os.fsync(output.fileno())
    require(path.read_bytes() == data, f"evidence readback differs: {path.name}")


def body(scope, fixture, stdout, stderr, status, started, invoked, observed):
    require(started <= invoked < started + 210 * NS, "invalid fixture start")
    require(invoked <= observed < started + 450 * NS, "late or missing cleanup result")
    require(type(status) is int and status == 0 and not stderr, "fixture failed or stderr is nonempty")
    scratch, token, releases = read_complete(stdout)
    return {
        "scope": scope, "fixture": {"path": PATH, "git_blob": BLOB, "sha256": digest(fixture)},
        "step_entered_ns": started, "fixture_invoked_ns": invoked, "observed_ns": observed,
        "evidence_deadline_ns": started + 450 * NS, "fixture_deadline_ns": started + 480 * NS,
        "exit_code": status, "stdout_sha256": digest(stdout), "stderr_sha256": digest(stderr),
        "confirmed_releases": releases, "scratch_path": scratch, "fixture_token": token,
        "scratch_policy": "disposable_runner_only", "scientific_admission": False,
    }


def run(started, head, run_id, pick, evidence):
    require(os.geteuid() == 0, "P16 requires root on the disposable runner")
    require(re.fullmatch(r"[0-9a-f]{40}", head) and re.fullmatch(r"[1-9][0-9]*", run_id) and
            re.fullmatch(r"([1-9]|10)", pick), "invalid attempt identity")
    boot_id = Path("/proc/sys/kernel/random/boot_id").read_text(encoding="ascii").strip()
    scope = {"repository": "miahpenn/0-Cosmos-engine", "ref": "refs/heads/main",
             "head": head, "run_id": run_id, "run_attempt": 1, "pick": int(pick),
             "boot_id": boot_id}
    fixture = Path(__file__).with_name(Path(PATH).name).read_bytes()
    require(digest(fixture) == PIN, "P16 fixture hash mismatch")

    os.umask(0o022)
    fd = os.memfd_create("p16-r4", os.MFD_CLOEXEC | os.MFD_ALLOW_SEALING)
    try:
        require(os.write(fd, fixture) == len(fixture), "short fixture write")
        seals = fcntl.F_SEAL_WRITE | fcntl.F_SEAL_GROW | fcntl.F_SEAL_SHRINK | fcntl.F_SEAL_SEAL
        fcntl.fcntl(fd, fcntl.F_ADD_SEALS, seals)
        require(os.pread(fd, len(fixture) + 1, 0) == fixture, "staged fixture differs")
        with (evidence / "fixture.stdout").open("xb") as stdout, (evidence / "fixture.stderr").open("xb") as stderr:
            invoked = time.monotonic_ns()
            require(0 < started <= invoked < started + 210 * NS, "fixture work budget expired")
            child = subprocess.run(
                ["/usr/bin/python3", "-I", "-S", "-B", f"/proc/self/fd/{fd}",
                 "--authorized-inert-storage-only", "--storage-deadline-monotonic-ns",
                 str(started + 480 * NS)],
                pass_fds=(fd,), stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr,
                cwd="/", env={"PATH": "/usr/sbin:/usr/bin:/sbin:/bin", "LC_ALL": "C"},
                timeout=(started + 450 * NS - invoked) / NS,
            )
            for stream in (stdout, stderr):
                stream.flush()
                os.fsync(stream.fileno())
    finally:
        os.close(fd)

    def read_log(name):
        with (evidence / name).open("rb") as log:
            output = log.read(2_000_001)
        require(len(output) <= 2_000_000, "oversized fixture log")
        return output

    stdout, stderr = read_log("fixture.stdout"), read_log("fixture.stderr")
    require(Path("/proc/sys/kernel/random/boot_id").read_text(encoding="ascii").strip() == boot_id,
            "runner boot changed")
    proof = body(scope, fixture, stdout, stderr, child.returncode, started, invoked, time.monotonic_ns())
    save(evidence / "cleanup.json", (json.dumps(proof, sort_keys=True) + "\n").encode("ascii"))
    require(time.monotonic_ns() < started + 480 * NS, "local proof exceeded storage-step deadline")


if __name__ == "__main__":
    require(len(sys.argv) == 6, "expected step start, head, run ID, pick and evidence directory")
    run(int(sys.argv[1]), *sys.argv[2:5], Path(sys.argv[5]))
