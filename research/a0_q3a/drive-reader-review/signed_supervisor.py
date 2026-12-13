"""Signed observation acceptance for the r6 Python supervisor review.

The caller provisions and verifies boot-bound pre-go and owner go before entering
the existing reservation path. This module never reserves an attempt.
"""

import hashlib
import fcntl
import json
import os
from pathlib import Path
import subprocess
import time


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def expected_approval(identity, ctx, request_pin, observation):
    """Bind observation approval to the exact run, child challenge, and plan."""
    return dict(
        schema="q3a-signed-approval/1", repository=identity["repository"], job=identity["job"],
        run=identity["run"], run_attempt=identity["run_attempt"], plan=ctx["launch"],
        attempt=ctx["attempt"], boot=ctx["boot_id"], challenge=ctx["challenge"],
        request=request_pin, observation=sha(observation),
    )


class Verifier:
    """Execute the checked helper bytes with a sealed copy of the pinned Node."""

    def __init__(self, node, cli, pins, key, read_pin):
        node, cli = Path(node), Path(cli)
        self.key = key
        self.source = b"\n".join((
            read_pin(str(cli.with_name("approval.mjs")), pins["verifier"]),
            read_pin(str(cli), pins["cli"]),
        ))
        executable = read_pin(str(node), pins["node"])
        fd = os.memfd_create("q3a-pinned-node", os.MFD_CLOEXEC | os.MFD_ALLOW_SEALING)
        try:
            with os.fdopen(os.dup(fd), "wb") as output:
                output.write(executable)
            os.fchmod(fd, 0o500)
            fcntl.fcntl(fd, fcntl.F_ADD_SEALS, fcntl.F_SEAL_WRITE | fcntl.F_SEAL_GROW
                        | fcntl.F_SEAL_SHRINK | fcntl.F_SEAL_SEAL)
        except BaseException:
            os.close(fd)
            raise
        self.fd = fd

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        os.close(self.fd)

    def __call__(self, raw, expected):
        if not isinstance(raw, bytes) or not 0 < len(raw) <= 4096:
            return False
        try:
            wire = raw.decode("ascii")
        except UnicodeDecodeError:
            return False
        data = json.dumps({"envelope": wire, "expected": expected, "key": self.key},
                          separators=(",", ":")).encode("ascii")
        if len(data) > 16384:
            return False
        script = self.source + b"\nverifyInput(" + data + b");\n"
        executable = f"/proc/self/fd/{self.fd}"
        result = subprocess.run(
            [executable, "--input-type=module", "-"], input=script, env={}, pass_fds=(self.fd,),
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=10, check=False,
        )
        return result.returncode == 0


def await_and_release(*, db, pipe, child, ctx, identity, request_pin, observation,
                      candidates, verify, boot_id, encode, deadline, poll=1.0):
    """Consume one signed observation in an existing OBSERVED attempt.

    candidates() supplies only mailbox candidates from the pinned issue. A false
    result leaves the caller to send STOP and record the terminal state.
    """
    expected = expected_approval(identity, ctx, request_pin, observation)
    seen = set()
    raw = None
    while time.monotonic() < deadline:
        if not child.is_alive() or boot_id() != ctx["boot_id"]:
            return False
        for candidate in candidates():
            if time.monotonic() >= deadline:
                return False
            if type(candidate) is not bytes or not 0 < len(candidate) <= 4096:
                continue
            key = sha(candidate)
            if key in seen:
                continue
            if len(seen) >= 256:
                raise ValueError("signed approval mailbox bound exceeded")
            seen.add(key)
            if verify(candidate, expected):
                raw = candidate
                break
        if raw is not None:
            break
        time.sleep(min(poll, max(0.0, deadline - time.monotonic())))
    if raw is None or time.monotonic() >= deadline or not child.is_alive() or boot_id() != ctx["boot_id"]:
        return False
    with db:
        # Compare and consume inside the same FULL-synchronous journal transaction.
        changed = db.execute(
            "UPDATE runs SET state='RELEASING',acc=? WHERE id=? AND state='OBSERVED' AND obs=? AND acc IS NULL",
            (raw, ctx["launch"], observation),
        ).rowcount
        if changed != 1:
            raise ValueError("signed observation was already consumed or replaced")
    pipe.send_bytes(encode({"release": expected["observation"], "acceptance": sha(raw)}))
    return True
