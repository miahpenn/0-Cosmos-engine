"""Signed observation acceptance for the r6 Python supervisor review.

The caller provisions and verifies boot-bound pre-go and owner go before entering
the existing reservation path. This module never reserves an attempt.
"""

import hashlib
import json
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
    """Execute a pinned, local Node verifier without passing inherited credentials."""

    def __init__(self, node, cli, pins, key, read_pin):
        self.node = Path(node)
        self.cli = Path(cli)
        self.pins = dict(pins)
        self.key = key
        self.read_pin = read_pin

    def __call__(self, raw, expected):
        if not isinstance(raw, bytes) or not 0 < len(raw) <= 4096:
            return False
        try:
            wire = raw.decode("ascii")
        except UnicodeDecodeError:
            return False
        for name, path in (("node", self.node), ("cli", self.cli),
                           ("verifier", self.cli.with_name("approval.mjs"))):
            self.read_pin(str(path), self.pins[name])
        data = json.dumps({"envelope": wire, "expected": expected, "key": self.key},
                          separators=(",", ":")).encode("ascii")
        result = subprocess.run(
            [str(self.node), str(self.cli)], input=data, env={}, close_fds=True,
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
    pipe.send_bytes(encode({"release": expected["observation"]}))
    return True
