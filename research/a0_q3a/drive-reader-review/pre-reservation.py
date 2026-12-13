"""Review-only exact-plan admission and independently pinned scope validation."""

import hashlib
import json


ROWS = ("80/300", "80/800", "90/300", "90/800")


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_scope_evidence(raw, pin, expected, completion_pins):
    """Check both native bytes and the independent per-row scope identities."""
    check(type(raw) is bytes and len(raw) == 8849 and sha(raw) == pin, "native scope evidence digest")
    scopes = json.loads(raw)
    check(encode(scopes) == raw and set(scopes) == set(expected) == set(ROWS), "scope evidence shape")
    for row in ROWS:
        scope = scopes[row]
        onset, face = (int(value) for value in row.split("/"))
        check(sha(encode(scope)) == expected[row], "independent scope digest")
        check((scope["onset"], scope["face"], scope["first_step"], scope["last_step"], scope["terminal"])
              == (onset, face, 10000, 13999, 14000), "scope row or window")
        check(scope["completion"] == completion_pins[str(onset)]
              and scope["identity"]["completion"] == completion_pins[str(onset)]
              and scope["identity"]["inventory_count"] == 200, "scope completion or inventory")
    return scopes


def expected_decisions(plan_bytes, current, finch_key):
    """Use observed job identity and the independently enrolled key."""
    plan = json.loads(plan_bytes)
    check(encode(plan) == plan_bytes and plan["schema"] == "q3a-live-plan/1", "final plan bytes")
    fields = ("repository", "workflow", "ref", "commit", "run", "run_attempt", "job", "job_id", "boot")
    identity = {field: current[field] for field in fields}
    check(plan["identity"] == identity and all(type(v) is str and v for v in identity.values()),
          "plan does not match the waiting job")
    check(plan["finch_public_key"] == finch_key and type(finch_key) is str and len(finch_key) == 64
          and all(ch in "0123456789abcdef" for ch in finch_key), "independent Finch enrollment")
    binding = dict(identity, plan=sha(plan_bytes), finch_key=finch_key)
    return (dict(binding, schema="q3a-signed-pre-go/1"),
            dict(binding, schema="q3a-owner-go/1"))


def bind_pre_go_verifier(verifier):
    """Bind a pinned pre-go verifier to the independently enrolled signing key."""
    def verify(raw, expected, enrolled_key):
        return verifier.key == enrolled_key and verifier(raw, expected) is True
    return verify


def check_pre_reservation(plan_bytes, current, finch_key, signed_pre_go, owner_body,
                          authenticated_owner_id, expected_owner_id, verify_pre_go):
    """Check distinct exact-plan decisions. This function cannot reserve or release."""
    pre_go, owner_go = expected_decisions(plan_bytes, current, finch_key)
    check(type(authenticated_owner_id) is int and authenticated_owner_id == expected_owner_id,
          "owner go author identity")
    check(type(owner_body) is bytes and owner_body == encode(owner_go), "owner go plan binding")
    check(type(signed_pre_go) is bytes and 0 < len(signed_pre_go) <= 4096
          and verify_pre_go(signed_pre_go, pre_go, finch_key) is True, "independent pre-go")
    return dict(plan=pre_go["plan"], pre_go_sha256=sha(signed_pre_go), owner_go_sha256=sha(owner_body))
