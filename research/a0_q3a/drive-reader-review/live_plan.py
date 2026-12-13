"""Build the exact plan from authenticated identity and independently staged inputs."""
import hashlib
import json
import re
from pathlib import Path

SCOPE_PIN = "89ec3be1464a57a161eb147be67f672ea6378368dcc660a3a9489c2e2068451f"
NUMPY_PIN = "097e10f2baaf99d5a4655e549a6c76b139e3931681af39068f79c7b3abddadac"
READER_FILES = {
    "locator_map_sha256": "Q3a-r2-drive-locators.json",
    "drive_loader_sha256": "drive_source.py",
    "worker_sha256": "worker4-drive.py",
    "signed_supervisor_sha256": "signed_supervisor.py",
    "approval_cli_sha256": "check-approval-cli.mjs",
    "pre_go_cli_sha256": "check-pre-go-cli.mjs",
    "approval_verifier_sha256": "approval.mjs",
}


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(value):
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


def build_plan(template, identity, finch_key, request_bytes, expected_request_sha256,
               destination_directory_ids, runtime, frozen_runtime, scope_bytes, reader_dir):
    """Template and frozen_runtime must originate in the independently reviewed checkout."""
    workflow = template["workflow"]
    require(identity["repository"] == workflow["repository"] and identity["workflow"] == workflow["path"]
            and identity["job"] == workflow["job_key"] and identity["run_attempt"] == "1", "workflow")
    require(identity["boot"] == Path("/proc/sys/kernel/random/boot_id").read_text().strip(), "boot")
    require(re.fullmatch("[0-9a-f]{40}", identity["commit"]) and digest(finch_key), "commit or key")
    required = set(template["runtime"]) | {"numpy_binary_sha256", "ab_reference_sha256"}
    observed_binaries = {"python_binary_sha256", "node_binary_sha256"}
    require(set(runtime) == required and set(frozen_runtime) == required - observed_binaries,
            "incomplete runtime evidence")
    require(all(runtime[k] == v for k, v in frozen_runtime.items()), "changed reviewed runtime")
    for field, value in runtime.items():
        if field.endswith("_sha256"):
            require(digest(value), field)
        pinned = template["runtime"].get(field)
        require(pinned is None or pinned == value, field)
    require(runtime["numpy_binary_sha256"] == NUMPY_PIN, "loaded numpy")
    reader = template["reader"]
    for field, filename in READER_FILES.items():
        require(sha((Path(reader_dir) / filename).read_bytes()) == reader[field], filename)
    spec = template["request"]
    req = json.loads(request_bytes)
    require(encode(req) == request_bytes and sha(request_bytes) == expected_request_sha256, "request pin")
    require(set(destination_directory_ids) == {"80", "90"} and len(set(destination_directory_ids.values())) == 2
            and all(digest(v) for v in destination_directory_ids.values()), "destination IDs")
    expected = dict(schema="q3a-read-request/4", attempt=req["attempt"], rows=spec["rows"],
                    completions=spec["completion_sha256"], directory_ids=destination_directory_ids)
    require(digest(req["attempt"]) and encode(expected) == request_bytes, "request fields")
    require(spec["scope_evidence_sha256"] == SCOPE_PIN and len(scope_bytes) == 8849 and sha(scope_bytes) == SCOPE_PIN, "scope file")
    scopes = json.loads(scope_bytes)
    pins = {row: sha(encode(scope)) for row, scope in scopes.items()}
    require(pins == spec["expected_scope_sha256"] and encode(scopes) == scope_bytes, "scope rows")
    request = dict(spec, request_sha256=expected_request_sha256, attempt=req["attempt"],
                   destination_directory_ids=destination_directory_ids, scope_evidence_sha256=SCOPE_PIN)
    return encode(dict(schema="q3a-live-plan/1", identity=identity, finch_public_key=finch_key,
                       reader=reader, runtime=runtime, request=request, result=template["result"],
                       authorization=dict(template["authorization"], finch_public_key=finch_key)))



