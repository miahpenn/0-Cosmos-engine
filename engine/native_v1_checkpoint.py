"""I4: an explicit, opt-in checkpoint for a successfully returned I3 state."""
import base64
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile

import numpy as np

from . import native_v1_adapter as adapter
from .native_v1_contract import V1AcceptedState, V1RunSpec, SPECIES, TICK_DT

SCHEMA = "native-v1-i3-checkpoint/v1"
_KINDS = ("start", "midpoint_predictor", "endpoint_candidate")
_EVIDENCE = tuple(path for kind in _KINDS for path in
                  (f"{kind}/{kind}.json", f"{kind}/binding.json")) + ("work.json",)
_QUADRATIC = ("geometry_p", "geometry_Hc", "geometry_w",
              *(f"scalar_{i}_{k}" for i in range(3) for k in ("P", "f")))
_QUADRATIC_TERMS = ("delta", "stage_work", "mixed_work", "mass_endpoint",
                    "coupled_increment", "update_roundoff_work", "stage_mass_work",
                    "metric_quadrature_defect", "closure")
_POTENTIAL_TERMS = ("delta", "stage_work", "temporal_defect",
                    "potential_work", "volume_work", "closure")
_DUST_TERMS = ("endpoint_defect", "stable_endpoint_defect", "endpoint_identity_closure",
               "stage_defect", "temporal_defect")
_MAX_BYTES = 16 * 1024 * 1024
_SOURCE_PINS = {
    "engine/native_v1_adapter.py": "eb8e6c9b24723c3ad180ac68787e33dbdfb68289df09eee39a2fda4d851b0b56",
    "engine/native_v1_step.py": "3c07870a7501c2ade7bb0ea1910b87308bf178173cee4a34ae18f14e9361509c",
    "tools/native_v1_runtime_preflight.py": "eb83e79b200734ce2a573a5dd8a6f4beead76ff54e4e73278bb102d3c76fdc45",
}


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _need(condition, label):
    if not condition:
        raise ValueError(label)


def _encode(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _read_json(data):
    def pairs(items):
        result = dict(items)
        _need(len(result) == len(items), "duplicate JSON field")
        return result

    def finite(token):
        value = float(token)
        _need(math.isfinite(value), "nonfinite JSON number")
        return value

    return json.loads(data, object_pairs_hook=pairs, parse_float=finite, parse_constant=finite)


def _b64(data):
    return base64.b64encode(data).decode("ascii")


def _unpack(text):
    _need(type(text) is str, "invalid base64 field")
    data = base64.b64decode(text, validate=True)
    _need(_b64(data) == text, "noncanonical base64 field")
    return data


def _keys(obj, names, label):
    _need(type(obj) is dict and obj.keys() == set(names), label)


def _read(path):
    with path.open("rb") as stream:
        data = stream.read(_MAX_BYTES + 1)
    _need(len(data) <= _MAX_BYTES, f"oversize I4 input: {path.name}")
    return data


def _runtime_fingerprint():
    from tools.native_v1_runtime_preflight import inspect_runtime

    report = inspect_runtime("historical")
    _need(report["status"] == "profile-matched" and not report["issues"],
          "I4 requires the attested historical runtime")
    # Paths are install locations, not numerical identities; retain library hashes.
    return {
        **{key: value for key, value in report.items() if key != "openblas"},
        "openblas": {name: {key: value for key, value in fields.items() if key != "path"}
                     for name, fields in report["openblas"].items()},
    }


def _provenance(reference_bytes):
    _need(sys.byteorder == "little", "I4 requires little-endian binary64")
    _need(type(reference_bytes) is bytes and _sha(reference_bytes) == adapter.REFERENCE_SHA256,
          "frozen reference hash mismatch")
    root = Path(__file__).resolve().parents[1]
    for path, expected in _SOURCE_PINS.items():
        _need(_sha((root / path).read_bytes()) == expected, f"frozen source mismatch: {path}")
    adapter.verify_source()
    return {
        "reference_sha256": adapter.REFERENCE_SHA256,
        "checkpoint_sha256": adapter.CHECKPOINT_SHA256,
        "contract_sha256": adapter.CONTRACT_SHA256,
        "native_sha256": dict(adapter._PINS),
        "source_sha256": _SOURCE_PINS,
        "policy": adapter.POLICY,
        "runtime": _runtime_fingerprint(),
    }


def _arrays(state):
    return [*state.geometry.values(),
            *(a for group in state.matter.values() for a in group),
            *state.scalars, state.packed_gauge]


def _state_payload(state):
    return [_b64(a.tobytes()) for a in _arrays(state)]


def _decode_state(spec, tick, payload):
    shapes = [*spec.geometry_shapes.values(), *((spec.resolution,),) * 15, spec.gauge_shape]
    _need(type(payload) is list and len(payload) == len(shapes), "wrong I4 block count")
    arrays = []
    for encoded, shape in zip(payload, shapes, strict=True):
        data = _unpack(encoded)
        _need(len(data) == 8 * math.prod(shape), "wrong I4 block length")
        arrays.append(np.frombuffer(data, dtype="<f8").reshape(shape))
    geo_size = len(spec.geometry_shapes)
    geometry = dict(zip(spec.geometry_shapes, arrays[:geo_size], strict=True))
    matter = {key: tuple(arrays[geo_size + 3*i:geo_size + 3*i + 3])
              for i, key in enumerate(SPECIES)}
    return V1AcceptedState(spec, tick, geometry, matter, arrays[-7:-1], arrays[-1])


def _validate_ledger(ledger, n):
    _keys(ledger, ("status", "quadratic", "dust"), "invalid I3 ledger layout")
    _need(ledger["status"] == "valid", "I3 work ledger is not valid")
    _keys(ledger["quadratic"], (*_QUADRATIC, "scalar_potential"), "incomplete I3 work ledger")
    for name, terms in ledger["quadratic"].items():
        expected = _POTENTIAL_TERMS if name == "scalar_potential" else _QUADRATIC_TERMS
        _keys(terms, expected, "incomplete I3 quadratic work ledger")
        _need(all(type(value) is float for value in terms.values()), "non-finite or non-float I3 ledger")
    _keys(ledger["dust"], SPECIES[:2], "incomplete I3 dust work ledger")
    for terms in ledger["dust"].values():
        _keys(terms, _DUST_TERMS, "incomplete I3 dust work ledger")
        for values in terms.values():
            _need(type(values) is list and len(values) == n
                  and all(type(value) is float for value in values),
                  "invalid I3 dust ledger shell values")


def _validate_evidence(state, evidence, provenance, reference_bytes):
    spec = state.spec
    _need(state.tick > 0, "I4 requires an accepted I3 successor")
    start_tick = state.tick - spec.stride
    runtime = provenance["runtime"]
    _keys(evidence, _EVIDENCE, "missing or unexpected I3 evidence")
    incoming = None
    for kind in _KINDS:
        half_tick = adapter.stage_half_tick(spec, start_tick, kind)
        data = evidence[f"{kind}/{kind}.json"]
        row = _read_json(data)
        binding = _read_json(evidence[f"{kind}/binding.json"])
        t = half_tick * (TICK_DT / 2)
        _need(type(row) is dict and row.get("status") == "valid" and row.get("kind") == kind
              and _encode(row.get("t")) == _encode(t), f"{kind}: invalid record status or schedule")
        digest = row.get("input_digest")
        _need(type(digest) is str and re.fullmatch("[0-9a-f]{64}", digest),
              f"{kind}: invalid physical input digest")
        expected = dict(status="valid", kind=kind, t=t, half_tick=half_tick,
                        radius=spec.radius, resolution=spec.resolution, stride=spec.stride,
                        input_digest=digest, record_sha256=_sha(data),
                        environment={key: runtime[key] for key in ("python", "numpy", "scipy")},
                        threads={key: runtime["environment"][key]
                                 for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
                        **{key: provenance[key] for key in ("reference_sha256", "checkpoint_sha256",
                                                            "contract_sha256", "native_sha256", "policy")})
        _need(_encode(binding) == _encode(expected), f"{kind}: I3 binding mismatch")
        reference = adapter.reference_sample(reference_bytes, half_tick)
        _need(_encode(row.get("reference")) == _encode(reference.tolist()),
              f"{kind}: scheduled reference mismatch")
        if kind == "start":
            incoming = _encode(row["incoming_z"])
        if kind == "midpoint_predictor":
            _need(_encode(row["incoming_z"]) == incoming, "midpoint must use start gauge")

    # The endpoint's pre-solved (outgoing) gauge, not its incoming extrapolation,
    # is the gauge carried by the I3 successor.
    geometry, matter, scalars = row["state"]
    endpoint = V1AcceptedState(spec, state.tick, geometry, matter, scalars, row["pre_solved_z"])
    _need(_state_payload(endpoint) == _state_payload(state),
          "I3 endpoint physical state or outgoing gauge mismatch")
    _validate_ledger(_read_json(evidence["work.json"]), spec.resolution)


def _restore(raw, provenance, reference_bytes):
    data = _read_json(raw)
    _keys(data, ("schema", "resolution", "stride", "tick", "provenance", "state", "evidence"),
          "unexpected I4 checkpoint fields")
    _need(_encode(data) == raw and data["schema"] == SCHEMA, "wrong I4 schema or encoding")
    _need(_encode(data["provenance"]) == _encode(provenance),
          "I4 source, reference or runtime provenance mismatch")
    spec = V1RunSpec(data["resolution"], data["stride"])
    state = _decode_state(spec, data["tick"], data["state"])
    _keys(data["evidence"], _EVIDENCE, "missing or unexpected I3 evidence")
    evidence = {}
    for name, entry in data["evidence"].items():
        _keys(entry, ("bytes", "sha256"), "wrong I3 evidence entry layout")
        evidence[name] = _unpack(entry["bytes"])
        _need(_sha(evidence[name]) == entry["sha256"], f"{name}: evidence hash mismatch")
    _validate_evidence(state, evidence, provenance, reference_bytes)
    return state


def _persist(path, raw, validate):
    # Same-filesystem staging and a no-overwrite atomic publication on Linux.
    # Never return a trusted digest until both the file and parent are synced.
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".native-v1-i4-") as temp:
        staged = Path(temp) / "checkpoint"
        with staged.open("xb") as stream:
            stream.write(raw)
            stream.flush()
            os.fsync(stream.fileno())
        saved = _read(staged)
        _need(saved == raw, "I4 staged checkpoint readback mismatch")
        validate(saved)
        directory = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.link(staged, path)
            os.fsync(directory)
        finally:
            os.close(directory)


def save_checkpoint(state, reference_bytes, i3_output_directory, destination):
    """Publish a new checkpoint and return its SHA-256 for independent retention.

    Pass the actual state returned by I3 and its fresh output directory from the
    same run/process. This API never reconstructs acceptance from a loose row.
    """
    _need(type(state) is V1AcceptedState and state.tick > 0,
          "I4 requires an accepted I3 successor")
    provenance = _provenance(reference_bytes)
    output = Path(i3_output_directory)
    _need(not os.path.lexists(output / "failure.json"), "I3 output has a failure marker")
    evidence = {name: _read(output / name) for name in _EVIDENCE}
    _need(not os.path.lexists(output / "failure.json"), "I3 output has a failure marker")
    spec = state.spec
    raw = _encode({
        "schema": SCHEMA, "resolution": spec.resolution, "stride": spec.stride,
        "tick": state.tick, "state": _state_payload(state), "provenance": provenance,
        "evidence": {name: {"bytes": _b64(data), "sha256": _sha(data)}
                     for name, data in evidence.items()},
    })
    _need(len(raw) <= _MAX_BYTES, "oversize I4 checkpoint")
    _persist(Path(destination), raw, lambda data: _restore(data, provenance, reference_bytes))
    return _sha(raw)


def load_checkpoint(path, reference_bytes, *, expected_sha256):
    """Return a detached accepted state only after complete validation.

    The caller must supply the digest retained from a successful save, not a
    digest recalculated from the file being loaded.
    """
    _need(type(expected_sha256) is str and re.fullmatch("[0-9a-f]{64}", expected_sha256),
          "I4 requires a trusted checkpoint SHA-256")
    raw = _read(Path(path))
    _need(_sha(raw) == expected_sha256, "I4 checkpoint file hash mismatch")
    return _restore(raw, _provenance(reference_bytes), reference_bytes)
