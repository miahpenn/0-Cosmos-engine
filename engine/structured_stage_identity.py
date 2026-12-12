"""Static byte identities and wall record rebinding for the structured cubic.

Not a checkpoint loader, a numerical certificate, or admission for later phases.
The caller supplies a separately trusted receipt digest and the expected stage.
"""

from dataclasses import dataclass, fields
from fractions import Fraction
from hashlib import sha256
import json
import math
import re
import struct

import numpy as np

from . import structured_cubic_wall as cubic

_STATE = "structured-cubic-physical/v1"
_STAGE = "structured-cubic-stage/v1"
_RECORD = "structured-cubic-wall-binding/v1"
_PHASES = {
    "native": ("initial", "start", "midpoint_predictor", "endpoint_candidate"),
    "production": ("initial", "start", "explicit_predictor", "primary_predictor", "accepted_endpoint"),
}
_NATIVE_ARRAYS = (
    "matrix", "rhs", "solution", "nodes", "volume_weights", "inverse_metric",
    "Q", "wall_row", "wall_y_derivative_row",
)
_NATIVE_NUMBERS = (
    "rate", "rate_offset", "minimum_lapse", "wall_lapse", "prescribed_flux",
    "physical_flux", "wall_factor", "rate_anchor",
)
_PRODUCTION_ARRAYS = ("shape", "Q", "volume_weights", "centres", "X", "alpha")
_PRODUCTION_NUMBERS = ("volume", "target_rate", "actual_face_lapse")
_SPECIES_FIELDS = ("rest", "energy_t", "momentum_r")
_MAX_RECORD_BYTES = 128 * 1024


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _digest(raw):
    return sha256(raw).hexdigest()


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _hash(value):
    return type(value) is str and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def _number(value):
    _require(type(value) in (float, np.float64) and math.isfinite(value),
             "expected finite binary64 scalar")
    return struct.pack("<d", value).hex()


def _block(array, shape=None):
    array = np.asarray(array)
    _require(array.dtype == np.dtype("<f8") and np.isfinite(array).all(),
             "expected finite little-endian binary64 block")
    _require(shape is None or array.shape == shape, "wrong structured block shape")
    return {"shape": list(array.shape), "binary64_le": array.tobytes(order="C").hex()}


def _roster(mapping, names):
    _require(set(mapping) == set(names), "unexpected or missing structured state field")


@dataclass(frozen=True, slots=True)
class StructuredStageIdentity:
    backend: str
    phase: str
    tick: int
    time: float
    source_sha256: str
    runtime_sha256: str

    def __post_init__(self):
        _require(type(self.backend) is str and self.backend in _PHASES, "unsupported backend")
        _require(type(self.phase) is str and self.phase in _PHASES[self.backend], "unsupported phase")
        _require(type(self.tick) is int and self.tick >= 0, "invalid structured tick")
        _number(self.time)
        _require(self.time >= 0 and (self.phase != "initial" or (self.tick == 0 and self.time == 0)),
                 "invalid stage time or initial tick")
        _require(_hash(self.source_sha256) and _hash(self.runtime_sha256), "invalid provenance digest")


def physical_state_sha256(inputs, *, backend):
    """Hash physical blocks, explicit boundary policy, and relevant grid bytes."""
    if backend == "native":
        _require(type(inputs) is cubic.NativeInput, "wrong Native input type")
        a, reg = inputs.assembly, inputs.registry
        _require((a.n, a.R, a.Y, a.lapse.dim) == (8, 1., 1., 18), "wrong Native assembly")
        _require(reg.A is a and reg.S is inputs.geometry and reg.raw is inputs.matter
                 and reg.scalar is inputs.scalars and reg.mg is inputs.moments,
                 "Native registry belongs to another state")
        _roster(inputs.geometry, (*cubic._NATIVE_GEOMETRY, "incoming"))
        geo = {}
        sizes = {"p": (a.np,), "k": (a.np,), "ell": (a.np,),
                 "J": (a.nh,), "RV": (a.nh,), "incoming": (0,)}
        for key in inputs.geometry:
            geo[key] = _block(inputs.geometry[key], sizes.get(key, ()))
        scalars, matter = inputs.scalars, inputs.matter
        boundary = {"edge": "lattice_wall", "clock": "i",
                    "geometry_characteristic": _number(inputs.geometry_boundary),
                    "scalar_flux_S_D_phi": _block(inputs.scalar_boundary, (3,)),
                    "prescribed_lapse_flux": _number(0.0), "zero_shift": True,
                    "electromagnetic": False}
        grid = {key: _block(getattr(a, key)) for key in ("ends", "cent", "cy", "cw", "CP", "CV", "CVy")}
        grid.update({f"lapse_{k}": _block(getattr(a.lapse, k)) for k in ("scale", "e", "er")})
        grid.update(moment_nodes=_block(inputs.moments.q))
    elif backend == "production":
        from .lattice_wall import is_lattice_wall

        _require(type(inputs) is cubic.ProductionInput, "wrong production input type")
        g = inputs.grid
        _require(is_lattice_wall(g) and (g.n, g.r_max, g.clock) == (8, 1., "i"),
                 "wrong production lattice-wall grid")
        _roster(inputs.geometry_fields, cubic._PRODUCTION_GEOMETRY)
        geo = {key: _block(v, (8,)) for key, v in inputs.geometry_fields.items()}
        _require(not np.any(inputs.geometry_fields["beta"]) and
                 not np.any(inputs.geometry_fields["B"]), "nonzero shift or driver")
        scalars, matter = inputs.scalar_fields, inputs.matter_fields
        boundary = {"edge": "lattice_wall", "clock": "i", "shift": "zero",
                    "scalar_wall": "reflecting", "matter_wall": "W2-zero-normal-mass-flux",
                    "metric_wall": "W1b", "electromagnetic": False}
        grid = {"centres": _block(g.centers, (8,)), "dr": _number(float(g.dr))}
    else:
        raise ValueError("unsupported backend")
    _roster(matter, cubic._SPECIES)
    return _digest(_json({
        "schema": _STATE, "backend": backend, "n": 8, "radius": _number(1.0),
        "geometry": geo, "boundary": boundary, "grid": grid,
        "scalars": {k: _block(v, (8,)) for k, v in zip(cubic._SCALARS, scalars, strict=True)},
        "matter": {k: {f: _block(v, (8,)) for f, v in zip(_SPECIES_FIELDS, rows, strict=True)}
                   for k, rows in matter.items()},
    }))


def _stage_sha(physical, identity):
    _require(type(identity) is StructuredStageIdentity, "expected structured stage identity")
    return _digest(_json({
        "schema": _STAGE,
        "physical_sha256": physical,
        **{f.name: (_number(identity.time) if f.name == "time" else getattr(identity, f.name))
           for f in fields(identity)},
    }))


def structured_stage_sha256(inputs, identity):
    """Hash the physical state and its caller-selected stage and provenance."""
    _require(type(identity) is StructuredStageIdentity, "expected structured stage identity")
    return _stage_sha(physical_state_sha256(inputs, backend=identity.backend), identity)


def _shapes(backend):
    if backend == "native":
        return {"matrix": (19, 19), "rhs": (19,), "solution": (19,),
                **dict.fromkeys(("nodes", "volume_weights", "inverse_metric", "Q"), (576,)),
                "wall_row": (18,), "wall_y_derivative_row": (18,)}
    return dict.fromkeys(_PRODUCTION_ARRAYS, (8,))


def _wall_fields(backend):
    return (_NATIVE_ARRAYS, _NATIVE_NUMBERS) if backend == "native" else (
        _PRODUCTION_ARRAYS, _PRODUCTION_NUMBERS)


def _payload(inputs, wall, backend):
    _require(wall.inputs is inputs, "wall record belongs to another input")
    arrays, numbers = _wall_fields(backend)
    if backend == "native":
        _require(type(wall) is cubic.NativeWall and wall.lapse.space is inputs.assembly.lapse,
                 "wrong Native wall or lapse space")
        _require(_block(wall.lapse.delta, (18,)) == _block(wall.solution[:-1], (18,)),
                 "Native lapse delta differs from unshifted solution")
    else:
        _require(type(wall) is cubic.ProductionWall, "wrong production wall type")
    result = {k: _block(getattr(wall, k), _shapes(backend)[k]) for k in arrays}
    result.update({k: _number(getattr(wall, k)) for k in numbers})
    if backend == "production":
        x = wall.actual_face_shape
        _require(type(x) is Fraction and x > 0, "invalid production wall face")
        result["actual_face_shape"] = str(x)
    return result


def seal_wall_record(inputs, wall, identity):
    """Encode an already accepted wall result; retain its SHA independently."""
    _require(type(identity) is StructuredStageIdentity, "expected structured stage identity")
    kind = cubic.NativeWall if identity.backend == "native" else cubic.ProductionWall
    _require(type(wall) is kind, "wall backend differs")
    physical = physical_state_sha256(inputs, backend=identity.backend)
    raw = _json({
        "schema": _RECORD, "physical_sha256": physical,
        "stage_sha256": _stage_sha(physical, identity),
        "wall": _payload(inputs, wall, identity.backend),
    })
    _require(len(raw) <= _MAX_RECORD_BYTES, "oversize wall record")
    return raw, _digest(raw)


def _decode_block(obj, shape):
    _require(type(obj) is dict and set(obj) == {"shape", "binary64_le"} and
             obj["shape"] == list(shape) and type(obj["binary64_le"]) is str,
             "wrong wall block layout")
    raw = bytes.fromhex(obj["binary64_le"])
    _require(len(raw) == 8 * math.prod(shape) and raw.hex() == obj["binary64_le"],
             "wrong wall block bytes")
    arr = np.frombuffer(raw, dtype="<f8").reshape(shape)
    _block(arr, shape)
    return arr


def _decode_number(text):
    _require(type(text) is str and re.fullmatch(r"[0-9a-f]{16}", text) is not None,
             "wrong wall scalar encoding")
    value = struct.unpack("<d", bytes.fromhex(text))[0]
    _number(value)
    return value


def rebind_wall_record(decoded_inputs, identity, raw, *, expected_sha256):
    """Bind verified immutable bytes to a newly decoded *equivalent* arm state.

    This verifies identity and operand joins, not solve quality; acceptance of
    the original result and the expected digest are the caller's responsibility.
    It neither loads a checkpoint nor calls the wall solver or an RHS.
    """
    _require(type(identity) is StructuredStageIdentity, "expected structured stage identity")
    _require(type(raw) is bytes and len(raw) <= _MAX_RECORD_BYTES and
             _hash(expected_sha256) and _digest(raw) == expected_sha256,
             "untrusted wall record bytes")
    data = json.loads(raw)
    _require(type(data) is dict and set(data) == {"schema", "physical_sha256", "stage_sha256", "wall"}
             and data["schema"] == _RECORD and _json(data) == raw,
             "invalid wall record schema or encoding")
    arm = identity.backend
    physical = physical_state_sha256(decoded_inputs, backend=arm)
    _require(physical == data["physical_sha256"], "wall physical state digest mismatch")
    _require(_stage_sha(physical, identity) == data["stage_sha256"], "wall stage identity mismatch")
    p = data["wall"]
    arrays, numbers = _wall_fields(arm)
    extra = () if arm == "native" else ("actual_face_shape",)
    _require(type(p) is dict and set(p) == set((*arrays, *numbers, *extra)), "wrong wall payload roster")
    decoded = {k: _decode_block(p[k], _shapes(arm)[k]) for k in arrays}
    decoded.update({k: _decode_number(p[k]) for k in numbers})
    if arm == "native":
        a = decoded_inputs.assembly
        for key, field in (("nodes", a.cy), ("wall_row", a.lapse.e),
                           ("wall_y_derivative_row", a.lapse.er)):
            _require(_block(decoded[key]) == _block(field), f"Native wall {key} differs from assembly")
        return cubic.NativeWall(inputs=decoded_inputs,
                                lapse=cubic._UnshiftedLapse(a.lapse, decoded["solution"][:-1]),
                                **decoded)
    for key, field in (("centres", decoded_inputs.grid.centers),
                       ("X", decoded_inputs.geometry_fields["X"])):
        _require(_block(decoded[key]) == _block(field), f"production wall {key} differs from input")
    face = Fraction(p["actual_face_shape"])
    _require(face > 0 and str(face) == p["actual_face_shape"], "invalid exact face encoding")
    return cubic.ProductionWall(inputs=decoded_inputs, actual_face_shape=face, **decoded)
