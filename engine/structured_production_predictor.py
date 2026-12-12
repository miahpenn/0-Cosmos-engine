"""Held geometry-only adapter for the reviewed N=8 Production predictor."""

from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from types import MappingProxyType

import numpy as np

from . import lattice_wall, structured_cubic_wall as cubic
from .matter_system import Species, validate_species_admissibility
from .production_kernel import V55ProductionKernel
from .structured_stage_identity import (
    StructuredStageIdentity,
    rebind_wall_record,
    structured_stage_sha256,
)
from .v55_matter import metric_slice_from_q


_PREVIEW_TIME = 0.000125
_PREVIEW_SHA256 = "809f385edcdba6019efaaec768c74f629ed650dc7f6619227ac97fadaa13794f"
_PREVIEW_PATH = (
    "research/native_v1_n8_readback/structured-boundary/preview.json"
)
_ROWS = ("rest", "energy_t", "momentum_r")
_MAX_PAYLOAD_BYTES = 128 * 1024


@dataclass(frozen=True, slots=True)
class ExplicitPredictor:
    identity: StructuredStageIdentity
    _inputs: cubic.ProductionInput
    stage_sha256: str


def _sha(raw):
    return sha256(raw).hexdigest()


def _need(condition, message):
    if not condition:
        raise ValueError(message)


def _identity(identity):
    _need(type(identity) is StructuredStageIdentity and (
        identity.backend, identity.phase, identity.tick, identity.time
    ) == ("production", "explicit_predictor", 0, _PREVIEW_TIME),
          "only the reviewed first Production explicit predictor is supported")


def _manifest():
    path = Path(__file__).resolve().parents[1] / _PREVIEW_PATH
    raw = path.read_bytes()
    _need(_sha(raw) == _PREVIEW_SHA256, "predictor block manifest differs")
    return json.loads(raw)["production"]["array_images"]


def _images(inputs):
    return {
        **{f"geometry/{k}": v for k,v in inputs.geometry_fields.items()},
        **{f"scalar/{k}": v for k,v in zip(cubic._SCALARS, inputs.scalar_fields, strict=True)},
        **{f"matter/{species}/{k}": v for species, rows in inputs.matter_fields.items()
           for k,v in zip(_ROWS, rows, strict=True)},
    }


def _verify_images(arrays, manifest):
    _need(set(arrays) == set(manifest), "predictor block roster differs")
    for k, value in arrays.items():
        v = np.asarray(value)
        _need(v.dtype == np.dtype("<f8") and v.shape == (8,) and
              list(v.shape) == manifest[k]["shape"] and np.isfinite(v).all() and
              _sha(v.tobytes(order="C")) == manifest[k]["sha256"],
              f"predictor block differs: {k}")


def _input(arrays):
    return cubic.ProductionInput(
        lattice_wall.lattice_wall_grid(8, 1., clock="i"),
        MappingProxyType({k: cubic._frozen(arrays[f"geometry/{k}"])
                          for k in cubic._PRODUCTION_GEOMETRY}),
        tuple(cubic._frozen(arrays[f"scalar/{k}"]) for k in cubic._SCALARS),
        MappingProxyType({sp: tuple(cubic._frozen(arrays[f"matter/{sp}/{k}"]) for k in _ROWS)
                          for sp in cubic._SPECIES}),
    )


def load_explicit_predictor(path, identity, *, expected_payload_sha256):
    """Hydrate and pin the exact affine-preview arrays; no wall or RHS call."""
    _identity(identity)
    with Path(path).open("rb") as stream:
        raw = stream.read(_MAX_PAYLOAD_BYTES + 1)
    _need(len(raw) <= _MAX_PAYLOAD_BYTES and _sha(raw) == expected_payload_sha256,
          "predictor NPZ digest differs")
    with np.load(BytesIO(raw), allow_pickle=False) as z:
        _need(len(z.files) == len(set(z.files)), "duplicate predictor input block")
        values = {k: z[k] for k in z.files}
    _verify_images(values, _manifest())
    inputs = _input(values)
    stage = structured_stage_sha256(inputs, identity)
    return ExplicitPredictor(identity, inputs, stage)


def _verified(predictor):
    _need(type(predictor) is ExplicitPredictor, "expected pin-checked explicit predictor")
    _identity(predictor.identity)
    inputs = predictor._inputs
    _need(type(inputs) is cubic.ProductionInput and inputs.grid.tensor_fields is None,
          "predictor must own an unbound Production wall grid")
    _verify_images(_images(inputs), _manifest())
    _need(structured_stage_sha256(inputs, predictor.identity) == predictor.stage_sha256,
          "predictor stage identity drift")
    return inputs


def _detached(inputs, alpha):
    # Fresh grid and owned, read-only arrays. Do not hand the recorded grid or
    # any array from the predictor/record to the production geometry consumer.
    return cubic._production_stage(_input(_images(inputs)), alpha)


def _radiation(stage):
    validate_species_admissibility(
        metric_slice_from_q(stage.grid, stage.geometry),
        stage.matter.radiation, Species.RADIATION, stage="explicit-predictor",
    )


def prepare_explicit_predictor_wall(predictor):
    """One future wall preparation on this predictor; no consumer is called."""
    inputs = _verified(predictor)
    _radiation(_detached(inputs, np.ones(8)))
    wall = cubic.solve_production_cubic_wall(inputs)
    _need(type(wall) is cubic.ProductionWall and wall.inputs is inputs,
          "fresh predictor wall record belongs to another input")
    _radiation(_detached(inputs, wall.alpha))
    _verified(predictor)
    return wall


def explicit_predictor_geometry(predictor, accepted_wall_bytes, *, expected_wall_sha256):
    """One geometry consumer of an externally accepted predictor wall record.

    No fallbacks, wall preparation, scalar/matter RHS, diagnostics refresh, or
    step. The trusted digest must be retained independently after scoring.
    """
    inputs = _verified(predictor)
    wall = rebind_wall_record(inputs, predictor.identity, accepted_wall_bytes,
                              expected_sha256=expected_wall_sha256)
    _need(type(wall) is cubic.ProductionWall and wall.inputs is inputs,
          "wrong predictor wall ownership")
    _need(np.isfinite(wall.alpha).all() and np.all(wall.alpha > 0) and
          cubic._face(wall.shape) == wall.actual_face_shape and
          float(1 / wall.actual_face_shape) == wall.target_rate and
          (wall.target_rate*wall.shape).tobytes() == wall.alpha.tobytes() and
          float(cubic._face(wall.alpha)) == wall.actual_face_lapse,
          "accepted predictor clock operands differ")
    stage = _detached(inputs, wall.alpha)
    alpha = stage.geometry.alpha
    _need(stage.grid is not inputs.grid and not np.shares_memory(alpha, wall.alpha),
          "geometry stage aliases predictor or wall")
    def check_lapse():
        _need(stage.geometry.alpha is alpha and alpha.tobytes() == wall.alpha.tobytes() and
              not np.any(stage.geometry.beta) and not np.any(stage.geometry.B),
              "detached predictor lapse or shift changed")
    check_lapse()
    _radiation(stage)
    check_lapse()
    terms = V55ProductionKernel()._geometry_stage_terms(
        stage.grid, stage.geometry, stage.scalars, stage.matter, None,
    )
    check_lapse()
    _verified(predictor)
    return {"stage_sha256": predictor.stage_sha256,
            "wall_record_sha256": expected_wall_sha256,
            "actual_face_lapse": wall.actual_face_lapse,
            "projected_K_rate": wall.target_rate,
            "geometry": terms}
