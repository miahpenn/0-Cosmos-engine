"""Held prepared consumers for the exact first Production primary predictor."""

from dataclasses import dataclass
from io import BytesIO
import json
from pathlib import Path

import numpy as np

from . import structured_cubic_wall as cubic
from .production_kernel import V55ProductionKernel
from .structured_production_predictor import (
    _MAX_PAYLOAD_BYTES,
    _detached,
    _images,
    _input,
    _need,
    _radiation,
    _sha,
    _verify_images,
)
from .structured_stage_identity import (
    StructuredStageIdentity,
    rebind_wall_record,
    structured_stage_sha256,
)

_PRIMARY_IMAGE_SHA = "6a8db4498a954ddbf04ec7c8edfc7c309809ae3471fcad7f3135daaecdb083ee"
_PRIMARY_FILE = "research/native_v1_n8_readback/structured-boundary/primary-preview.json"


@dataclass(frozen=True, slots=True)
class PrimaryPredictor:
    identity: StructuredStageIdentity
    _inputs: cubic.ProductionInput
    stage_sha256: str


def _identity(value):
    _need(type(value) is StructuredStageIdentity and (
        value.backend, value.phase, value.tick, value.time
    ) == ("production", "primary_predictor", 0, 0.000125),
          "only the first reviewed Production primary predictor is supported")


def _manifest():
    raw=(Path(__file__).resolve().parents[1]/_PRIMARY_FILE).read_bytes()
    _need(_sha(raw)==_PRIMARY_IMAGE_SHA,"primary predictor block manifest differs")
    return json.loads(raw)


def load_primary_predictor(path, identity, *, expected_payload_sha256):
    """Verify and hydrate the exact retained-array candidate, without execution."""
    _identity(identity)
    with Path(path).open("rb") as stream:
        raw=stream.read(_MAX_PAYLOAD_BYTES+1)
    manifest=_manifest()
    _need(len(raw)<=_MAX_PAYLOAD_BYTES and _sha(raw)==expected_payload_sha256==manifest["npz_sha256"],
          "primary predictor NPZ digest differs")
    with np.load(BytesIO(raw),allow_pickle=False) as z:
        _need(len(z.files)==len(set(z.files)),"duplicate primary predictor block")
        values={k:z[k] for k in z.files}
    _verify_images(values,manifest["images"])
    inputs=_input(values)
    return PrimaryPredictor(identity,inputs,structured_stage_sha256(inputs,identity))


def _verified(candidate):
    _need(type(candidate) is PrimaryPredictor,"expected pin-checked primary predictor")
    _identity(candidate.identity)
    inputs=candidate._inputs
    _need(type(inputs) is cubic.ProductionInput and inputs.grid.tensor_fields is None,
          "primary predictor must own an unbound Production wall grid")
    _verify_images(_images(inputs),_manifest()["images"])
    _need(structured_stage_sha256(inputs,candidate.identity)==candidate.stage_sha256,
          "primary predictor stage identity drift")
    return inputs


def prepare_primary_predictor_wall(candidate):
    """One explicitly selected actual-wall call, no consumer or integration."""
    inputs=_verified(candidate)
    # The canonical outer-boundary path is a no-op on lattice walls; no
    # characteristic data are imported from the open-edge implementation.
    _radiation(_detached(inputs,np.ones(8)))
    wall=cubic.solve_production_cubic_wall(inputs)
    _need(type(wall) is cubic.ProductionWall and wall.inputs is inputs,
          "fresh primary wall belongs to another input")
    _radiation(_detached(inputs,wall.alpha))
    _verified(candidate)
    return wall


def primary_predictor_consumers(candidate, accepted_wall_bytes, *, expected_wall_sha256):
    """Use the accepted primary wall record for wall RHS then geometry, once each.

    Does not form the final mixed L2 blocks, perform integration, diagnose a
    completed step, refresh the lapse, or fall back to another backend.
    """
    inputs=_verified(candidate)
    wall=rebind_wall_record(inputs,candidate.identity,accepted_wall_bytes,
                           expected_sha256=expected_wall_sha256)
    _need(type(wall) is cubic.ProductionWall and wall.inputs is inputs and
          np.isfinite(wall.alpha).all() and np.all(wall.alpha>0) and
          cubic._face(wall.shape)==wall.actual_face_shape and
          float(1/wall.actual_face_shape)==wall.target_rate and
          (wall.target_rate*wall.shape).tobytes()==wall.alpha.tobytes() and
          float(cubic._face(wall.alpha))==wall.actual_face_lapse,
          "accepted primary predictor clock operands differ")
    stage=_detached(inputs,wall.alpha)
    alpha=stage.geometry.alpha
    _need(stage.grid is not inputs.grid and not np.shares_memory(alpha,wall.alpha),
          "primary predictor detached stage aliases saved operands")

    def check_lapse():
        _need(stage.geometry.alpha is alpha and alpha.tobytes()==wall.alpha.tobytes() and
              not np.any(stage.geometry.beta) and not np.any(stage.geometry.B) and
              stage.electromagnetic is None, "primary predictor lapse or scope changed")

    check_lapse()
    _radiation(stage)
    check_lapse()
    kernel=V55ProductionKernel()
    scalars,matter,derivatives=kernel._wall_rhs(stage)
    check_lapse()
    terms=kernel._geometry_stage_terms(stage.grid,stage.geometry,stage.scalars,stage.matter,None)
    check_lapse()
    _verified(candidate)
    return {"stage_sha256":candidate.stage_sha256,"wall_record_sha256":expected_wall_sha256,
            "actual_face_lapse":wall.actual_face_lapse,"projected_K_rate":wall.target_rate,
            "scalars":scalars,"matter":matter,"metric_derivatives":derivatives,"geometry":terms}
