"""Engine-owned guarded V1 spatial evaluation, with no temporal advance.

The frozen homogeneous attempt remains the sole owner of guard ordering,
CMC evaluation, explicit reference-incoming flux and the attempt record.
"""
import hashlib
import json
import os
import platform
from pathlib import Path

import numpy as np
import scipy

from .native_v1_contract import V1AcceptedState, V1RunSpec, TICK_DT, FINAL_TICK

REFERENCE_SHA256 = "ff57708dc1e6b10b577ea225dcc35d10824105f63119ab3db46afbd70a5c15d3"
CHECKPOINT_SHA256 = "d83c71a7a4d9b50a65b4682af9f906145370ec35decb4f335afefe991eba446c"
CONTRACT_SHA256 = "8b38a442f71b950756a97456e75ca6c02988c16840cb602f731a4564084ddade"
POLICY = "V1-HOM-explicit-reference-incoming/v1"
# Frozen static-consolidation SHA256SUMS (all 18 native package files).
_PINS = (
    ("A8_certificate.json", "a3a967b162af5a8ca72b8abd817e4240ef955fd94caf5ea657373cda30ff5de8"),
    ("__init__.py", "3b36cc2f7d71c379f7127f645b48b87314a32958210970f6006c7dee7b63c6ff"),
    ("assembly.py", "60a1d7026296b22edfc611b86d9d46c2c07e8b1be237b44c65848e5515413a18"),
    ("basis.json", "eda15db0a55b6f1768228ab00f00b5ccd4c0dc98f1f44b78ff76834ee224c961"),
    ("candidate.py", "ea81ec297c1f021d3f8ae5a7d8e358a94eb85f7802ada460abdcabe68fadca6b"),
    ("common.py", "fb173a292a2d202f33152926eddec1cce256c10835cf0631e05536e21e7978d3"),
    ("composed.py", "a1c96b9cd9e224243f1a06356a304f099d6e51e14ffe27c9ab79706b2ff7179a"),
    ("geometry_core.py", "2c9b99bbc575a23927e3a65ae161577ad0ed105f9a4a2da62475dcfedb3523c7"),
    ("guards.py", "4265ea3fb3f23f42b981acd23e6e85eb2731d4e06827cafe3f6b7d9f6d715d43"),
    ("matter_source.py", "d27e482050303dd4ca837cbdb85d9bc7323bfcc37269f10b3d3280cc35edd9b1"),
    ("moments.json", "c143b2010d76c2e8552fa0834aef52df97d37f6195c9b35f0da75abf06c0f6eb"),
    ("moments.py", "cdf1756fe5a52097f7328adba535db65bdd8611fc2e5991fa884180278538612"),
    ("native_cmc.py", "7c00b6ec480a26a14f6d73d36cc828d0a7dde560bc83e51886c131870d34827c"),
    ("rate.py", "1c414deea0bde8696e8267051b38089c7671d200306d6474a1c753d1f69441c9"),
    ("scalar.py", "2cde5e2877316c76f2d279a92ca8f77e563abd40c9d2b77f45a65d33b8321c9b"),
    ("shared.py", "4ce86988e93e571737e3d51d730a0a3966a92eaafa95342a5ba103570b3599d6"),
    ("transport.py", "58a6bcffa64f368cc69068ba6802f29fe0e389d555e92ed7891a29fa62fa0705"),
    ("witness.py", "4aeff29fc9160020e22b55e8d2ee8c52b90870aeaa7d0d537de3e514d29a3224"),
)


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_source():
    """Check disk bytes, not a sandbox/security boundary against in-process edits."""
    root = Path(__file__).resolve().parent
    for relative, expected in (("native_v1_contract.py", CONTRACT_SHA256),
                               *((f"native_v1/{p}", h) for p, h in _PINS)):
        if _digest((root / relative).read_bytes()) != expected:
            raise ValueError(f"frozen source mismatch: {relative}")


def stage_half_tick(spec, tick, kind):
    """Pure schedule calculation only; no permission to execute later stages."""
    if type(spec) is not V1RunSpec:
        raise ValueError("explicit V1RunSpec required")
    spec = V1RunSpec(spec.resolution, spec.stride)
    if type(tick) is not int or not 0 <= tick <= FINAL_TICK or tick % spec.stride:
        raise ValueError("invalid accepted start tick")
    if kind == "initial" and tick == 0:
        return 0
    offsets = {"start": 0, "midpoint_predictor": spec.stride,
               "endpoint_candidate": 2 * spec.stride}
    if type(kind) is not str or kind not in offsets or tick + spec.stride > FINAL_TICK:
        raise ValueError("stage outside frozen schedule")
    return 2 * tick + offsets[kind]


def reference_sample(reference_bytes, half_tick):
    """Read the exact archived reference, never integrate or interpolate it."""
    if type(reference_bytes) is not bytes or _digest(reference_bytes) != REFERENCE_SHA256:
        raise ValueError("frozen reference hash mismatch")
    if type(half_tick) is not int or not 0 <= half_tick <= 2 * FINAL_TICK:
        raise ValueError("invalid reference half tick")
    ref = json.loads(reference_bytes)
    primary, tighter = (np.asarray(ref[k], dtype=np.float64) for k in ("primary", "tighter"))
    times = np.arange(2 * FINAL_TICK + 1) * (TICK_DT / 2)
    if (ref["status"] != "valid" or not np.array_equal(ref["times"], times)
            or primary.shape != (17, 13) or not np.all(np.isfinite(primary))
            or not np.array_equal(primary, tighter)
            or [(a["rtol"], a["atol"], a["status"], a["solver_success"]) for a in ref["attempts"]]
            != [(1e-12, 1e-14, "valid", True), (1e-13, 1e-15, "valid", True)]):
        raise ValueError("invalid archived reference contract")
    return primary[half_tick].copy()


def evaluate_initial(state, reference_bytes, output_directory):
    """One guarded t=0 rate evaluation; no accepted-state update or retry.

    The caller supplies a fresh directory (parent must exist). Interface
    rejection occurs before an attempt; guard failures retain the frozen row.
    """
    if type(state) is not V1AcceptedState or state.tick != 0:
        raise ValueError("I2a requires an initial accepted-state representation")
    half_tick = stage_half_tick(state.spec, state.tick, "initial")
    row, _, _ = _evaluate(state, half_tick, "initial", reference_bytes, output_directory)
    return row


def evaluate_stage(accepted, kind, reference_bytes, output_directory, *,
                   candidate=None, endpoint_incoming_z=None):
    """Evaluate one scheduled stage and return (record, rates, outgoing gauge).

    The caller owns the midpoint and endpoint physical candidates and supplies
    the extrapolated endpoint gauge. This function does not compose a step.
    """
    if type(accepted) is not V1AcceptedState:
        raise ValueError("stage evaluation requires an accepted start state")
    if type(kind) is not str or kind == "initial":
        raise ValueError("expected start, midpoint_predictor or endpoint_candidate")
    spec = accepted.spec
    half_tick = stage_half_tick(spec, accepted.tick, kind)

    if kind == "start":
        if candidate is not None or endpoint_incoming_z is not None:
            raise ValueError("start uses the accepted physical state and gauge")
        stage_input = accepted
    else:
        if type(candidate) is not tuple or len(candidate) != 3:
            raise ValueError("stage requires a (geometry, matter, scalars) candidate")
        if kind == "endpoint_candidate":
            if endpoint_incoming_z is None:
                raise ValueError("endpoint requires an explicit extrapolated incoming gauge")
            gauge = endpoint_incoming_z
        else:
            if endpoint_incoming_z is not None:
                raise ValueError("midpoint uses the accepted incoming gauge")
            gauge = accepted.packed_gauge
        # Reuse I1's detached representation checks for the proposed input.
        # The owning tick is the start tick, and the container never escapes.
        stage_input = V1AcceptedState(spec, accepted.tick, *candidate, gauge)
    return _evaluate(stage_input, half_tick, kind, reference_bytes, output_directory)


def _evaluate(state, half_tick, kind, reference_bytes, output_directory):
    spec = state.spec
    t = half_tick * (TICK_DT / 2)
    b = reference_sample(reference_bytes, half_tick)
    verify_source()
    environment = (platform.python_version(), np.__version__, scipy.__version__)
    if environment != ("3.13.5", "2.3.5", "1.17.0") or any(
            os.environ.get(k) != "1" for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")):
        raise ValueError("outside pinned V1 replay environment")
    from .native_v1 import guards as G, witness as D
    A = D.C.Integrated(spec.resolution)
    if (A.n, A.R, A.Y, A.lapse.dim + 2) != (spec.resolution, 1., 1., spec.gauge_shape[0]):
        raise ValueError("frozen assembly identity mismatch")
    x, z = state.kernel_input()
    before = D.R.snapshot(*x)
    zb, bb = z.tobytes(), b.tobytes()
    out = Path(output_directory)
    out.mkdir(exist_ok=False)
    row_path = out / f"{kind}.json"
    meta = dict(status="attempted", policy=POLICY, kind=kind, half_tick=half_tick,
                t=t, resolution=spec.resolution, stride=spec.stride, radius=spec.radius,
                reference_sha256=REFERENCE_SHA256, checkpoint_sha256=CHECKPOINT_SHA256,
                contract_sha256=CONTRACT_SHA256, native_sha256=dict(_PINS), input_digest=before,
                environment=dict(zip(("python", "numpy", "scipy"), environment)),
                threads={k: os.environ[k] for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")})
    G.write(out / "binding.json", meta)
    try:
        rate, zout = G.attempt(D, A, x, z, t, b, row_path, kind)
        row = json.loads(row_path.read_text())
        x2, z2 = state.kernel_input()
        if (row["status"] != "valid" or row["kind"] != kind or row["t"] != t
                or row["input_digest"] != before
                or row["reference"] != b.tolist() or row["incoming_z"] != z.tolist()
                or row["geometry_boundary"] != 0. or row["same_incoming_cmc_max"] != 0.
                or row["scalar_flux"] != rate["weak"]["boundary_flux"]
                or row["rate"] != G.clean(rate) or row["pre_solved_z"] != zout.tolist()
                or D.R.snapshot(*x) != before or D.R.snapshot(*x2) != before
                or z.tobytes() != zb or z2.tobytes() != zb or b.tobytes() != bb):
            raise ValueError(f"{kind} evaluation readback mismatch")
        meta.update(status="valid", record_sha256=_digest(row_path.read_bytes()))
        G.write(out / "binding.json", meta)
        return row, rate, zout
    except Exception as exc:
        meta.update(status="failed", error=type(exc).__name__ + ": " + str(exc))
        G.write(out / "binding.json", meta)
        raise
