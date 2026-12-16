"""Explicit two-process parity witness for one legacy step on the saved G4 slice."""
from dataclasses import asdict, dataclass
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from engine import lattice_wall as wall, production_kernel as native, v55_pirk_adapter
from tools.native_v1_runtime_preflight import inspect_runtime

BASELINE = "7ba7e3a6a0ac60054230f9d2e9b7a4db7140be94"
VENDOR = "d6052d605673ce9d82cdc99b0df79855fa2ea215"
G4_INITIAL = "95f948cfaf95abd388263e216bb4be8940f0a99d20796a5b136335d3cabed946"
DT = 2**-12
GEOMETRY = ("a", "b", "X", "alpha", "beta", "Aa", "K", "Lambda", "B")
SCALARS = ("S", "PS", "D", "PD", "phi", "Pi")
SPECIES = ("dm", "baryon", "radiation")
CONSERVED = ("rest", "energy_t", "momentum_r")
CLOCKS = ("t", "tau", "e_folds")
TRACE = {"step", "_solve_lapse_for_state", "_rhs", "_wall_rhs", "_geometry_stage_terms",
         "_apply_outer_boundary_for_state", "diagnostics"}
REQUIRED_TRACE = {"_solve_lapse_for_state", "_wall_rhs"}


@dataclass(frozen=True)
class ParityArm:
    head: str
    vendor: str
    runtime_sha256: str
    harness_sha256: str
    input_sha256: str
    dt_hex: str
    input_state: bytes
    retained_input: bytes
    accepted_state: bytes
    checkpoint: bytes
    trace: tuple[str, ...]


def prepare_input(npz: bytes):
    """Build the pinned detached G4 slice without running the initializer."""
    if type(npz) is not bytes or sha256(npz).hexdigest() != G4_INITIAL:
        raise ValueError("wrong G4 legacy checkpoint bytes")
    with np.load(BytesIO(npz), allow_pickle=False) as archive:
        arrays = {name: archive[name] for name in archive.files}
    g = wall.lattice_wall_grid(320, 40.0, clock="i")
    if (len(arrays) != 28 or not np.array_equal(g.centers, arrays["r"])
            or not np.all(arrays["dm_rest"] > 0)):
        raise ValueError("unsupported or empty legacy state")
    _, vacuum, _ = v55_pirk_adapter.vendor_modules()
    q = vacuum.VacuumState(**{k: arrays[k] for k in GEOMETRY})
    fields = native.ScalarFields(**{k: arrays[k] for k in SCALARS})
    matter = native.V55MatterState(*(
        native.ConservedSpecies(**{k: arrays[f"{species}_{k}"] for k in CONSERVED})
        for species in SPECIES
    ))
    # The archive restores a detached specimen with the constructor's metadata defaults.
    return native.ProductionState(wall.bind(g, q), q, fields, matter,
                                  **{k: float(arrays[k]) for k in CLOCKS})


def _state_bytes(state):
    grid = state.grid
    rows = [grid.centers, *[getattr(state.geometry, k) for k in GEOMETRY],
            *[getattr(state.scalars, k) for k in SCALARS]]
    for species in (state.matter.dark_matter, state.matter.baryons, state.matter.radiation):
        rows.extend(getattr(species, k) for k in CONSERVED)
    metadata = {
        "grid": (type(grid).__name__, grid.n, grid.dr, grid.r_max, grid.clock),
        "clocks": [float(getattr(state, k)).hex() for k in CLOCKS],
        "volume_reference": state.ln_proper_volume_initial,
        "cycle": [asdict(event) for event in state.cycle.events],
        "history": state.history,
        "handoffs": [asdict(point) for point in state.handoffs],
    }
    if state.electromagnetic is not None or state.matter.charged_dust is not None:
        raise ValueError("legacy G4 parity does not support an EM carrier")
    return json.dumps({"arrays": [(a.dtype.str, a.shape, a.tobytes().hex()) for a in rows],
                       "metadata": metadata}, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode()


def _attest(expected_head):
    root = Path(native.__file__).resolve().parents[1]
    vendor_path = root / "vendor/bb-palatini-unified-r0"

    def git(cwd, *args):
        return subprocess.check_output(["git", "-C", str(cwd), *args], text=True).strip()

    for folder, wanted in ((root, expected_head), (vendor_path, VENDOR)):
        if (git(folder, "rev-parse", "HEAD") != wanted
                or git(folder, "status", "--porcelain", "--untracked-files=all")):
            raise ValueError("legacy parity checkout or vendor differs from its pin")
    report = inspect_runtime("historical")
    if report["issues"] or report["status"] != "profile-matched":
        raise ValueError("legacy parity historical runtime preflight failed: " + repr(report["issues"]))
    for info in report["openblas"].values():
        info.pop("path")
    report["interpreter_sha256"] = sha256(Path(sys.executable).read_bytes()).hexdigest()
    return sha256(json.dumps(report, sort_keys=True).encode()).hexdigest()


def _step(kernel, state):
    trace = []

    def watch(frame, event, _):
        if event != "call":
            return
        module, name = frame.f_globals.get("__name__", ""), frame.f_code.co_name
        if module.startswith(("engine.sd_p4", "research.sd_p4_coupled")):
            raise AssertionError(f"legacy step entered P4 code: {module}.{name}")
        if module == native.__name__ and name in TRACE:
            trace.append(name)

    previous = sys.getprofile()
    if previous is not None:
        raise ValueError("run the legacy parity arm in a fresh, unprofiled process")
    sys.setprofile(watch)
    try:
        accepted = kernel.step(state, DT)
    finally:
        sys.setprofile(previous)
    if trace.count("step") != 1 or not REQUIRED_TRACE <= set(trace):
        raise AssertionError("legacy solve and step trace was vacuous")
    return accepted, tuple(trace)


def record(npz: bytes, *, expected_head: str, expected_runtime_sha256: str,
           enabled: bool = False) -> ParityArm:
    """Record one future arm at the approved exact head and runtime."""
    if enabled is not True:
        raise ValueError("explicit legacy stepping parity opt-in required")
    runtime = _attest(expected_head)
    if runtime != expected_runtime_sha256:
        raise ValueError("legacy parity runtime differs from its pinned fingerprint")
    state = prepare_input(npz)
    before = _state_bytes(state)
    kernel = native.V55ProductionKernel()
    with TemporaryDirectory() as directory:
        checkpoint = Path(directory) / "state.npz"
        kernel.checkpoint(state, checkpoint)
        if checkpoint.read_bytes() != npz or _state_bytes(state) != before:
            raise AssertionError("legacy replay input differs from the pinned specimen")
        accepted, trace = _step(kernel, state)
        if accepted.t != state.t + DT or len(accepted.history) != 1 or len(accepted.handoffs) != 1:
            raise AssertionError("legacy arm did not accept exactly one step")
        kernel.checkpoint(accepted, checkpoint)
        output = checkpoint.read_bytes()
    return ParityArm(expected_head, VENDOR, runtime, sha256(Path(__file__).read_bytes()).hexdigest(),
                     G4_INITIAL, DT.hex(), before, _state_bytes(state), _state_bytes(accepted),
                     output, trace)


def require_parity(baseline: ParityArm, candidate: ParityArm, *, expected_candidate_head: str):
    if ((baseline.head, candidate.head) != (BASELINE, expected_candidate_head)
            or candidate.head == BASELINE):
        raise ValueError("legacy parity arms have the wrong source pins")
    if baseline.vendor != VENDOR or baseline.input_sha256 != G4_INITIAL or baseline.dt_hex != DT.hex():
        raise ValueError("legacy parity baseline has the wrong vendor, input or timestep")
    if baseline.trace.count("step") != 1 or not REQUIRED_TRACE <= set(baseline.trace):
        raise ValueError("legacy parity baseline trace contains no accepted solver-backed step")
    for field in ("vendor", "runtime_sha256", "harness_sha256", "input_sha256", "dt_hex",
                  "input_state", "retained_input", "accepted_state", "checkpoint", "trace"):
        if getattr(baseline, field) != getattr(candidate, field):
            raise ValueError(f"legacy stepping parity mismatch: {field}")


_BYTE_FIELDS = ("input_state", "retained_input", "accepted_state", "checkpoint")


def encode_receipt(arm: ParityArm) -> bytes:
    payload = asdict(arm)
    for key in _BYTE_FIELDS:
        payload[key] = payload[key].hex()
    return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()


def decode_receipt(receipt: bytes) -> ParityArm:
    payload = json.loads(receipt)
    for key in _BYTE_FIELDS:
        payload[key] = bytes.fromhex(payload[key])
    payload["trace"] = tuple(payload["trace"])
    arm = ParityArm(**payload)
    if encode_receipt(arm) != receipt:
        raise ValueError("legacy parity receipt is not canonical")
    return arm
