"""Record the held direct wall trial only on a pinned checkout and runtime."""
from dataclasses import dataclass
from hashlib import sha1, sha256
from pathlib import Path
import subprocess
import sys

import numpy as np

from engine import production_kernel as native, v55_pirk_adapter

from . import legacy_step_parity as provenance, live_wall_stage as stage
from .held_entry_guard import HELD, PREFIXES

RESEARCH_IMPORTS = ("check_wall_bounded", "check_wall_direct_comparison", "check_wall_gate0",
                    "check_wall_stage", "checks_one_step", "one_step", "wall_midpoint", "wall_stage")
SOURCE_FILES = ("engine/lattice_wall.py", "engine/production_kernel.py", "engine/sd_p4_wall_install.py",
                "engine/sd_p4_zero_step.py", "engine/stress_energy.py", "engine/v55_matter.py",
                "engine/v55_pirk_adapter.py", "tools/native_v1_runtime_preflight.py")


@dataclass(frozen=True)
class PinnedWallTrial:
    head: str
    vendor: str
    runtime_sha256: str
    native_npz_sha256: str
    companion_sha256: str
    saved_checkpoint_sha256: str
    direct_calls: int
    dense_solves: int
    result: stage.WallLapseTrial


def _verify_blobs(root, paths):
    output = subprocess.check_output(["git", "-C", str(root), "ls-tree", "HEAD", "--", *paths], text=True)
    recorded = {}
    for line in output.splitlines():
        metadata, path = line.split("\t", 1)
        _, kind, digest = metadata.split()
        if kind == "blob":
            recorded[path] = digest
    for path in paths:
        data = (root / path).read_bytes()
        digest = sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        if recorded.get(path) != digest:
            raise ValueError(f"P4 trial operator blob differs from the pinned head: {path}")


def _profile(frame, counts, direct_code, dense_code):
    name = frame.f_code.co_name
    module = frame.f_globals.get("__name__", "")
    if frame.f_code is direct_code:
        counts[0] += 1
        if counts[0] != 1:
            raise AssertionError("P4 wall trial entered the direct solver twice")
    elif frame.f_code is dense_code:
        parent = frame.f_back
        while parent is not None and parent.f_code is not direct_code:
            parent = parent.f_back
        counts[1] += 1
        if parent is None or counts != [1, 1]:
            raise AssertionError("P4 dense solve was outside the sole direct call")
    elif name in HELD and module.startswith(PREFIXES):
        raise AssertionError(f"P4 held entry reached: {module}.{name}")


def record(bundle, saved, *, expected_head: str, expected_runtime_sha256: str,
           enabled: bool = False) -> PinnedWallTrial:
    if enabled is not True:
        raise ValueError("explicit pinned P4 wall receipt opt-in required")
    if sys.getprofile() is not None:
        raise ValueError("run the pinned wall trial in a fresh, unprofiled process")
    runtime = provenance._attest(expected_head)
    if runtime != expected_runtime_sha256:
        raise ValueError("P4 wall trial runtime differs from its pinned fingerprint")
    root = Path(native.__file__).resolve().parents[1]
    research = root / "research/sd_p4_coupled"
    vendor = root / "vendor/bb-palatini-unified-r0"
    vendor_files = tuple(Path(module.__file__).resolve() for module in v55_pirk_adapter.vendor_modules())
    if (Path(__file__).resolve().parent != research
            or any(Path(sys.modules[name].__file__).resolve() != research / (name + ".py")
                   for name in RESEARCH_IMPORTS)
            or any(not file.is_relative_to(vendor) for file in vendor_files)):
        raise ValueError("P4 trial operators differ from the pinned checkout")
    research_files = tuple(f"research/sd_p4_coupled/{name}.py" for name in
                           (*RESEARCH_IMPORTS, "saved_wall_source", "live_wall_stage",
                            "live_wall_receipt", "legacy_step_parity", "held_entry_guard"))
    _verify_blobs(root, (*SOURCE_FILES, *research_files))
    _verify_blobs(vendor, tuple(str(file.relative_to(vendor)) for file in vendor_files))

    input_hashes = tuple(sha256(p).hexdigest() for p in (bundle.native_npz, bundle.companion, saved))
    counts = [0, 0]
    direct_code = stage.reference.direct.__code__
    dense_code = np.linalg.solve.__wrapped__.__code__

    def guard(frame, event, _):
        if event == "call":
            _profile(frame, counts, direct_code, dense_code)

    sys.setprofile(guard)
    try:
        result = stage.condition_tick_one(bundle, saved, enabled=True)
    finally:
        sys.setprofile(None)
    if counts != [1, 1] or input_hashes != tuple(
            sha256(p).hexdigest() for p in (bundle.native_npz, bundle.companion, saved)):
        raise AssertionError("P4 wall solve count or original checkpoint bytes changed")
    return PinnedWallTrial(expected_head, provenance.VENDOR, runtime, *input_hashes, *counts, result)
