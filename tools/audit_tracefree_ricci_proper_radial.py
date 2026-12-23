#!/usr/bin/env python3
"""Independent proper-radial Ricci / direct-D2 Hessian cross-check at actual PIRK L2 inputs.

This diagnostic captures the exact a,b,X,Lambda,alpha arrays at the four real
production L2 stage calls while preserving all wrapped production return values.
It computes a second curvature route from proper radial distance and areal radius,
which does not use the evolved Lambda curvature expression. A direct-D2 lapse
Hessian is independently assembled and compared with the captured vendor term.
No production, vendor, physics, gauge, or campaign parameter is edited.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import math
import os

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

SOURCE_COMMIT = os.environ.get("SOURCE_COMMIT", "e6b501fb19c4f2e21ad9c655662840a3d2582d54")
SOURCE_KERNEL_BLOB = os.environ.get("SOURCE_KERNEL_BLOB", "9685e76bb5a6f26d6bf383e240de24f37523f265")
VENDOR_COMMIT = os.environ.get("VENDOR_COMMIT", "d6052d605673ce9d82cdc99b0df79855fa2ea215")
SOURCE_BLOBS = {
    "engine/production_kernel.py": "9685e76bb5a6f26d6bf383e240de24f37523f265",
    "engine/matter_system.py": "e52a117690253ddad7b24d116145a65474a351d2",
    "engine/matter_rhs.py": "f41180efbcff2c72cf36477a765318ab539fac80",
    "engine/scalar_system.py": "ffc119b1a6f2d495d972323901f76a85783b0a1b",
    "engine/v55_matter.py": "0ee3c51fac7dc46c63feba2747a750542bcee3d0",
    "engine/v55_pirk_adapter.py": "eeee0492d80889d70e52b0946563eee5054c0f11",
    "engine/cmc_gauge.py": "7b49b5751abebd4faf0130208032cd2080b71f64",
    "engine/v55_initial.py": "7db2e1a10cf16fb40e4221b0df504fdf39aae611",
    "engine/stress_energy.py": "ac3e7518c62bb72e2218a61489fa486bb787809f",
    "engine/valencia.py": "03ed86398f424c03d9d6a3e646da9222a34fac5c",
    "engine/worldtube.py": "aea19090cb0fd2ebe5481a8b7af0d26f119a9ad6",
}
NATIVE_CANDIDATE_PATHS = frozenset({
    "engine/native_geometry/__init__.py",
    "engine/native_geometry/constraints.py",
    "engine/native_geometry/geometry.py",
    "engine/native_geometry/operators.py",
    "engine/native_geometry/evolution.py",
})

# Owner-authorized, exact-blob exception for the first bounded CMC runtime seam.
# Historical SOURCE_BLOBS remain immutable and are checked against SOURCE_COMMIT.
# Only these exact head blobs may replace the historical head copy; any further
# production edit changes the blob and fails closed until separately authorized.
AUTHORIZED_RUNTIME_HEAD_BLOBS = {
    "engine/production_kernel.py": "cc4ae0f58dd5df4e05f596f6e677526586956f26",
    "engine/v55_pirk_adapter.py": "be28ceea63fa1b59efc5cc5c460b9df19ae1cbc3",
}
# Additive exact-blob authorization for the bounded Lane B source transition.
AUTHORIZED_LANE_B_HEAD_BLOBS = {
    "engine/matter_system.py": "0969f4d996e4f8e0fc5b70a7dff147f024907302",
    "engine/matter_rhs.py": "0153c232ee15b5a9d3dbac37ea858e4d2d730011",
    "engine/scalar_system.py": "e2c2dae9a016b4d6454cf74a9eae8b0167d5733d",
    "engine/production_kernel.py": "1720615628a98a8d7cfc9fcadcc984fe28c88be1",
}

# Exact-blob authorization for the CMC lapse centre-row repair (Issue #4): the
# first row of the banded CMC solve uses the even parity ghost instead of
# alpha[0] - alpha[1] = 0. Evidence: results/issue4-gate-c-centre-lapse-defect-2026-11-08
# and results/cmc-centre-row-repair-evolution-2026-11-08 on the Issue #4 research line.
AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS = {
    "engine/cmc_gauge.py": "c56c077e1fe339bb0699b79d71d407f26dcb3475",
}


# Exact-blob authorization for the initializer origin-quadrature repair (Issue #4):
# the areal reconstruction's cumulative integral is fourth order at the origin, which
# removes a resolution-independent centre Hamiltonian violation in the initial data.
AUTHORIZED_INITIALIZER_ORIGIN_HEAD_BLOBS = {
    "engine/v55_initial.py": "75e5f2cb7794520ad7d278e17496b9c03fbf635e",
}

# Exact-blob authorization for the Misner-Sharp ledger shift term: engine/worldtube.py gains
# misner_sharp_shift_flux and production diagnostics report flux_shift (exactly zero for the
# beta = 0 CMC branch). No evolution change.
AUTHORIZED_LEDGER_SHIFT_HEAD_BLOBS = {
    "engine/production_kernel.py": "216ba0a4fbfe2590bf704cae3ddc801dc8655ae0",
    "engine/worldtube.py": "c263a786b2057f4a427243899ae507e8a0c0c8c5",
}

# Exact-blob authorization for the GEAR-67 S-D quartic made explicit: SD_QUARTIC_LAMBDA = 0.0 in
# engine/scalar_system.py (production unchanged, bit-identical) and the matching initializer term in
# engine/v55_initial.py, active only for research lambda > 0.
AUTHORIZED_SD_QUARTIC_HEAD_BLOBS = {
    "engine/scalar_system.py": "9c5ca6ee296315c1f631bababdd2964b6edc9fde",
    "engine/v55_initial.py": "d127e1f8ff4213eed1eb3369b0f16b66a5e203c7",
}

# Exact-blob authorization for the shared model constants (gap #2, Nov 14 2026): V0, the potential's slope,
# the hand floor, beta_dm and kappa are defined once in engine/model_constants.py and imported by
# engine/scalar_system.py and engine/production_kernel.py (and engine/cosmos.py, off-audit below). Values unchanged;
# production bit-identical.
AUTHORIZED_SHARED_CONSTANTS_HEAD_BLOBS = {
    "engine/scalar_system.py": "9898f75a418456b54fa0255a9ca3873ef39af0bc",
    "engine/production_kernel.py": "8c77065e64ef14e50e7fd08e2a8cc165d58e055d",
}

# Exact-blob authorization for the hand-floor removal step 2 (Nov 16 2026, for Jeremiah's review): the derived coupled
# floor replaces the hand floor (D_POT = 0), lambda on (matched today, a ruler), the GEAR-91 coupling in the scalar RHS
# and stress projection, and the background-only default start ("no structure placed"). The old path is kept as the
# labelled reference (engine.scalar_system.hand_floor_reference()), bit-identical; this audit runs on it.
AUTHORIZED_HAND_FLOOR_STEP2_HEAD_BLOBS = {
    "engine/scalar_system.py": "01a440955ccacf9a89bd0d68cec08c984216e9e8",
    "engine/production_kernel.py": "21e40c004938353e9b43bdbc9abf943f1deb5eef",
    "engine/v55_initial.py": "80e73e07916be87cc09abc017c3e16ed45525dc8",
}

# Exact-blob authorization for the zero-flux (lattice-wall) closure (HANDOFF Nov 15 (3) task 2, Nov 16 2026, for
# Jeremiah's review): the kernel threads the wall (engine/lattice_wall.py) through the grid the state carries; production's
# default start (an expanding run) gets the wall, labelled "identical neighbours, in step: one-stone simplification". The
# open edge is unchanged and bit-identical; this audit runs on the reference path, which keeps the open edge.
# Re-authorised by the wall follow-up (Nov 16 2026): the fluids-clock-rate diagnostic and the N/A boundary-flux
# mismatch on the wall (diagnostics only; no evolution change).
AUTHORIZED_LATTICE_WALL_HEAD_BLOBS = {
    "engine/production_kernel.py": "2d9a085667b2ef4adc96e32b6d57dbd610ee0eef",
}

# Exact-blob authorization for the pocket fixtures on the lattice wall by default (Nov 16 2026, for Jeremiah's review;
# "Pocket fixtures on the wall: yes, as a separate later step. Their pinned data changes, so it should be its own labelled
# change"): the default-edge choice in production_kernel.py now gives the wall to the two labelled pocket fixtures as well
# as to the background start; v55_initial.py carries the label in its docstring only. The fixtures' open edge (by name) and
# the hand-floor reference are bit-identical; this audit runs on the reference path, which keeps the open edge.
AUTHORIZED_POCKET_FIXTURES_WALL_HEAD_BLOBS = {
    "engine/production_kernel.py": "4e6029eb5a7c12a9e905f27a17625325d9ed09ed",
    "engine/v55_initial.py": "9f8b2a038ebd53d1a6e18f0482dba99f4363e1e8",
}


# Exact-blob authorization for "the split follows phi" (Nov 17 2026, Jeremiah's decisions on PR #508; for his review): the
# kernel's dust is S-D matter, one transported density whose coupling to phi is beta_eff(phi) = BETA_DM f_D(phi) per cell
# (f_D derived, D_r's share today Read). scalar_system.py: the switch, dark_matter_coupling, dark_matter_parts and the
# labelled reference imported_dust_reference() (hand_floor_reference() implies it); production_kernel.py: passes
# beta_eff(phi) on both edges; matter_system.py: accepts a per-cell beta. The references are bit-identical; this audit runs
# on hand_floor_reference(), which keeps the imported dust.
AUTHORIZED_SD_SPLIT_FOLLOWS_PHI_HEAD_BLOBS = {
    "engine/scalar_system.py": "503efcf9f9a4189ea39d234d57e110c6a748ae6a",
    "engine/production_kernel.py": "94473996b6c3f6f9bebc25270df4f56a291ed181",
    "engine/matter_system.py": "6f23d05433de7a31581b8ac0c6eef2a745906c54",
}
# Exact-blob authorization for the windowed fluid reconstruction (Nov 17 2026, for Jeremiah's review): matter_system.py's
# _reconstructed_primitive reconstructs on cells i-1..i+1 instead of converting the whole primitive list per face
# (O(N^2) per step). Bit-identical (tests/test_reconstruction_window_identity.py).
AUTHORIZED_RECONSTRUCTION_WINDOW_HEAD_BLOBS = {
    "engine/matter_system.py": "30995d2a879b9131b38e644bb83d9295bd2b9a0a",
}


# Exact-blob authorization for the signed scalar momentum source in PR #572.
AUTHORIZED_SIGNED_SCALAR_MOMENTUM_HEAD_BLOBS = {
    "engine/scalar_system.py": "fdfe3003142eadd53d6736e9447cf294c6276f63",
    "engine/v55_initial.py": "2f128586425468acd165a25c2a7c68387895542c",
}


# Exact-blob authorization for the supplied-slice entry in PR #574.
AUTHORIZED_W1_SUPPLIED_SLICE_HEAD_BLOBS = {
    "engine/v55_initial.py": "f1bb4a4c025bdea0e2c9b701d77f90009053aeb1",
    "engine/production_kernel.py": "7adc5d03ca7124c5fc3919d2b27da9c17786ccca",
}


# Exact-blob authorization for the opt-in eight-node areal rule in PR #575.
AUTHORIZED_EIGHT_NODE_AREAL_HEAD_BLOBS = {
    "engine/v55_initial.py": "d613ab44efa6919c6de208a45ac0c2ee8559d25a",
    "engine/production_kernel.py": "849014d34c532b1f142def2b9b30ae02809e81d7",
}


# Exact-blob authorization for the cell volume e-fold readout (GEAR G-1, PR #621). Owner authorization Dec 7 2026, his
# words "Push it" to adding these pins: production_kernel.py adds lapse_mean_proper, H_cell, ln_proper_volume and
# volume_efolds to the diagnostics row (readout only; the evolution is unchanged).
AUTHORIZED_G1_VOLUME_READOUT_HEAD_BLOBS = {
    "engine/production_kernel.py": "5f090312d8739ca77ab694a0ae23f6727f3c47f7",
}


# PR #633: owner-authorized worldtube wall readout, only at the reviewed blob.
AUTHORIZED_WORLDTUBE_WALL_HEAD_BLOBS = {
    "engine/worldtube.py": "7dd7ff8ee052156efd6223d2af63070ef7538ab2",
}


# PR #634: owner-approved N8 prepared endpoint only, pinned to reviewed blobs.
AUTHORIZED_N8_HEAD_BLOBS = {"engine/production_kernel.py": "9854eabc594d5c2bf4db909c4791e0cc8339cb15"}


# P4 Step 2: exact frozen zero-step adapter and three explicit consumer seams.
# Historical source blobs and default runtime routing are unchanged.
AUTHORIZED_P4_ZERO_STEP_HEAD_BLOBS = {
    "engine/sd_p4_zero_step.py": "65dddcf0f94f072770f1d7ec88158b8f589a7222",
    "engine/scalar_system.py": "26f908fce2623f2bd239670da3e5b4fd3dd27492",
    "engine/v55_matter.py": "b54f30923c0815c89a2a982ac49b129a5cddca97",
    "engine/v55_pirk_adapter.py": "2d37b7e4f2661632b5faa21247ccf94ecd014586",
}


# Exact frozen P4 stage source and dormant CMC/stress consumer heads.
AUTHORIZED_P4_STAGE_CONSUMER_HEAD_BLOBS = {
    "engine/cmc_gauge.py": "41079b97f44a4366ef1fc06e3511a0604d91dd44",
    "engine/stress_energy.py": "c28aeb13dbe6d3ceaa0c6b3b0d5f793b96ead112",
    "engine/sd_p4_stage_source.py": "571d9f07f5877d5bdf6c77a425388a9e4c607c5e",
}


# Exact opt-in P4 native no-step caller, preserving historical pins.
AUTHORIZED_P4_NATIVE_CALLER_HEAD_BLOBS = {
    "engine/production_kernel.py": "b6853ab6c0c0b4f9b1e22e6760fd340fa6c5832f",
    "engine/sd_p4_stage_source.py": "62935d0de5ba2ac45bf44b03c13236c98576f8cc",
}

# F32 opt-in shell measure for dust, off by default (bridge until Native V1). Exact blobs only.
AUTHORIZED_DUST_SHELL_HEAD_BLOBS = {
    "engine/production_kernel.py": "a7c4852fb724ce6d7086706d3b377298a074ad30",
    "engine/dust_shell.py": "504f468b6033b4e4df2ffb3ba68fa35c36aeab91",
}


def _authorized_head_blobs(path: str) -> set[str]:
    return {
        blob for blob in (
            AUTHORIZED_RUNTIME_HEAD_BLOBS.get(path),
            AUTHORIZED_LANE_B_HEAD_BLOBS.get(path),
            AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS.get(path),
            AUTHORIZED_INITIALIZER_ORIGIN_HEAD_BLOBS.get(path),
            AUTHORIZED_LEDGER_SHIFT_HEAD_BLOBS.get(path),
            AUTHORIZED_WORLDTUBE_WALL_HEAD_BLOBS.get(path),
            AUTHORIZED_QUARTIC_WALL_HEAD_BLOBS.get(path),
            AUTHORIZED_SD_QUARTIC_HEAD_BLOBS.get(path),
            AUTHORIZED_SHARED_CONSTANTS_HEAD_BLOBS.get(path),
            AUTHORIZED_HAND_FLOOR_STEP2_HEAD_BLOBS.get(path),
            AUTHORIZED_LATTICE_WALL_HEAD_BLOBS.get(path),
            AUTHORIZED_POCKET_FIXTURES_WALL_HEAD_BLOBS.get(path),
            AUTHORIZED_SD_SPLIT_FOLLOWS_PHI_HEAD_BLOBS.get(path),
            AUTHORIZED_RECONSTRUCTION_WINDOW_HEAD_BLOBS.get(path),
            AUTHORIZED_SIGNED_SCALAR_MOMENTUM_HEAD_BLOBS.get(path),
            AUTHORIZED_W1_SUPPLIED_SLICE_HEAD_BLOBS.get(path),
            AUTHORIZED_EIGHT_NODE_AREAL_HEAD_BLOBS.get(path),
            AUTHORIZED_N8_HEAD_BLOBS.get(path),
            AUTHORIZED_G1_VOLUME_READOUT_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_ZERO_STEP_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_STAGE_CONSUMER_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_NATIVE_CALLER_HEAD_BLOBS.get(path),
            AUTHORIZED_DUST_SHELL_HEAD_BLOBS.get(path),
        ) if blob is not None
    }
AUTHORIZED_RUNTIME_PATHS = (
    frozenset(AUTHORIZED_RUNTIME_HEAD_BLOBS)
    | frozenset(AUTHORIZED_LANE_B_HEAD_BLOBS)
    | frozenset(AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS)
    | frozenset(AUTHORIZED_INITIALIZER_ORIGIN_HEAD_BLOBS)
    | frozenset(AUTHORIZED_LEDGER_SHIFT_HEAD_BLOBS)
    | frozenset(AUTHORIZED_WORLDTUBE_WALL_HEAD_BLOBS)
    | frozenset(AUTHORIZED_SD_QUARTIC_HEAD_BLOBS)
    | frozenset(AUTHORIZED_SHARED_CONSTANTS_HEAD_BLOBS)
    | frozenset(AUTHORIZED_HAND_FLOOR_STEP2_HEAD_BLOBS)
    | frozenset(AUTHORIZED_LATTICE_WALL_HEAD_BLOBS)
    | frozenset(AUTHORIZED_POCKET_FIXTURES_WALL_HEAD_BLOBS)
    | frozenset(AUTHORIZED_SD_SPLIT_FOLLOWS_PHI_HEAD_BLOBS)
    | frozenset(AUTHORIZED_RECONSTRUCTION_WINDOW_HEAD_BLOBS)
    | frozenset(AUTHORIZED_SIGNED_SCALAR_MOMENTUM_HEAD_BLOBS)
    | frozenset(AUTHORIZED_W1_SUPPLIED_SLICE_HEAD_BLOBS)
    | frozenset(AUTHORIZED_EIGHT_NODE_AREAL_HEAD_BLOBS)
    | frozenset(AUTHORIZED_G1_VOLUME_READOUT_HEAD_BLOBS)
)

RESOLUTIONS = (40, 60, 80, 120, 160)
R_MAX = 80.0
CFL = 0.03
FIXED_RADII = (2.0, 3.0, 5.0, 8.0)
STAGE_NAMES = (
    "initial_rhs",
    "explicit_predictor_rhs",
    "primary_predictor_rhs",
    "final_implicit_l2_rhs",
)
OUT = Path("results/tracefree-ricci-proper-radial-2026-10-15")


def _git(*args: str) -> str:
    return subprocess.check_output(["git", *args], text=True).strip()




# Engine files outside this audit's runtime set changed by a reviewed repair, authorized as one
# exact head blob each. engine/local.py: provenance-only since DECISION-map-row-5 (Nov 11 2026); earlier the GEAR-63/65
# barrier provenance docstring (#441) and the GEAR-67
# lambda guard (#457: local_rhs refuses SD_QUARTIC_LAMBDA != 0). engine/true_cmc_reference.py: even-ghost CMC centre row, the same repair
# as engine/cmc_gauge.py (#436). engine/coupled_engine.py and engine/bidirectional_production.py:
# thin drivers over V55ProductionKernel replacing their reference-stack evolution (bidirectional_production
# re-authorized for the ledger shift term). engine/worldtube.py: Misner-Sharp shift-flux helper. engine/run_controls.py:
# labels the reduced lane provenance-only (row-5 decision). This audit
# imports none of them.
# Owner authorization 2026-11-27, PR #614: the 18 exact native V1 static
# package blobs at transfer b49cb497 are off-audit only; any drift is rejected.
# Owner authorization 2026-11-28, PR #614: exact I1 contract only.
# SHA256 8b38a442f71b950756a97456e75ca6c02988c16840cb602f731a4564084ddade; independently reviewed at 54467ea.
# Owner authorization 2026-11-30, PR #614: exact independently reviewed I2b adapter only.
# SHA256 eb8e6c9b24723c3ad180ac68787e33dbdfb68289df09eee39a2fda4d851b0b56; no namespace authorization.
# Owner authorization 2026-11-30: exact reviewed I3 step driver only.
# Owner authorization 2026-11-30: exact reviewed I4 checkpoint module only.
# SHA256 e7c05e5c9c498977178463553e7229115f765f282821e1fcf063f6c1108b2b35; no namespace authorization.
# Owner authorization 2026-11-30: exact reviewed I5 research runner only.
# SHA256 332e7d78b3363eaced10329ef19a204fddc0f2009551578dff50690e9e4f6b6e; no namespace authorization.
AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS = {
    # Owner-authorized P3 homogeneous opt-in, Dec 14 2026. No live caller wiring.
    "engine/sd_populations.py": "88bc44071f492b67350e7aac897b8c5c3a67b849",
    # PR #634: owner-approved N8 prepared endpoint only, pinned to reviewed blobs.
    "engine/structured_cubic_wall.py": "9a2c418f1070592665e04a904792844239747d38",
    "engine/structured_production_acceptance.py": "b6f2185b1346a4945f1c66cda683203bb1cd2e80",
    "engine/structured_production_predictor.py": "551c0c26df59f621c0c0a601c7ac6141b9c3a8ea",
    "engine/structured_production_primary.py": "9e52739f9f441bb06c27a62078ac9fdb5755c091",
    "engine/structured_stage_identity.py": "5944585b69352f23cdb72cbea9a88729ee3f84a3",
    "engine/native_v1_research_runner.py": "0297097118e31225a65cb1aae26267296390ae15",
    "engine/native_v1_checkpoint.py": "0a43ab56804a085d760361a7c9a83837ac28ee12",
    "engine/native_v1_step.py": "e7ea1e11f501d778493c1c8a342ea1ce230563fe",
    "engine/native_v1_adapter.py": "f746c33b02901515d04f74bb429f65b1776ec5df",
    "engine/native_v1_contract.py": "8285e5b9bb675d81298afe32f0b3903af0610768",
    "engine/native_v1/A8_certificate.json": "db321ab97c5ce2a3862d6d4d82fc95ddf784fe39",
    "engine/native_v1/__init__.py": "e92392063b095d3943db4348a07501fc0d9d450a",
    "engine/native_v1/assembly.py": "128cc7e34a627a4eb76ce4a0250003a16332fd04",
    "engine/native_v1/basis.json": "a7f3ff76a30ff48fd7e6db2c7442d324d064a925",
    "engine/native_v1/candidate.py": "329cbe565577dfb73fdc8cbd68f2d641473c2321",
    "engine/native_v1/common.py": "166a36909a5c6678a89cd31c5c9d8d1a9b29ed4d",
    "engine/native_v1/composed.py": "eab539787091cd9854561452dd647afa92f2dfe6",
    "engine/native_v1/geometry_core.py": "e342dd4557b8811809affc08e7d6d803db3a8141",
    "engine/native_v1/guards.py": "400c442a874df051e4314e21a0908220f270c52a",
    "engine/native_v1/matter_source.py": "9552989fb275f53e3d7fb618ba83b4a333b42608",
    "engine/native_v1/moments.json": "c4ed26c989003ad12c0701caa87953d34392a785",
    "engine/native_v1/moments.py": "30fe1d4f9a5689af0c6547844736f5e9596216b3",
    "engine/native_v1/native_cmc.py": "51ec81c179d100d2accc0d5fae455816285ba410",
    "engine/native_v1/rate.py": "f029289e9e3a39a17dd595b084bd7a9d802149e8",
    "engine/native_v1/scalar.py": "ae232c6ce19130f8ba0552daa2a372ac6376317b",
    "engine/native_v1/shared.py": "e1b58b3332c5c1490c0a712f6b8202ceda46fa85",
    "engine/native_v1/transport.py": "e6eab0f4519053f9c79ea922560a8633715a9263",
    "engine/native_v1/witness.py": "409b227467c23cec7c090407f43c279dbbb29d9b",
    "engine/local.py": "421ab84c1e67b815f0573958cab63939c7fca78f",
    "engine/true_cmc_reference.py": "5cbac98225ce711dab80e5db97672012885fe47c",
    "engine/coupled_engine.py": "4fd5def0a84db375a06c09170a0618c070fdd122",
    "engine/bidirectional_production.py": "21e55a57f2029713225cce9b590db57817d4e4f1",
    "engine/worldtube.py": "c263a786b2057f4a427243899ae507e8a0c0c8c5",
    # Hand-floor removal step 2 (Nov 16 2026): the provenance local lane runs on the reference path.
    "engine/run_controls.py": "c553a80d027d923434356ca37bdfe239c5c672ff",
    # Shared model constants (gap #2): the one copy, and the COSMOS lane's defaults read from it.
    # Re-authorized for the hand-floor removal step 2 (Nov 16 2026): lambda, beta_D and the coupled floor.
    # Re-authorized for the dark-matter replacement (Nov 16 2026): S-D matter in two parts in the COSMOS lane (f_D Read),
    # nine-slot state; run_controls.py's control state follows. Before: run_controls.py e1237ba6, model_constants.py
    # ae93e694, cosmos.py 0475446f.
    # Re-authorized for "the split follows phi" (Nov 17 2026): f_D(phi) derived (sd_matter_coupled_fraction), the lane's
    # exchange Gamma, FIXED_SPLIT_REFERENCE_PARAMS. Before: model_constants.py 65abb102, cosmos.py 7f7ca759.
    "engine/model_constants.py": "decb3395d2280e8f40be48ab5eb96693bc30cfd6",
    "engine/cosmos.py": "b3167ec972fa9b2511720ed87eb31bd77eda99ec",
    # Zero-flux (lattice-wall) closure (Nov 16 2026): new module. Unlike the files above it IS imported by this audit
    # (through engine/production_kernel.py), but not exercised: the audit runs on the reference path, open edge.
    # Re-authorized for the pocket fixtures on the wall (Nov 16 2026): EXPANDING_STRUCTURES, POCKET_FIXTURE_WALL_LABEL
    # and docstrings; the wall's evolution unchanged.
    "engine/lattice_wall.py": "a3becc6332d384eab3af662ba82d01512e6213e7",
    # Rate-aware production step (GEAR G-8, PR #622). Owner authorization Dec 6 2026, in his words: "I authorize
    # engine/adaptive_step.py at ac7276fe..., engine/campaign.py at 362f24ef... (unchanged), engine/run_production.py
    # at 51b81bac..., the step limit on at 0.05, and you can merge." Exact blobs only; not imported by this audit.
    "engine/adaptive_step.py": "ac7276fe64a72f6a98174a591fddcf5b3aefc7ad",
    "engine/campaign.py": "362f24ef06af06cf16371c6aafc86c7427355720",
    # Cell volume e-fold readout (GEAR G-1, PR #621). Owner authorization Dec 7 2026, his words "Push it" to adding these
    # pins. run_production.py moves from #622's 51b81bac to 39a917ab (#622's step limit plus #621's volume_reference
    # block in ledgers.json); cosmology_observables.py adds the readout helpers. Exact blobs only.
    "engine/run_production.py": "39a917ab1d393771185f6d737f06dd0da49dca05",
    "engine/cosmology_observables.py": "ffd6238d6999012781f345a02e58641294e566ca",
}


# Owner-authorized rational quartic table (2026-12-12 UTC).
# The Ricci reference uses the open edge. Ordinary wall trajectories can change.
AUTHORIZED_QUARTIC_WALL_HEAD_BLOBS = {
    "engine/lattice_wall.py": "35a4091fbf3a4dbed9a62b7ff88fa435b06c9e26",
}


# Bounded, opt-in P3 node caller; not part of the frozen Ricci run.
AUTHORIZED_P3_NODE_CALLER_HEAD_BLOBS = {
    "engine/sd_populations.py": "6875b6118e6fec5723a7fc83d3ce137eaa55bc04",
    "engine/sd_held_node.py": "76b3605b54ad2a3fea5fdac0231f2edcb37fa266",
    "engine/cosmos_lane_run.py": "3f6e4a232dbad7516e60ef703be370f226cb6807",
}


# Explicit P4 frozen-interior stepper, outside the archived Ricci path.
AUTHORIZED_P4_FROZEN_STEPPER_HEAD_BLOBS = {
    "engine/sd_p4_step.py": "f567dc715a96ad6e9a5046150f7a3956df36857a",
    "engine/sd_p4_force_step.py": "91fd79b31f2e795d24c415e70077a52607a5e30c",
    "engine/sd_p4_centre_step.py": "4fd7452afdb190d5ba555b7596115b2d195c80af",
    "engine/sd_p4_open_step.py": "12879d71fe78b52c9f09dc767a7bbebb4fd22eb1",
    "engine/sd_p4_matched_step.py": "b01cfe8fbbc3b7307c85e0b767a3ac4211e8934c",
    "engine/sd_p4_gradient_step.py": "ca0c26c8a1535654a39a00eb55e56a0b9cf8a683",
}


# R3 saved-wall install and checkpoint sibling, outside the frozen Ricci path.
AUTHORIZED_P4_WALL_INSTALL_HEAD_BLOBS = {
    "engine/sd_p4_wall_install.py": "f14d82c451a8977e4d8be3f71e81573d86bcc87e",
}


# F6 reflecting scalar field producer, observer and wall posting: default-off, exact blobs only.
AUTHORIZED_P4_REFLECTING_FIELD_HEAD_BLOBS = {
    "engine/sd_p4_field_source.py": "03ed1a5aa7759b6decee32773cd56c084949db4d",
    "engine/sd_p4_field_observer.py": "fae974c3a0daf11be7a612cb1475729a98f705f8",
    "engine/sd_p4_scalar_wall.py": "bcb01991846a64ebbf058916c3011fa57f034996",
    "engine/sd_p4_coupled_step.py": "58600f50471a449e2399aedf78b0dd5835fec429",
    "engine/sd_p4_coupled_restart.py": "1fdd37e17b044a3d1597e4c0770c21d016d60e2e",
}


# F23 constrained step and its CB2 operator: default-off, no caller, exact blobs only.
AUTHORIZED_P4_CONSTRAINED_STEP_HEAD_BLOBS = {
    "engine/sd_p4_constrained_step.py": "7bc766b7e95f43893829703bfa6987d9d9aacf1f",
    "engine/sd_p4_weak_shift/__init__.py": "2876ea30b70c0bcc61e5f0af1e4c050f7a1c461a",
    "engine/sd_p4_weak_shift/action.py": "de1968846e858c2c5a4209d7bdcbe6bdad21a948",
    "engine/sd_p4_weak_shift/geometry_solver.py": "c4887b779c31063722b243c9c82654dc71e7d04a",
    "engine/sd_p4_weak_shift/scaling_proposal.py": "969cbfe856119b1cde396dd7e5fb97ed5eb324a1",
    "engine/sd_p4_weak_shift/shift_proposal.py": "3fddda221817497e1b925366e4e61165875f3718",
    "engine/sd_p4_weak_shift/wall_ops.py": "3abd71d0ef6d40b29e3bb1a9b6315b0b8f64ab96",
    "engine/sd_p4_weak_shift/wall_ops5.py": "5bb9963d686bf8cfe9eec471caf5df181b315dda",
    "engine/sd_p4_weak_shift/wall_solved.py": "952d5724f72d220886e837a65944a2f712917dff",
}


# F20 packet step on the F23 constrained step, and the same with phi moving: default-off, no caller, exact blobs only.
AUTHORIZED_P4_PACKET_STEP_HEAD_BLOBS = {
    "engine/sd_p4_packet_step.py": "3999160192bf7972b9565e8adeef07dc9e684ae6",
    "engine/sd_p4_scalar_step.py": "edf90549fcc35ba01779cdd665c329145246918c",
}


# Bound wall source: narrow permit for the reviewed opt-in guard.
AUTHORIZED_P4_BOUND_WALL_SOURCE_HEAD_BLOBS = {
    "engine/sd_p4_zero_step.py": "d935f605b07b017f67c6ccb4b29010ccfb5b128a",
}


def _drop_authorized_off_audit_paths(changed_paths: list[str], head_blob_of) -> list[str]:
    """Remove changed paths whose head blob is the exact authorized off-audit repair blob."""
    remaining = []
    for path in changed_paths:
        exact = {blob for blob in (
            AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS.get(path),
            AUTHORIZED_P3_NODE_CALLER_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_FROZEN_STEPPER_HEAD_BLOBS.get(path),
            AUTHORIZED_DUST_SHELL_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_WALL_INSTALL_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_REFLECTING_FIELD_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_CONSTRAINED_STEP_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_PACKET_STEP_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_BOUND_WALL_SOURCE_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_ZERO_STEP_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_STAGE_CONSUMER_HEAD_BLOBS.get(path),
            AUTHORIZED_P4_NATIVE_CALLER_HEAD_BLOBS.get(path),
            AUTHORIZED_WORLDTUBE_WALL_HEAD_BLOBS.get(path),
            AUTHORIZED_QUARTIC_WALL_HEAD_BLOBS.get(path),
        ) if blob is not None}
        if not exact or head_blob_of(path) not in exact:
            remaining.append(path)
    return remaining


def _dust_shell_pair_complete(head_blob_of) -> bool:
    """The two F32 blobs are one permit: either both are at HEAD, or neither is."""
    present = [head_blob_of(path) == blob for path, blob in AUTHORIZED_DUST_SHELL_HEAD_BLOBS.items()]
    return all(present) or not any(present)


def _unexpected_source_pinned_paths(
    changed_paths: list[str], native_paths_in_source: set[str]
) -> list[str]:
    """Allow additive native files or the two exact-blob authorized runtime paths."""
    unexpected = []
    for path in changed_paths:
        if path in AUTHORIZED_RUNTIME_PATHS:
            # Exact candidate blob verification happens independently in main().
            continue
        if path not in NATIVE_CANDIDATE_PATHS:
            unexpected.append(path)
        elif path in native_paths_in_source:
            unexpected.append(f"{path} (native candidate exists in pinned source)")
    return unexpected


def _source_blob_matches(path: str, expected: str, baseline_blob: str, head_blob: str) -> bool:
    """Require the immutable historical baseline and either its blob or one exact approved head blob."""
    if baseline_blob != expected:
        return False
    return head_blob == expected or head_blob in _authorized_head_blobs(path)


def _arr(x) -> np.ndarray:
    return np.asarray(x, dtype=float).copy()


def _finite(x) -> bool:
    return bool(np.all(np.isfinite(np.asarray(x, dtype=float))))


def _max_abs(x) -> float:
    x = np.asarray(x, dtype=float)
    return float(np.max(np.abs(x))) if x.size else 0.0


def _json_finite_safe(value):
    """Make nested report values strict-JSON-safe without hiding failure flags.

    Non-finite numeric witnesses become JSON null; companion finite/check flags
    and the diagnostic errors remain intact so a failed run can still be audited.
    """
    if isinstance(value, np.ndarray):
        return _json_finite_safe(value.tolist())
    if isinstance(value, np.generic):
        return _json_finite_safe(value.item())
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {str(key): _json_finite_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_finite_safe(item) for item in value]
    return value


def _write_strict_json_report(path: Path, payload) -> None:
    """Write a report even when failure diagnostics include NaN/Inf witnesses."""
    safe_payload = _json_finite_safe(payload)
    path.write_text(
        json.dumps(safe_payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _state_digest(state) -> str:
    h = hashlib.sha256()
    named = {}
    for name in ("a", "b", "X", "alpha", "beta", "Aa", "K", "Lambda", "B"):
        named["geometry." + name] = getattr(state.geometry, name)
    for name in ("S", "PS", "D", "PD", "phi", "Pi"):
        named["scalars." + name] = getattr(state.scalars, name)
    for sector in ("dark_matter", "baryons", "radiation"):
        bundle = getattr(state.matter, sector)
        for name in ("rest", "energy_t", "momentum_r"):
            named["matter." + sector + "." + name] = getattr(bundle, name)
    for name in sorted(named):
        a = np.ascontiguousarray(np.asarray(named[name]))
        h.update(name.encode("utf-8"))
        h.update(str(a.dtype).encode("ascii"))
        h.update(repr(a.shape).encode("ascii"))
        h.update(a.tobytes())
    return h.hexdigest()


def _d4(values, h: float, parity: int, order: int = 1) -> np.ndarray:
    """Independent port of the pinned fourth-order cell-centred derivative."""
    u = np.asarray(values, dtype=float)
    n = u.size
    if u.ndim != 1 or n < 5 or parity not in (-1, 1) or order not in (1, 2):
        raise ValueError("invalid independent derivative input")
    ext = np.empty(n + 4)
    ext[2:-2] = u
    ext[1] = parity * u[0]
    ext[0] = parity * u[1]
    out = np.empty_like(u)
    for i in range(n - 2):
        s = ext[i:i + 5]
        if order == 1:
            out[i] = (s[0] - 8*s[1] + 8*s[3] - s[4]) / (12*h)
        else:
            out[i] = (-s[0] + 16*s[1] - 30*s[2] + 16*s[3] - s[4]) / (12*h*h)
    for i in (n - 2, n - 1):
        idx = np.arange(n - 5, n)
        offsets = idx.astype(float) - float(i)
        matrix = np.vstack([offsets**power for power in range(5)])
        target = np.zeros(5)
        target[order] = float(math.factorial(order))
        out[i] = float(np.linalg.solve(matrix, target) @ u[idx]) / h**order
    return out


def _interp(r, values, target: float) -> dict:
    r = np.asarray(r, dtype=float)
    v = np.asarray(values, dtype=float)
    if target < r[0] or target > r[-1]:
        return {"target_r": float(target), "in_domain": False}
    right = int(np.searchsorted(r, target, side="left"))
    if right < r.size and np.isclose(r[right], target, rtol=0.0, atol=1e-14):
        left, weight = right, 0.0
    else:
        left = right - 1
        if left < 0 or right >= r.size:
            return {"target_r": float(target), "in_domain": False}
        weight = float((target - r[left]) / (r[right] - r[left]))
    return {
        "target_r": float(target),
        "value": float((1.0-weight)*v[left] + weight*v[right]),
        "left_i": int(left), "right_i": int(right), "weight_right": float(weight),
    }


def _peak(values, r, mask=None) -> dict:
    v = np.asarray(values, dtype=float)
    r = np.asarray(r, dtype=float)
    ids = np.arange(v.size) if mask is None else np.flatnonzero(mask)
    if ids.size == 0:
        return {"max_abs": None, "signed": None, "i": None, "r": None}
    i = int(ids[np.argmax(np.abs(v[ids]))])
    return {"max_abs": float(abs(v[i])), "signed": float(v[i]),
            "i": i, "r": float(r[i])}


def _independent_metric_crosscheck(capture: dict, h: float) -> tuple[dict, dict]:
    """Independent curvature via dl^2 + R(l)^2 dOmega^2; direct-D2 lapse Hessian."""
    r = np.asarray(capture["r"], dtype=float)
    a = np.asarray(capture["a"], dtype=float)
    b = np.asarray(capture["b"], dtype=float)
    X = np.asarray(capture["X"], dtype=float)
    alpha = np.asarray(capture["alpha"], dtype=float)
    Lambda = np.asarray(capture["Lambda"], dtype=float)
    q = X / np.sqrt(a)              # dr/dl
    areal = r * np.sqrt(b) / X

    # R_areal is odd; q and alpha are even.
    areal_r = _d4(areal, h, -1, 1)
    areal_rr = _d4(areal, h, -1, 2)
    q_r = _d4(q, h, +1, 1)
    areal_prime_l = q * areal_r
    areal_second_l = q*q*areal_rr + q*q_r*areal_r
    ricci_radial_metric = -2.0 * areal_second_l / areal
    ricci_scalar_metric = (
        -4.0 * areal_second_l / areal
        + 2.0 * (1.0 - areal_prime_l**2) / areal**2
    )
    ricci_tf_metric = ricci_radial_metric - ricci_scalar_metric / 3.0
    ricci_tf_vendor = np.asarray(capture["Rr_r"]) - np.asarray(capture["R"]) / 3.0
    ricci_gap = ricci_tf_vendor - ricci_tf_metric

    # Independent scalar Hessian: H^l_l=q^2 alpha''+q q' alpha',
    # H^theta_theta=(R_areal'/R_areal) q alpha'. Uses direct D2(alpha).
    alpha_r = _d4(alpha, h, +1, 1)
    alpha_rr = _d4(alpha, h, +1, 2)
    hess_radial = q*q*alpha_rr + q*q_r*alpha_r
    hess_angular = (areal_prime_l / areal) * q * alpha_r
    hess_lap = hess_radial + 2.0*hess_angular
    hess_tf_metric = -(hess_radial - hess_lap / 3.0)
    hess_tf_vendor = -(
        np.asarray(capture["DrDr_alpha"]) - np.asarray(capture["lap_alpha"]) / 3.0
    )
    hess_gap = hess_tf_metric - hess_tf_vendor

    a_r = _d4(a, h, +1, 1)
    b_r = _d4(b, h, +1, 1)
    metric_connection = a_r/(2.0*a*a) - b_r/(a*b) + 2.0/r*(1.0/b - 1.0/a)
    lambda_gap = Lambda - metric_connection

    arrays = {
        "metric_areal_radius": areal,
        "metric_areal_prime_proper": areal_prime_l,
        "metric_areal_second_proper": areal_second_l,
        "ricci_radial_metric": ricci_radial_metric,
        "ricci_scalar_metric": ricci_scalar_metric,
        "ricci_tracefree_metric": ricci_tf_metric,
        "ricci_tracefree_vendor": ricci_tf_vendor,
        "ricci_tracefree_gap": ricci_gap,
        "ricci_tracefree_Aa_metric": alpha*ricci_tf_metric,
        "ricci_tracefree_Aa_gap": alpha*ricci_gap,
        "hessian_tracefree_metric": hess_tf_metric,
        "hessian_tracefree_vendor": hess_tf_vendor,
        "hessian_tracefree_gap": hess_gap,
        "metric_connection": metric_connection,
        "lambda_metric_gap": lambda_gap,
    }
    finite = all(_finite(v) for v in arrays.values())
    centre_mask = np.arange(r.size) < min(6, r.size)
    centre_first_two_mask = np.arange(r.size) < min(2, r.size)
    fixed_annulus_mask = (areal >= 5.0) & (areal <= 8.0)
    annulus_count = int(np.count_nonzero(fixed_annulus_mask))
    exterior_mask = r >= 5.0
    centre = []
    for i in range(min(6, r.size)):
        centre.append({
            "i": int(i), "r_coordinate": float(r[i]), "r_areal": float(areal[i]),
            "vendor_tf_ricci": float(ricci_tf_vendor[i]),
            "metric_tf_ricci": float(ricci_tf_metric[i]),
            "vendor_minus_metric_tf_ricci": float(ricci_gap[i]),
            "alpha_weighted_ricci_gap": float(alpha[i]*ricci_gap[i]),
            "vendor_tf_hessian": float(hess_tf_vendor[i]),
            "direct_d2_tf_hessian": float(hess_tf_metric[i]),
            "direct_d2_minus_vendor_hessian": float(hess_gap[i]),
            "lambda_minus_metric_connection": float(lambda_gap[i]),
        })
    fixed = []
    for target in FIXED_RADII:
        fixed.append({
            "target_r_coordinate": float(target),
            "vendor_minus_metric_tf_ricci": _interp(r, ricci_gap, target),
            "alpha_weighted_ricci_gap": _interp(r, alpha*ricci_gap, target),
            "direct_d2_minus_vendor_hessian": _interp(r, hess_gap, target),
            "lambda_minus_metric_connection": _interp(r, lambda_gap, target),
        })
    hess_max = _max_abs(hess_gap)
    summary = {
        "finite": bool(finite),
        "ricci_gap_vendor_minus_metric_max_abs_full": _max_abs(ricci_gap),
        "ricci_gap_vendor_minus_metric_peak_full": _peak(ricci_gap, r),
        "ricci_gap_max_abs_centre_i0_i5": _max_abs(ricci_gap[centre_mask]),
        "ricci_gap_peak_centre_i0_i5": _peak(ricci_gap, r, centre_mask),
        "ricci_gap_max_abs_centre_i0_i1": _max_abs(ricci_gap[centre_first_two_mask]),
        "ricci_gap_peak_centre_i0_i1": _peak(ricci_gap, r, centre_first_two_mask),
        "ricci_gap_fixed_areal_annulus_R5_R8": {
            "count": annulus_count,
            "max_abs": _max_abs(ricci_gap[fixed_annulus_mask]) if annulus_count else None,
            "peak": _peak(ricci_gap, r, fixed_annulus_mask),
            "vendor_tf_max_abs": _max_abs(ricci_tf_vendor[fixed_annulus_mask]) if annulus_count else None,
            "proper_radial_tf_max_abs": _max_abs(ricci_tf_metric[fixed_annulus_mask]) if annulus_count else None,
        },
        "ricci_gap_max_abs_r_ge_5": _max_abs(ricci_gap[exterior_mask]) if np.any(exterior_mask) else None,
        "ricci_gap_peak_r_ge_5": _peak(ricci_gap, r, exterior_mask),
        "alpha_weighted_ricci_gap_max_abs_full": _max_abs(alpha*ricci_gap),
        "direct_d2_hessian_gap_max_abs_full": hess_max,
        "direct_d2_hessian_gap_peak_full": _peak(hess_gap, r),
        "direct_d2_hessian_gap_max_abs_centre_i0_i5": _max_abs(hess_gap[centre_mask]),
        "direct_d2_hessian_gap_max_abs_centre_i0_i1": _max_abs(hess_gap[centre_first_two_mask]),
        "direct_d2_hessian_gap_fixed_areal_annulus_R5_R8": _max_abs(hess_gap[fixed_annulus_mask]) if annulus_count else None,
        "direct_d2_hessian_gap_max_abs_r_ge_5": _max_abs(hess_gap[exterior_mask]) if np.any(exterior_mask) else None,
        "direct_d2_hessian_gap_relative_to_larger_operator_full": float(
            hess_max / max(_max_abs(hess_tf_metric), _max_abs(hess_tf_vendor), np.finfo(float).tiny)
        ),
        "lambda_metric_connection_gap_max_abs_full": _max_abs(lambda_gap),
        "lambda_metric_connection_gap_peak_full": _peak(lambda_gap, r),
        "centre_cells": centre,
        "centre_cells_first_two": centre[:2],
        "fixed_areal_annulus_definition": "5 <= R_areal <= 8",
        "fixed_coordinate_radius_samples": fixed,
    }
    return arrays, summary


def main() -> int:
    head = _git("rev-parse", "HEAD")
    source_pins = {}
    for path, expected in SOURCE_BLOBS.items():
        baseline_blob = _git("rev-parse", f"{SOURCE_COMMIT}:{path}")
        head_file_blob = _git("rev-parse", f"HEAD:{path}")
        authorized_heads = sorted(_authorized_head_blobs(path))
        source_pins[path] = {
            "historical_expected_blob": expected,
            "baseline_blob": baseline_blob,
            "diagnostic_head_blob": head_file_blob,
            "authorized_runtime_head_blobs": authorized_heads,
            "matches": _source_blob_matches(path, expected, baseline_blob, head_file_blob),
        }
        if not source_pins[path]["matches"]:
            raise RuntimeError(f"source provenance mismatch for {path}: {source_pins[path]}")
    if not _dust_shell_pair_complete(lambda path: _git("ls-tree", "HEAD", "--format=%(objectname)", path)):
        raise RuntimeError("incomplete F32 pair: the kernel and dust_shell blobs are approved together only")
    changed = _git("diff", "--name-only", SOURCE_COMMIT, "HEAD", "--", "engine", "vendor", ".gitmodules", "requirements.txt")
    changed_paths = changed.splitlines() if changed else []
    changed_paths = _drop_authorized_off_audit_paths(
        changed_paths, lambda path: _git("rev-parse", f"HEAD:{path}")
    )
    native_paths_in_source = set()
    for path in NATIVE_CANDIDATE_PATHS:
        try:
            _git("cat-file", "-e", f"{SOURCE_COMMIT}:{path}")
        except subprocess.CalledProcessError:
            # The source pin is already reachable and all production pins above
            # passed; a missing candidate path means this new file is additive.
            continue
        native_paths_in_source.add(path)
    unexpected = _unexpected_source_pinned_paths(changed_paths, native_paths_in_source)
    if unexpected:
        raise RuntimeError(
            "production/vendor/dependency paths changed from current-main source pin:\n"
            + "\n".join(unexpected)
        )
    source_blob = _git("rev-parse", f"{SOURCE_COMMIT}:engine/production_kernel.py")
    head_blob = _git("rev-parse", "HEAD:engine/production_kernel.py")
    vendor = _git("rev-parse", "HEAD:vendor/bb-palatini-unified-r0")
    authorized_kernel_heads = _authorized_head_blobs("engine/production_kernel.py")
    kernel_head_matches = head_blob == SOURCE_KERNEL_BLOB or head_blob in authorized_kernel_heads
    if source_blob != SOURCE_KERNEL_BLOB or not kernel_head_matches:
        raise RuntimeError(
            f"production kernel provenance mismatch: historical={SOURCE_KERNEL_BLOB}; "
            f"source={source_blob}; diagnostic branch={head_blob}; "
            f"authorized_heads={sorted(authorized_kernel_heads)}"
        )
    if vendor != VENDOR_COMMIT:
        raise RuntimeError(f"vendor pin mismatch: expected {VENDOR_COMMIT}, found {vendor}")

    from engine import v55_pirk_adapter as adapter
    from engine.production_kernel import V55ProductionKernel
    from engine import scalar_system as _scalar_system
    _, vacuum, _ = adapter.vendor_modules()

    # Hand-floor removal step 2 (Nov 16 2026): this witness was built on the old S-pocket initial data and the
    # pre-step-2 scalar sector; it runs on the labelled reference path (production's background-only start is exactly
    # flat, where the centre Ricci witness is vacuous). Entered for the rest of main().
    _reference_path = None
    if hasattr(_scalar_system, "hand_floor_reference"):
        _reference_path = _scalar_system.hand_floor_reference()   # kept referenced: entered until main() returns
        _reference_path.__enter__()
        assert _scalar_system.DEFAULT_INITIAL_STRUCTURE == "hand_floor_reference"

    reports = []
    profiles: dict[str, np.ndarray] = {}
    errors = []
    for resolution in RESOLUTIONS:
        kernel = V55ProductionKernel()
        state = kernel.initialize(
            resolution=resolution, r_max=R_MAX, amplitude=0.01,
            width=7.0, D_amplitude=1.0e-10, include_radiation=True,
        )
        dt = CFL * float(state.grid.dr)
        input_digest = _state_digest(state)
        captures = []
        active_stage = [None]
        capture_enabled = [False]
        original_stage_terms = adapter.geometry_stage_terms
        original_geometry_terms = vacuum.geometry_terms
        original_l2 = vacuum.primary_l2_rhs
        stage_names = STAGE_NAMES[:3]
        stage_counter = [0]

        def wrapped_geometry_terms(grid, geometry):
            terms = original_geometry_terms(grid, geometry)
            caller = sys._getframe(1)
            if capture_enabled[0] and caller.f_code.co_name == "primary_l2_rhs":
                captures.append({
                    "stage": active_stage[0] or "final_implicit_l2_rhs",
                    "r": _arr(grid.centers),
                    "alpha": _arr(geometry.alpha),
                    "a": _arr(geometry.a),
                    "b": _arr(geometry.b),
                    "X": _arr(geometry.X),
                    "Lambda": _arr(geometry.Lambda),
                    "R": _arr(terms["R"]),
                    "Rr_r": _arr(terms["Rr_r"]),
                    "DrDr_alpha": _arr(terms["DrDr_alpha"]),
                    "lap_alpha": _arr(terms["lap_alpha"]),
                })
            return terms

        def wrapped_l2(grid, geometry):
            caller_name = sys._getframe(1).f_code.co_name
            should_capture = caller_name in ("geometry_stage_terms", "step")
            before = len(captures)
            previous = capture_enabled[0]
            capture_enabled[0] = should_capture
            try:
                result = original_l2(grid, geometry)
            finally:
                capture_enabled[0] = previous
            if not should_capture:
                return result
            if len(captures) != before + 1:
                raise RuntimeError(
                    f"{caller_name}: expected one geometry_terms call for selected L2 stage; "
                    f"captured {len(captures)-before}"
                )
            captures[-1]["rhs_Aa"] = _arr(result["Aa"])
            captures[-1]["rhs_K"] = _arr(result["K"])
            captures[-1]["lapse_hessian_Aa"] = -(
                captures[-1]["DrDr_alpha"] - captures[-1]["lap_alpha"]/3.0
            )
            captures[-1]["ricci_tracefree_Aa"] = captures[-1]["alpha"]*(
                captures[-1]["Rr_r"] - captures[-1]["R"]/3.0
            )
            return result

        def wrapped_stage_terms(grid, geometry, fields, matter, lambda_m=2.0, **stage_kwargs):
            index = stage_counter[0]
            if index >= len(stage_names):
                raise RuntimeError("unexpected additional geometry stage during production step")
            active_stage[0] = stage_names[index]
            before = len(captures)
            try:
                result = original_stage_terms(
                    grid, geometry, fields, matter,
                    lambda_m=lambda_m, **stage_kwargs,
                )
            finally:
                active_stage[0] = None
            if len(captures) != before + 1:
                raise RuntimeError(
                    f"{stage_names[index]} expected one selected L2 call, "
                    f"observed {len(captures)-before}"
                )
            stage_counter[0] += 1
            return result

        adapter.geometry_stage_terms = wrapped_stage_terms
        vacuum.geometry_terms = wrapped_geometry_terms
        vacuum.primary_l2_rhs = wrapped_l2
        try:
            accepted = kernel.step(state, dt)
        finally:
            adapter.geometry_stage_terms = original_stage_terms
            vacuum.geometry_terms = original_geometry_terms
            vacuum.primary_l2_rhs = original_l2

        output_digest = _state_digest(state)
        if input_digest != output_digest:
            raise AssertionError(f"N={resolution}: production step mutated its input state")
        if len(captures) != 4:
            raise AssertionError(f"N={resolution}: expected 4 actual L2 captures, got {len(captures)}")
        observed = [x["stage"] for x in captures]
        if observed != list(STAGE_NAMES):
            raise AssertionError(f"N={resolution}: stage order mismatch: {observed}")
        accepted.geometry.assert_finite_positive()
        if not (np.isfinite(accepted.t) and accepted.t > state.t):
            raise AssertionError(f"N={resolution}: bounded production step did not advance")

        stage_reports = []
        all_stage_checks_pass = True
        profile_keys = (
            "r", "alpha", "a", "b", "X", "Lambda", "R", "Rr_r",
            "DrDr_alpha", "lap_alpha", "lapse_hessian_Aa", "ricci_tracefree_Aa",
            "rhs_Aa", "rhs_K", "metric_areal_radius", "metric_areal_prime_proper",
            "metric_areal_second_proper", "ricci_radial_metric", "ricci_scalar_metric",
            "ricci_tracefree_metric", "ricci_tracefree_vendor", "ricci_tracefree_gap",
            "ricci_tracefree_Aa_metric", "ricci_tracefree_Aa_gap",
            "hessian_tracefree_metric", "hessian_tracefree_vendor",
            "hessian_tracefree_gap", "metric_connection", "lambda_metric_gap",
        )
        for capture in captures:
            h = float(capture["r"][1] - capture["r"][0])
            metric_arrays, metric_summary = _independent_metric_crosscheck(capture, h)
            capture.update(metric_arrays)
            l2_aa_sum = capture["lapse_hessian_Aa"] + capture["ricci_tracefree_Aa"]
            aa_closure = l2_aa_sum - capture["rhs_Aa"]
            k_closure = -capture["lap_alpha"] - capture["rhs_K"]
            finite = all(_finite(capture[k]) for k in profile_keys)
            aa_bound = 64.0*np.finfo(float).eps*max(
                1.0, _max_abs(capture["lapse_hessian_Aa"]),
                _max_abs(capture["ricci_tracefree_Aa"]), _max_abs(capture["rhs_Aa"])
            )
            k_bound = 64.0*np.finfo(float).eps*max(
                1.0, _max_abs(capture["lap_alpha"]), _max_abs(capture["rhs_K"])
            )
            stage_checks = {
                "stage": capture["stage"], "finite": bool(finite and metric_summary["finite"]),
                "Aa_reconstruction_closure_max_abs": _max_abs(aa_closure),
                "Aa_roundoff_bound": aa_bound,
                "Aa_closure_within_roundoff_bound": bool(_max_abs(aa_closure) <= aa_bound),
                "K_reconstruction_closure_max_abs": _max_abs(k_closure),
                "K_roundoff_bound": k_bound,
                "K_closure_within_roundoff_bound": bool(_max_abs(k_closure) <= k_bound),
                "independent_metric_crosscheck": metric_summary,
            }
            stage_reports.append(stage_checks)
            stage_pass = (
                stage_checks["finite"]
                and stage_checks["Aa_closure_within_roundoff_bound"]
                and stage_checks["K_closure_within_roundoff_bound"]
            )
            all_stage_checks_pass = bool(all_stage_checks_pass and stage_pass)
            for key in profile_keys:
                profiles[f"N{resolution}_{capture['stage']}_{key}"] = _arr(capture[key])

        if not all_stage_checks_pass:
            errors.append(f"N={resolution}: nonfinite or same-stage RHS reconstruction failed; Ricci/Hessian gaps are reported without a fixed physical-error cutoff")
        reports.append({
            "resolution": resolution, "r_max": R_MAX, "dr": float(state.grid.dr), "dt": float(dt),
            "source_state_sha256_before": input_digest, "source_state_sha256_after": output_digest,
            "source_state_unchanged": input_digest == output_digest,
            "accepted_time": float(accepted.t), "captured_actual_l2_calls": observed,
            "stage_summaries": stage_reports,
            "all_checks_pass": bool(all_stage_checks_pass), "step_status": "completed",
        })

    OUT.mkdir(parents=True, exist_ok=True)
    report = {
        "schema": "v55_tracefree_ricci_proper_radial_refresh_v1",
        "status": "completed_diagnostic_only" if not errors else "diagnostic_crosscheck_failure",
        "source_commit": SOURCE_COMMIT,
        "source_production_kernel_blob": SOURCE_KERNEL_BLOB,
        "source_blob_manifest": source_pins,
        "diagnostic_head_commit": _git("rev-parse", "HEAD"),
        "vendor_commit": VENDOR_COMMIT,
        "resolutions": list(RESOLUTIONS), "r_max": R_MAX, "cfl": CFL,
        "requested_stage_order": list(STAGE_NAMES),
        "ordinary_production_steps_per_resolution": 1,
        "production_kernel_and_vendor_edited": bool(head_blob != source_blob or vendor != VENDOR_COMMIT),
        "authorized_runtime_source_transition": any(
            _git("rev-parse", f"HEAD:{path}") in _authorized_head_blobs(path)
            for path in AUTHORIZED_RUNTIME_PATHS
        ),
        "metric_method": {
            "areal_radius": "R_areal = r*sqrt(b)/X",
            "proper_radial_factor": "q = X/sqrt(a), d/dl = q*d/dr",
            "radial_ricci": "R^l_l = -2*R_areal''(l)/R_areal",
            "scalar_ricci": "R = -4*R_areal''(l)/R_areal + 2*(1 - R_areal'(l)^2)/R_areal^2",
            "trace_free_radial_ricci": "R^l_l - R/3",
            "connection_usage": "Lambda is captured and the metric-connection residual is reported; Lambda is not used in the independent metric-Ricci formula",
            "regional_split": "first two centre cells (i=0,1) separated from fixed areal-radius annulus 5<=R_areal<=8; legacy centre-six/r>=5/coordinate-radius samples retained",
        },
        "hessian_method": {
            "radial_hessian": "q^2*D2(alpha) + q*D1(q)*D1(alpha)",
            "angular_hessian": "(D_l R_areal / R_areal)*q*D1(alpha)",
            "trace_free_Aa_contribution": "-(H^l_l - (H^l_l+2*H^theta_theta)/3)",
            "acceptance_rule": "reported unthresholded; no fixed absolute Hessian discrepancy cut is applied",
        },
        "errors": errors,
        "resolution_reports": reports,
        "guardrails": [
            "Original production geometry_terms and primary_l2_rhs outputs are returned unchanged.",
            "The cross-check captures the exact a,b,X,Lambda,alpha arrays at the four real L2 input stages.",
            "The independent Ricci discrepancy is retained as evidence and is never forced to vanish.",
            "The independent metric-Ricci route is not substituted into BSSN production.",
            "Historical production/vendor pins were verified; the report records whether the exact owner-authorized CMC runtime source blobs are active.",
            "One ordinary production step per resolution is not a long campaign or scientific admission.",
        ],
    }
    report_path = OUT / "report.json"
    _write_strict_json_report(report_path, report)
    npz_path = OUT / "profiles.npz"
    np.savez_compressed(npz_path, **profiles)
    csv_path = OUT / "profiles.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow((
            "resolution", "stage", "i", "r_coordinate", "alpha", "a", "b", "X", "Lambda",
            "R_areal", "vendor_tf_ricci", "metric_tf_ricci", "vendor_minus_metric_tf_ricci",
            "alpha_weighted_ricci_gap", "vendor_tf_hessian", "direct_d2_tf_hessian",
            "direct_d2_minus_vendor_hessian", "lambda_minus_metric_connection",
            "vendor_l2_Aa", "Aa_reconstruction_closure", "vendor_l2_K", "K_reconstruction_closure",
        ))
        suffixes = (
            "alpha", "a", "b", "X", "Lambda", "metric_areal_radius",
            "ricci_tracefree_vendor", "ricci_tracefree_metric", "ricci_tracefree_gap",
            "ricci_tracefree_Aa_gap", "hessian_tracefree_vendor", "hessian_tracefree_metric",
            "hessian_tracefree_gap", "lambda_metric_gap", "rhs_Aa", "lapse_hessian_Aa",
            "ricci_tracefree_Aa", "rhs_K", "lap_alpha",
        )
        for key in sorted(profiles):
            if not key.endswith("_r"):
                continue
            prefix = key[:-2]
            if not all(prefix + "_" + x in profiles for x in suffixes):
                continue
            arrays = {name: profiles[prefix + "_" + name] for name in suffixes}
            resolution = int(prefix.split("_")[0][1:])
            stage = "_".join(prefix.split("_")[1:])
            r = profiles[key]
            for i in range(r.size):
                Aa_close = arrays["lapse_hessian_Aa"][i] + arrays["ricci_tracefree_Aa"][i] - arrays["rhs_Aa"][i]
                K_close = -arrays["lap_alpha"][i] - arrays["rhs_K"][i]
                writer.writerow((
                    resolution, stage, i, float(r[i]), float(arrays["alpha"][i]),
                    float(arrays["a"][i]), float(arrays["b"][i]), float(arrays["X"][i]),
                    float(arrays["Lambda"][i]), float(arrays["metric_areal_radius"][i]),
                    float(arrays["ricci_tracefree_vendor"][i]), float(arrays["ricci_tracefree_metric"][i]),
                    float(arrays["ricci_tracefree_gap"][i]), float(arrays["ricci_tracefree_Aa_gap"][i]),
                    float(arrays["hessian_tracefree_vendor"][i]), float(arrays["hessian_tracefree_metric"][i]),
                    float(arrays["hessian_tracefree_gap"][i]), float(arrays["lambda_metric_gap"][i]),
                    float(arrays["rhs_Aa"][i]), float(Aa_close), float(arrays["rhs_K"][i]), float(K_close),
                ))
    sums_paths = (report_path, npz_path, csv_path)
    (OUT / "SHA256SUMS.txt").write_text(
        "".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in sums_paths),
        encoding="utf-8",
    )
    (OUT / "SOURCE_COMMIT.txt").write_text(SOURCE_COMMIT + "\n", encoding="utf-8")
    (OUT / "SOURCE_KERNEL_BLOB.txt").write_text(SOURCE_KERNEL_BLOB + "\n", encoding="utf-8")
    (OUT / "VENDOR_COMMIT.txt").write_text(VENDOR_COMMIT + "\n", encoding="utf-8")

    print("TRACEFREE_RICCI_PROPER_RADIAL_REFRESH_" + ("PASS" if not errors else "FAIL"))
    print(f"source={SOURCE_COMMIT} kernel_blob={SOURCE_KERNEL_BLOB} vendor={VENDOR_COMMIT} head={report['diagnostic_head_commit']}")
    print("resolution_summary=" + json.dumps(_json_finite_safe([
        {
            "N": item["resolution"],
            "stages": [
                {
                    "stage": stage["stage"],
                    "ricci_gap_i0": stage["independent_metric_crosscheck"]["centre_cells"][0]["vendor_minus_metric_tf_ricci"],
                    "ricci_gap_i1": stage["independent_metric_crosscheck"]["centre_cells"][1]["vendor_minus_metric_tf_ricci"],
                    "ricci_gap_first2_max": stage["independent_metric_crosscheck"]["ricci_gap_max_abs_centre_i0_i1"],
                    "ricci_gap_fixed_areal_R5_R8": stage["independent_metric_crosscheck"]["ricci_gap_fixed_areal_annulus_R5_R8"]["max_abs"],
                    "fixed_areal_annulus_count": stage["independent_metric_crosscheck"]["ricci_gap_fixed_areal_annulus_R5_R8"]["count"],
                    "ricci_gap_rge5": stage["independent_metric_crosscheck"]["ricci_gap_max_abs_r_ge_5"],
                    "hessian_gap_max": stage["independent_metric_crosscheck"]["direct_d2_hessian_gap_max_abs_full"],
                    "lambda_metric_gap_max": stage["independent_metric_crosscheck"]["lambda_metric_connection_gap_max_abs_full"],
                } for stage in item["stage_summaries"]
            ],
        } for item in reports
    ]), sort_keys=True, allow_nan=False))
    print(f"report_sha256={hashlib.sha256(report_path.read_bytes()).hexdigest()}")
    return 0 if not errors else 1


if __name__ == "__main__":
    raise SystemExit(main())
