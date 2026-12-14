"""Production V5.5 adapter around the pinned reference-metric BSSN/PIRK kernel.

Only the reference numerical operators and PIRK ordering are imported from the
vendor repository. V5.5 stress-energy and scalar equations remain local to
this repository.

This module is intentionally a stage/RHS adapter rather than a claimed
completed production integrator. The final campaign must use a kernel that
also advances the conservative matter states and records invariant witnesses.
"""
from dataclasses import dataclass
from pathlib import Path
import importlib
import sys
import numpy as np

from . import v55_matter as vm


VENDOR = Path(__file__).resolve().parents[1] / "vendor" / "bb-palatini-unified-r0"


def vendor_modules():
    if not VENDOR.exists():
        raise RuntimeError(
            "Pinned reference kernel is absent. Initialize git submodules first."
        )
    path = str(VENDOR)
    if path not in sys.path:
        sys.path.insert(0, path)
    return (
        importlib.import_module("r0_operators"),
        importlib.import_module("vacuum_bssn"),
        importlib.import_module("moving_puncture_pirk"),
    )


@dataclass(frozen=True)
class V55KernelSlice:
    geometry: object
    matter: vm.V55MatterState


def primary_l3_with_matter(
    grid, geometry, fields, matter, *, electromagnetic_projection=None, p4_zero_step=None
):
    _, vacuum, _ = vendor_modules()
    out = vacuum.primary_l3_rhs(grid, geometry)
    metric = vm.metric_slice_from_q(grid, geometry)
    if p4_zero_step is not None:
        total = vm.total_matter_projection(
            grid, geometry, fields, matter,
            electromagnetic_projection=electromagnetic_projection, p4_zero_step=p4_zero_step,
        )
    elif electromagnetic_projection is None:
        total = vm.total_matter_projection(grid, geometry, fields, matter)
    else:
        total = vm.total_matter_projection(
            grid, geometry, fields, matter,
            electromagnetic_projection=electromagnetic_projection,
        )
    out["Aa"] = (
        out["Aa"]
        - (16.0 * np.pi / 3.0)
        * geometry.alpha
        * (total["pr"] - total["pt"])
    )
    out["K"] = (
        out["K"]
        + 4.0 * np.pi
        * geometry.alpha
        * (total["rho"] + total["pr"] + 2.0 * total["pt"])
    )
    return out


def lambda_l3_with_matter(
    grid, geometry, fields, matter, lambda_m=2.0, *,
    electromagnetic_projection=None, p4_zero_step=None,
):
    _, vacuum, _ = vendor_modules()
    if p4_zero_step is not None:
        total = vm.total_matter_projection(
            grid, geometry, fields, matter,
            electromagnetic_projection=electromagnetic_projection, p4_zero_step=p4_zero_step,
        )
    elif electromagnetic_projection is None:
        total = vm.total_matter_projection(grid, geometry, fields, matter)
    else:
        total = vm.total_matter_projection(
            grid, geometry, fields, matter,
            electromagnetic_projection=electromagnetic_projection,
        )
    return (
        vacuum.lambda_l3_rhs(grid, geometry)
        - 8.0 * np.pi
        * lambda_m
        * geometry.alpha
        * total["j"]
        / geometry.a
    )


def geometry_stage_terms(
    grid, geometry, fields, matter, lambda_m=2.0, *,
    electromagnetic_projection=None,
    explicit_rhs_override=None, p4_zero_step=None,
):
    """Return geometry stage blocks with an optional bounded explicit RHS.

    The CMC production path may supply only native a/b/X. The default remains
    the pinned moving-puncture explicit RHS for independent comparisons.
    Primary/Lambda blocks and local matter-source projections remain unchanged.
    """
    _, vacuum, moving = vendor_modules()
    if explicit_rhs_override is None:
        explicit = moving.moving_puncture_explicit_rhs(grid, geometry)
    else:
        explicit = dict(explicit_rhs_override)
        required = {"a", "b", "X"}
        missing = required.difference(explicit)
        if missing:
            raise ValueError(
                "explicit_rhs_override is missing required fields: "
                + ", ".join(sorted(missing))
            )
    l2 = vacuum.primary_l2_rhs(grid, geometry)
    if p4_zero_step is not None:
        l3 = primary_l3_with_matter(
            grid, geometry, fields, matter,
            electromagnetic_projection=electromagnetic_projection, p4_zero_step=p4_zero_step,
        )
        ll3 = lambda_l3_with_matter(
            grid, geometry, fields, matter, lambda_m=lambda_m,
            electromagnetic_projection=electromagnetic_projection, p4_zero_step=p4_zero_step,
        )
    elif electromagnetic_projection is None:
        l3 = primary_l3_with_matter(grid, geometry, fields, matter)
        ll3 = lambda_l3_with_matter(
            grid, geometry, fields, matter, lambda_m=lambda_m
        )
    else:
        l3 = primary_l3_with_matter(
            grid, geometry, fields, matter,
            electromagnetic_projection=electromagnetic_projection,
        )
        ll3 = lambda_l3_with_matter(
            grid, geometry, fields, matter, lambda_m=lambda_m,
            electromagnetic_projection=electromagnetic_projection,
        )
    ll2 = vacuum.lambda_l2_rhs(grid, geometry, lambda_m=lambda_m)
    return {
        "explicit": explicit,
        "primary_l2": l2,
        "primary_l3": l3,
        "lambda_l2": ll2,
        "lambda_l3": ll3,
    }


def geometry_constraints(grid, geometry):
    _, vacuum, _ = vendor_modules()
    return vacuum.constraints(grid, geometry)
