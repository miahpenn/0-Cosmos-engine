"""Compare retained production capture rates with the frozen Native bound."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import struct
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "n8-production-momenta"))
from bound_production_momenta import (  # noqa: E402
    ARRAY_POWER_UNITS, EXP_UNITS, FIELDS, LEDGER_SHA, PP, PROD_SHA, SOURCE, VENDOR,
    Interval, build_bounds, check, compare_native, digest, plate, score, validate,
    verified,
)

EVIDENCE = HERE / "production-capture-evidence.zip"
EVIDENCE_SHA = "e57d9a24c0e9b40d79628b292bca5df4e77415c35c41d73e9aec28b1c200d7c6"
CAPTURE_SHA = "66f601d8f0e34682ac01ca3d1f7b6e2c4b05667f8064eca43ef5884d5f11cb74"
TERMINAL_SHA = "11662219559240278d1b224f0875bc6a6d2ec1044f634ec248f33908fd7dbe7f"
VERDICT_SHA = "ba1115d5c8923da0386bbc5334cfca3484107b024a6f8dbe5d7102ae17646f32"
R3_SELECTION = "216c08d8bf3c307c659ce78cf8f6c9834e5f669e8d0122b11807c2fa0511f319"
LAUNCH_SELECTION = "135653a35250eaa97a28dc2296d72ff4356fa3c239f52b2695dc9ab1fa0ae206"
ATTEMPT = "n8-production-r3-2026-12-10-01"
CHECKS = "i5-evidence/production-stencil-conditions.json"
ROLES = ("a.d1", "b.d1", "X.d1", "alpha.d1") + tuple(
    field + suffix
    for field, _, _ in FIELDS.values()
    for suffix in (".f.d1", ".f.d2", ".p.d1")
)


def captured_row(image):
    check(image["dtype"] == "<f8" and image["shape"] == [8], "wrong captured vector")
    return struct.unpack("<8d", bytes.fromhex(image["hex"]))


def row_bytes(row):
    return struct.pack("<8d", *row).hex()


def read_bound_capture(input_bytes):
    files = verified(EVIDENCE, EVIDENCE_SHA)
    for name, expected in {
        "capture.json": CAPTURE_SHA, "terminal.json": TERMINAL_SHA,
        "r3-verdict.json": VERDICT_SHA, "r3-selection.json": R3_SELECTION,
        "launch-selection.json": LAUNCH_SELECTION,
    }.items():
        check(digest(files[name]) == expected, f"unexpected {name} identity")
    journal = json.loads(files["capture.json"])
    terminal = json.loads(files["terminal.json"])
    invocation = json.loads(files["invocation.json"])
    adjudication = json.loads(files["r3-verdict.json"])
    selection = json.loads(files["launch-selection.json"])
    check(
        all(record["attempt"] == ATTEMPT for record in (journal, terminal, invocation, selection))
        and journal["input_sha256"] == invocation["input_sha256"] == selection["input_sha256"]
        == digest(input_bytes)
        and journal["selection"] == invocation["r3_selection_sha256"] == selection["r3_selection"]
        == R3_SELECTION
        and invocation["launch_selection_sha256"] == LAUNCH_SELECTION
        and invocation["engine"] == selection["engine"] == SOURCE
        and invocation["vendor"] == selection["vendor"] == VENDOR
        and invocation["max_rhs_calls"] == selection["max_rhs_calls"] == 1
        and terminal["temporal_steps"] == invocation["temporal_steps"] == selection["temporal_steps"] == 0,
        "capture attempt, frozen input or reviewed selection mismatch",
    )
    check(
        journal["phase"] == terminal["capture_phase"] == "complete" and journal["failure"] is None
        and terminal["status"] == "ready_for_offline_verification"
        and terminal["post_return_checks_pass"] is True and terminal["capture_sha256"] == CAPTURE_SHA
        and terminal["loaded_sources_sha256"] == digest(files["loaded-sources.json"])
        and selection["files"]["runtime.json"] == digest(files["runtime.json"]),
        "terminal or same-process runtime join failed",
    )
    check(
        adjudication["rounding_checks_pass"] is True and adjudication["historical_rates_equal"] is True,
        "saved rounding or historical transfer check failed",
    )
    return journal["events"], adjudication, files["historical-stencil-conditions.json"]


def captured_derivatives(events, adjudication, weights):
    outer = adjudication["outer"]
    sites = {f"{role}.cell{cell}" for role in ROLES for cell in (6, 7)}
    check(set(outer) == sites, "missing or extra captured outer site")
    for site, verdict in outer.items():
        check(verdict["within_rounded_dot_bound"] is True, f"outer dot bound failed: {site}")
        role, cell = site.rsplit(".cell", 1)
        selected = weights[f"{cell}:{role[-1]}"]["weights"]
        archived = struct.pack("<5d", *(float.fromhex(value) for value in selected)).hex()
        check(events[site + ".dot.in"]["weights"]["hex"] == archived,
              f"captured weights differ from preflight: {site}")
    return {
        role: [Interval.point(x) for x in captured_row(events[role + ".out"]["result"])]
        for role in ROLES
    }


def check_leaf_conditions(events, adjudication):
    leaves = adjudication["leaves"]
    check(len(leaves) == 16, "wrong captured leaf count")
    for name, leaf in leaves.items():
        if ".sqrt_" in name:
            allowance = 1
        else:
            allowance = ARRAY_POWER_UNITS if "_square" in name or "_cube" in name else EXP_UNITS
        check(leaf["within_4u"] is True and 0 <= Q(leaf["units_upper"]) <= allowance,
              f"leaf outside the forward model allowance: {name}")
    check(events["gradient.exp_S.out"]["result"]["hex"] == row_bytes([1.0]*8),
          "the zero-coupling S exponential must equal one")
    return max(Q(leaf["units_upper"]) for leaf in leaves.values())


def capture_rates(inputs, old, events):
    state = events["stage.begin"]
    check(state["r"]["hex"] == row_bytes(inputs["radius"]), "captured grid changed")
    for role, name in (("geometry.", "stage_geometry"), ("fields.", "scalars")):
        for field, row in inputs[name].items():
            check(state[role + field]["hex"] == row_bytes(row), f"captured input changed: {role}{field}")
    for species, fields in inputs["matter"].items():
        for field, row in fields.items():
            check(state[f"{species}.{field}"]["hex"] == row_bytes(row), f"captured input changed: {species}.{field}")

    stages = events["caller.return"]
    history = dict(old["scalars"])
    for species, fields in old["matter"].items():
        history.update({f"{species}.{field}": row for field, row in fields.items()})
    check(set(stages) == history.keys(), "unexpected captured rate channel")
    for name, row in history.items():
        check(stages[name]["hex"] == row_bytes(row), f"historical rate bytes differ: {name}")
    return {
        "scalars": {name: captured_row(stages[name]) for name in old["scalars"]},
        "input_sha256": old["input_sha256"], "temporal_steps": 0,
    }


def verify_components(bounds, inputs, events):
    anchor = Q(inputs["stage_geometry"]["alpha"][0])
    names = {"laplacian": "spatial", "trace": "trace", "lapse_gradient": "lapse_gradient",
             "potential": "potential"}
    for channel, (field, _, _) in FIELDS.items():
        assembly = events[field + ".assembly"]
        check(all(x == 0 for x in captured_row(assembly["shift"])),
              f"nonzero captured shift term: {channel}")
        terms = {key: captured_row(assembly[name]) for key, name in names.items()}
        terms["exchange"] = (captured_row(events["phi.exchange"]["exchange"])
                             if channel == "Pi" else (0,)*8)
        for i, row in enumerate(bounds[channel]):
            for name, values in terms.items():
                observed = Q(values[i]) / anchor
                if name == "potential":
                    observed = -observed
                check(row[name].enclosed(observed), f"captured term outside enclosure: {channel}/{i}/{name}")


def report_for(production_archive, ledger):
    historical = verified(production_archive, PROD_SHA)
    input_bytes = historical[PP + "inputs.json"]
    inputs, old = json.loads(input_bytes), json.loads(historical[PP + "rates.json"])
    validate(inputs, old, input_bytes)
    events, adjudication, checked_weights = read_bound_capture(input_bytes)
    check(checked_weights == historical[CHECKS], "archived stencil-condition file differs")
    weights = json.loads(checked_weights)["weights"]
    rates = capture_rates(inputs, old, events)
    derivative_rows = captured_derivatives(events, adjudication, weights)
    worst_leaf = check_leaf_conditions(events, adjudication)

    # Use upstream observed derivatives. Keep the independent homogeneous
    # reference and potential, coupling and arithmetic enclosures.
    bounds = build_bounds(inputs, weights, captured_derivatives=derivative_rows)
    verify_components(bounds, inputs, events)
    production = score(bounds, inputs, rates)
    shared = compare_native(production, ledger)
    for channel, data in production.items():
        check(all(row["contained"] for row in data["rows"]), f"outside production enclosure: {channel}")
        cross = shared[channel]
        check(cross["domain"]["contained"] and all(row["contained"] for row in cross["rows"]),
              f"outside combined enclosure: {channel}")
        data["rows"] = [{key: row[key] for key in ("observed", "reference", "difference",
                                                     "reference_radius", "contained")}
                        for row in data["rows"]]
    return {
        "status": "capture_backed_match",
        "scope": "instrumented frozen-input production N=8 and retained Native N=8 comparison",
        "clock_anchor_radius": Q(1, 16),
        "attempt": ATTEMPT,
        "capture_sha256": CAPTURE_SHA,
        "capture_evidence_sha256": EVIDENCE_SHA,
        "frozen_production_input_sha256": digest(input_bytes),
        "historical_production_archive_sha256": PROD_SHA,
        "historical_scalar_species_rates_byte_equal": True,
        "native_ledger_sha256": LEDGER_SHA,
        "temporal_steps": 0,
        "verified_outer_sites": 26,
        "verified_leaf_count": 16,
        "captured_components_within_enclosures": True,
        "largest_leaf_bound_in_unit_roundoff": worst_leaf,
        "production": production,
        "native_comparison": shared,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("production_archive", type=Path, help="exact N8-production-stage0-evidence.zip")
    parser.add_argument("ledger", type=Path, help="exact N8-instantaneous-rate-ledger.zip")
    parser.add_argument("output", type=Path, help="new JSON output path")
    args = parser.parse_args()
    result = report_for(args.production_archive, args.ledger)
    with args.output.open("x", encoding="utf-8") as file:
        json.dump(plate(result), file, indent=2)
        file.write("\n")


if __name__ == "__main__":
    main()
