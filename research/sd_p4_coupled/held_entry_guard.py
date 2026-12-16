"""Pytest plugin for explicitly selected solver-free checks on saved states."""
import sys

import pytest

HELD = frozenset("""
    initialize build_initial_data solve solve_banded wall_lapse_shape solve_wall_lapse
    solve_cmc_lapse _solve_lapse_for_state _project_kdot_from_weights _condition
    _condition_trial direct _diagnose diagnostics _rates _rhs _wall_rhs geometry_stage_terms
    scalar_rhs_arrays primary_l2_rhs trial_rhs primary_l3_with_matter lambda_l3_with_matter
    advance step _transaction write_checkpoint_npz publish install wall_species_rhs species_rhs
    _apply_outer_light_boundary
""".split())
PREFIXES = ("engine", "numpy", "scipy", "wall_", "check_wall_", "research.sd_p4_coupled",
            "one_step", "r0_", "vacuum_bssn")


def pytest_sessionstart(session):
    previous = sys.getprofile()
    if previous is not None:
        raise RuntimeError("held-entry checks require an unprofiled process")
    attempted = []
    session.p4_held_entries = attempted

    def guard(frame, event, _):
        if event == "call":
            name = frame.f_code.co_name
            module = frame.f_globals.get("__name__", "")
            if name in HELD and module.startswith(PREFIXES):
                attempted.append(f"{module}.{name}")
                pytest.exit("P4 held entry reached: " + attempted[-1], returncode=1)

    sys.setprofile(guard)


def pytest_sessionfinish(session, exitstatus):
    sys.setprofile(None)
    if session.p4_held_entries:
        session.exitstatus = 1


def pytest_terminal_summary(terminalreporter):
    attempted = terminalreporter._session.p4_held_entries
    terminalreporter.write_line(f"P4 held entries attempted: {len(attempted)} {attempted}")
