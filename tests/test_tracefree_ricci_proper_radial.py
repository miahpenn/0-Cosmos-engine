"""Regression tests for strict-JSON failure evidence in the PIRK L2 observer."""
import json
from pathlib import Path
import re
import subprocess

import numpy as np
import pytest

from tools.audit_tracefree_ricci_proper_radial import _write_strict_json_report, _independent_metric_crosscheck, _d4


def test_nonfinite_diagnostic_failure_still_writes_strict_json(tmp_path):
    report = {
        "status": "diagnostic_crosscheck_failure",
        "errors": ["N=80: nonfinite observer input"],
        "resolution_reports": [
            {
                "resolution": 80,
                "all_checks_pass": False,
                "stage_summaries": [
                    {
                        "stage": "final_implicit_l2_rhs",
                        "finite": False,
                        "independent_metric_crosscheck": {
                            "ricci_gap_max_abs_full": float("nan"),
                            "ricci_gap_peak_full": float("inf"),
                            "direct_d2_hessian_gap_max_abs_full": np.float64("-inf"),
                            "centre_witness": np.array([0.125, np.nan, -np.inf]),
                        },
                    }
                ],
            }
        ],
    }
    output = tmp_path / "report.json"

    _write_strict_json_report(output, report)

    raw = output.read_text(encoding="utf-8")
    decoded = json.loads(
        raw,
        parse_constant=lambda token: pytest.fail(f"non-standard JSON constant: {token}"),
    )
    stage = decoded["resolution_reports"][0]["stage_summaries"][0]
    assert decoded["status"] == "diagnostic_crosscheck_failure"
    assert decoded["errors"] == ["N=80: nonfinite observer input"]
    assert stage["finite"] is False
    metric = stage["independent_metric_crosscheck"]
    assert metric["ricci_gap_max_abs_full"] is None
    assert metric["ricci_gap_peak_full"] is None
    assert metric["direct_d2_hessian_gap_max_abs_full"] is None
    assert metric["centre_witness"] == [0.125, None, None]
    assert "NaN" not in raw
    assert "Infinity" not in raw


def test_manufactured_constant_curvature_regular_profile_is_negative_control():
    from engine.v55_pirk_adapter import vendor_modules
    grid_ops, vacuum, _ = vendor_modules()
    grid = grid_ops.SphericalCellGrid(160, 8.0)
    r = np.asarray(grid.centers, dtype=float)
    k = 1.0e-3
    f = 1.0 / np.sqrt(1.0-k*r*r)
    geometry = vacuum.flat_state(grid)
    geometry.a[:] = f**(4.0/3.0)
    geometry.b[:] = f**(-2.0/3.0)
    geometry.X[:] = f**(-1.0/3.0)
    geometry.alpha[:] = 1.0
    geometry.beta[:] = 0.0
    d1 = lambda values, parity: grid.cell_derivative_fourth(values, parity=parity)
    geometry.Lambda[:] = d1(geometry.a,1)/(2.0*geometry.a*geometry.a)-d1(geometry.b,1)/(geometry.a*geometry.b)+2.0/r*(1.0/geometry.b-1.0/geometry.a)
    terms = vacuum.geometry_terms(grid,geometry)
    capture = {"r":r,"a":geometry.a,"b":geometry.b,"X":geometry.X,"alpha":geometry.alpha,"Lambda":geometry.Lambda,"R":terms["R"],"Rr_r":terms["Rr_r"],"DrDr_alpha":terms["DrDr_alpha"],"lap_alpha":terms["lap_alpha"]}
    arrays, summary = _independent_metric_crosscheck(capture,float(grid.dr))
    interior = r <= 2.0
    assert np.max(np.abs(arrays["ricci_tracefree_metric"][interior])) < 5.0e-6
    assert np.max(np.abs(arrays["ricci_tracefree_vendor"][interior])) < 5.0e-6
    assert np.max(np.abs(arrays["ricci_tracefree_gap"][interior])) < 5.0e-6
    assert summary["ricci_gap_max_abs_centre_i0_i1"] == pytest.approx(np.max(np.abs(arrays["ricci_tracefree_gap"][:2])))
    annulus = summary["ricci_gap_fixed_areal_annulus_R5_R8"]
    assert annulus["count"] > 0 and annulus["max_abs"] is not None

def test_manufactured_nonconstant_regular_profile_matches_nonzero_ricci_oracle():
    """Validate both curvature routes against a smooth profile with nonzero TF Ricci."""
    from engine.v55_pirk_adapter import vendor_modules

    grid_ops, vacuum, _ = vendor_modules()
    grid = grid_ops.SphericalCellGrid(160, 8.0)
    r = np.asarray(grid.centers, dtype=float)

    # Use proper distance ell=r and areal radius R(r)=r(1+c3*r^2).
    # The closed-form radial trace-free Ricci eigenvalue is:
    #   (2/3) * ((R'^2 - 1)/R^2 - R''/R).
    # Unlike the constant-curvature control above, this is nonzero for r>0.
    c3 = 5.0e-2
    areal_exact = r * (1.0 + c3 * r * r)
    areal_prime_exact = 1.0 + 3.0 * c3 * r * r
    areal_second_exact = 6.0 * c3 * r
    tf_ricci_from_derivatives = (2.0 / 3.0) * (
        (areal_prime_exact**2 - 1.0) / areal_exact**2
        - areal_second_exact / areal_exact
    )
    # Algebraically simplify the same oracle to avoid cancellation near r=0:
    # TF Ricci = 2*c3^2*r^2/(1+c3*r^2)^2, hence TF Ricci/r^2 -> 2*c3^2.
    tf_ricci_exact = 2.0 * c3**2 * r**2 / (1.0 + c3 * r**2) ** 2
    tf_ricci_over_r2_exact = 2.0 * c3**2 / (1.0 + c3 * r**2) ** 2
    # The unsimplified expression subtracts O(c3) terms to leave O(c3^2*r^2)
    # at the first cell; allow its ~1e-13 absolute cancellation roundoff. The
    # centre checks below use the stable expression, not this cancellation path.
    assert np.allclose(tf_ricci_from_derivatives, tf_ricci_exact, rtol=1.0e-11, atol=2.0e-13)

    # Represent the same physical metric with the production BSSN
    # determinant-one conformal parameterization:
    # q=R/r, a=q^(-4/3), b=q^(2/3), X=q^(-2/3).
    # This preserves sqrt(a)/X=1, R_areal=r*sqrt(b)/X, and a*b^2=1.
    q_exact = areal_exact / r
    geometry = vacuum.flat_state(grid)
    geometry.X[:] = q_exact ** (-2.0 / 3.0)
    geometry.a[:] = q_exact ** (-4.0 / 3.0)
    geometry.b[:] = q_exact ** (2.0 / 3.0)
    geometry.alpha[:] = 1.0
    geometry.beta[:] = 0.0
    assert np.allclose(geometry.a * geometry.b**2, 1.0, rtol=0.0, atol=1.0e-13)
    assert np.allclose(geometry.a / geometry.X**2, 1.0, rtol=0.0, atol=1.0e-13)
    assert np.allclose(r * np.sqrt(geometry.b) / geometry.X, areal_exact, rtol=1.0e-13, atol=1.0e-13)

    # Parity control: areal radius is odd, while the radial metric factor is
    # even. The declared odd parity differentiates the analytic cubic exactly
    # in the first two cells; deliberately breaking parity must not pass.
    h = float(grid.dr)
    proper_parity_areal_prime = _d4(areal_exact, h, -1, 1)
    broken_parity_areal_prime = _d4(areal_exact, h, +1, 1)
    centre_first_two = np.arange(r.size) < 2
    assert np.max(np.abs(proper_parity_areal_prime[centre_first_two] - areal_prime_exact[centre_first_two])) < 1.0e-10
    assert np.max(np.abs(broken_parity_areal_prime[centre_first_two] - areal_prime_exact[centre_first_two])) > 1.0e-2

    d1 = lambda values, parity: grid.cell_derivative_fourth(values, parity=parity)
    geometry.Lambda[:] = (
        d1(geometry.a, 1) / (2.0 * geometry.a * geometry.a)
        - d1(geometry.b, 1) / (geometry.a * geometry.b)
        + 2.0 / r * (1.0 / geometry.b - 1.0 / geometry.a)
    )
    terms = vacuum.geometry_terms(grid, geometry)
    capture = {
        "r": r,
        "a": geometry.a,
        "b": geometry.b,
        "X": geometry.X,
        "alpha": geometry.alpha,
        "Lambda": geometry.Lambda,
        "R": terms["R"],
        "Rr_r": terms["Rr_r"],
        "DrDr_alpha": terms["DrDr_alpha"],
        "lap_alpha": terms["lap_alpha"],
    }
    arrays, summary = _independent_metric_crosscheck(capture, float(grid.dr))

    # Keep the centre witness distinct: the existing production issue is
    # localized there, whereas this oracle check is for a well-resolved annulus.
    centre = r < 0.2
    annulus = (r >= 1.0) & (r <= 2.0)
    assert np.any(centre) and np.any(annulus)
    assert np.all(np.isfinite(tf_ricci_exact))
    assert np.all(np.isfinite(tf_ricci_over_r2_exact))
    assert np.all(np.isfinite(arrays["ricci_tracefree_metric"]))
    assert np.all(np.isfinite(arrays["ricci_tracefree_vendor"]))
    assert np.max(np.abs(tf_ricci_exact[annulus])) > 1.0e-3

    # Sign control: this profile's radial trace-free Ricci is positive. A
    # globally sign-flipped implementation must fail, not pass on |Ricci|.
    assert np.all(tf_ricci_exact[annulus] > 0.0)
    assert np.all(arrays["ricci_tracefree_metric"][annulus] > 0.0)
    assert np.all(arrays["ricci_tracefree_vendor"][annulus] > 0.0)

    # Explicitly test the first two centre cells against the analytic oracle
    # using TF Ricci/r^2, which has the finite nonzero limit 2*c3^2 at r=0.
    # Keep the signed checks; norms alone would hide a sign error.
    for key in ("ricci_tracefree_metric", "ricci_tracefree_vendor"):
        scaled = arrays[key] / r**2
        centre_error = scaled[centre_first_two] - tf_ricci_over_r2_exact[centre_first_two]
        assert np.all(arrays[key][centre_first_two] > 0.0), f"{key}: wrong centre sign"
        assert np.max(np.abs(centre_error)) < 5.0e-4, f"{key}: centre oracle mismatch {centre_error}"

    # Fourth-order stencils should reproduce this smooth, analytic profile to
    # substantially better than 5% on the annulus.
    atol = 2.0e-4
    metric_error = arrays["ricci_tracefree_metric"][annulus] - tf_ricci_exact[annulus]
    vendor_error = arrays["ricci_tracefree_vendor"][annulus] - tf_ricci_exact[annulus]
    assert np.max(np.abs(metric_error)) < atol
    assert np.max(np.abs(vendor_error)) < atol
    assert summary["ricci_gap_max_abs_centre_i0_i1"] == pytest.approx(
        np.max(np.abs(arrays["ricci_tracefree_gap"][:2]))
    )

def test_manufactured_regular_centre_series_validates_c5_oracle_and_witnesses():
    """Check the r^5 centre-series term with a stable analytic Ricci oracle."""
    from engine.v55_pirk_adapter import vendor_modules

    grid_ops, vacuum, _ = vendor_modules()
    grid = grid_ops.SphericalCellGrid(160, 8.0)
    r = np.asarray(grid.centers, dtype=float)
    x = r**2

    # Proper distance ell=r and areal radius
    # R(ell)=ell+c3*ell^3+c5*ell^5. For
    # Ric_TF^r_r=(2/3)*[(R'^2-1)/R^2 - R''/R], expansion gives
    # (2*c3^2 - 20*c5/3)*r^2 + O(r^4).
    c3 = 5.0e-2
    c5 = -2.0e-4
    q_exact = 1.0 + c3 * x + c5 * x**2
    areal_exact = r * q_exact
    areal_prime_exact = 1.0 + 3.0 * c3 * x + 5.0 * c5 * x**2
    areal_second_exact = r * (6.0 * c3 + 20.0 * c5 * x)

    # Cancellation-stable exact form: factor out r^2 before evaluating.
    centre_polynomial = (
        (3.0 * c3**2 - 10.0 * c5)
        + 4.0 * c3 * c5 * x
        + 5.0 * c5**2 * x**2
    )
    tf_ricci_exact = (2.0 / 3.0) * x * centre_polynomial / q_exact**2
    tf_ricci_over_r2_exact = (2.0 / 3.0) * centre_polynomial / q_exact**2
    centre_coefficient = 2.0 * c3**2 - (20.0 / 3.0) * c5
    assert tf_ricci_over_r2_exact[0] == pytest.approx(centre_coefficient, abs=1.0e-5)
    assert abs(centre_coefficient - 2.0 * c3**2) > 1.0e-3  # c5 is actually exercised.

    # Verify the stable closed form against the unsimplified geometric identity.
    # The latter can lose precision close to the origin, so this tolerance is
    # limited to the analytic identity and is not reused for stencil validation.
    tf_from_derivatives = (2.0 / 3.0) * (
        (areal_prime_exact**2 - 1.0) / areal_exact**2
        - areal_second_exact / areal_exact
    )
    assert np.allclose(tf_from_derivatives, tf_ricci_exact, rtol=1.0e-10, atol=3.0e-13)

    # Same physical geometry in the determinant-one BSSN representation:
    # a*b^2=1, a/X^2=1 (so proper distance is ell=r), and R=r*sqrt(b)/X.
    geometry = vacuum.flat_state(grid)
    geometry.X[:] = q_exact ** (-2.0 / 3.0)
    geometry.a[:] = q_exact ** (-4.0 / 3.0)
    geometry.b[:] = q_exact ** (2.0 / 3.0)
    geometry.alpha[:] = 1.0
    geometry.beta[:] = 0.0
    assert np.allclose(geometry.a * geometry.b**2, 1.0, rtol=0.0, atol=1.0e-13)
    assert np.allclose(geometry.a / geometry.X**2, 1.0, rtol=0.0, atol=1.0e-13)
    assert np.allclose(r * np.sqrt(geometry.b) / geometry.X, areal_exact, rtol=1.0e-13, atol=1.0e-13)

    # Retain an explicit parity-breaking negative control. The r^5 term is
    # smooth and odd; the proper odd-parity stencil should recover R' at the
    # first cells while the deliberately even assignment should not.
    h = float(grid.dr)
    proper_parity_prime = _d4(areal_exact, h, -1, 1)
    broken_parity_prime = _d4(areal_exact, h, +1, 1)
    centre_first_two = np.arange(r.size) < 2
    assert np.max(np.abs(proper_parity_prime[centre_first_two] - areal_prime_exact[centre_first_two])) < 1.0e-8
    assert np.max(np.abs(broken_parity_prime[centre_first_two] - areal_prime_exact[centre_first_two])) > 1.0e-2

    d1 = lambda values, parity: grid.cell_derivative_fourth(values, parity=parity)
    geometry.Lambda[:] = (
        d1(geometry.a, 1) / (2.0 * geometry.a * geometry.a)
        - d1(geometry.b, 1) / (geometry.a * geometry.b)
        + 2.0 / r * (1.0 / geometry.b - 1.0 / geometry.a)
    )
    terms = vacuum.geometry_terms(grid, geometry)
    capture = {
        "r": r,
        "a": geometry.a,
        "b": geometry.b,
        "X": geometry.X,
        "alpha": geometry.alpha,
        "Lambda": geometry.Lambda,
        "R": terms["R"],
        "Rr_r": terms["Rr_r"],
        "DrDr_alpha": terms["DrDr_alpha"],
        "lap_alpha": terms["lap_alpha"],
    }
    arrays, summary = _independent_metric_crosscheck(capture, float(grid.dr))
    annulus = (r >= 1.0) & (r <= 2.0)
    assert np.any(annulus)
    assert np.all(np.isfinite(tf_ricci_exact))
    assert np.all(np.isfinite(tf_ricci_over_r2_exact))
    assert np.max(np.abs(tf_ricci_exact[annulus])) > 1.0e-3

    # The five-point first derivative has a known exact truncation term on
    # this quintic: D4[R] = R' - h^4*R^(5)/30 = R' - 4*c5*h^4.
    # The five-point second derivative is exact for degree-five R because
    # its leading error uses R^(6)=0. Predict the discrete metric-route result
    # independently, rather than incorrectly comparing it to the continuum
    # oracle alone in the first cells where Ricci/r^2 amplifies this term.
    delta_prime = -4.0 * c5 * h**4
    tf_metric_discrete_expected = tf_ricci_exact + (2.0 / 3.0) * (
        2.0 * areal_prime_exact * delta_prime + delta_prime**2
    ) / areal_exact**2
    assert np.allclose(
        arrays["ricci_tracefree_metric"][centre_first_two],
        tf_metric_discrete_expected[centre_first_two],
        rtol=1.0e-8,
        atol=1.0e-10,
    )

    # The centre-scaled continuum oracle remains separately inspectable. Signed
    # centre values are kept as witnesses; the vendor route is not forced to
    # equal a continuum value when its discrete conversion is still under study.
    for key in ("ricci_tracefree_metric", "ricci_tracefree_vendor"):
        assert np.all(np.isfinite(arrays[key][centre_first_two])), f"{key}: nonfinite centre witness"
        assert np.all(np.isfinite(arrays[key][annulus])), f"{key}: nonfinite annulus witness"
        assert np.all(arrays[key][annulus] > 0.0), f"{key}: wrong annulus sign"
        assert np.all(arrays[key][centre_first_two] > 0.0), f"{key}: wrong centre sign"
        scaled = arrays[key] / r**2
        centre_error = scaled[centre_first_two] - tf_ricci_over_r2_exact[centre_first_two]
        assert np.all(np.isfinite(centre_error)), f"{key}: nonfinite c5 centre comparison"
        annulus_error = arrays[key][annulus] - tf_ricci_exact[annulus]
        assert np.max(np.abs(annulus_error)) < 2.0e-4, f"{key}: c5 annulus mismatch"

    assert summary["ricci_gap_max_abs_centre_i0_i1"] == pytest.approx(
        np.max(np.abs(arrays["ricci_tracefree_gap"][:2]))
    )



def test_source_pin_guard_allows_only_additive_native_core_files():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_RUNTIME_HEAD_BLOBS,
        AUTHORIZED_LANE_B_HEAD_BLOBS,
        AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS,
        AUTHORIZED_INITIALIZER_ORIGIN_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        NATIVE_CANDIDATE_PATHS,
        SOURCE_BLOBS,
        _source_blob_matches,
        _unexpected_source_pinned_paths,
    )

    assert _unexpected_source_pinned_paths(sorted(NATIVE_CANDIDATE_PATHS), set()) == []
    assert _unexpected_source_pinned_paths(
        ["engine/native_geometry/evolution.py"], set()
    ) == []
    assert _unexpected_source_pinned_paths(
        ["engine/native_geometry/evolution.py"],
        {"engine/native_geometry/evolution.py"},
    ) == [
        "engine/native_geometry/evolution.py (native candidate exists in pinned source)"
    ]
    assert _unexpected_source_pinned_paths(
        ["engine/native_geometry/geometry.py"],
        {"engine/native_geometry/geometry.py"},
    ) == ["engine/native_geometry/geometry.py (native candidate exists in pinned source)"]
    assert _unexpected_source_pinned_paths(
        ["engine/native_geometry/extra.py"],
        set(),
    ) == ["engine/native_geometry/extra.py"]
    assert _unexpected_source_pinned_paths(
        sorted(AUTHORIZED_RUNTIME_PATHS), set()
    ) == []
    assert AUTHORIZED_RUNTIME_HEAD_BLOBS == {
        "engine/production_kernel.py": "cc4ae0f58dd5df4e05f596f6e677526586956f26",
        "engine/v55_pirk_adapter.py": "be28ceea63fa1b59efc5cc5c460b9df19ae1cbc3",
    }
    assert AUTHORIZED_LANE_B_HEAD_BLOBS == {
        "engine/matter_system.py": "0969f4d996e4f8e0fc5b70a7dff147f024907302",
        "engine/matter_rhs.py": "0153c232ee15b5a9d3dbac37ea858e4d2d730011",
        "engine/scalar_system.py": "e2c2dae9a016b4d6454cf74a9eae8b0167d5733d",
        "engine/production_kernel.py": "1720615628a98a8d7cfc9fcadcc984fe28c88be1",
    }
    for path, authorized_head in AUTHORIZED_RUNTIME_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, historical)
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
        assert not _source_blob_matches(path, historical, "f" * 40, authorized_head)
    for path, authorized_head in AUTHORIZED_LANE_B_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, historical)
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
        assert not _source_blob_matches(path, historical, "f" * 40, authorized_head)

    assert _unexpected_source_pinned_paths(
        ["engine/production_kernel.py", "vendor/unexpected.py"],
        set(),
    ) == ["vendor/unexpected.py"]
    assert AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS == {
        "engine/cmc_gauge.py": "c56c077e1fe339bb0699b79d71d407f26dcb3475",
    }
    for path, authorized_head in AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, historical)
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
        assert not _source_blob_matches(path, historical, "f" * 40, authorized_head)
    assert _unexpected_source_pinned_paths(["engine/cmc_gauge.py"], set()) == []
    assert AUTHORIZED_INITIALIZER_ORIGIN_HEAD_BLOBS == {
        "engine/v55_initial.py": "75e5f2cb7794520ad7d278e17496b9c03fbf635e",
    }
    for path, authorized_head in AUTHORIZED_INITIALIZER_ORIGIN_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
    assert _unexpected_source_pinned_paths(["engine/v55_initial.py"], set()) == []



def test_workflow_shell_allowlist_rejects_unexpected_paths():
    workflow_path = (
        Path(__file__).resolve().parents[1]
        / ".github"
        / "workflows"
        / "tracefree-ricci-proper-radial.yml"
    )
    workflow = workflow_path.read_text(encoding="utf-8")
    line = next(line for line in workflow.splitlines() if "grep -Ev" in line)
    match = re.search(r"grep -Ev '([^']+)' \|\| true", line)
    assert match is not None, "allowlist regex must end before the shell fallback"

    pattern = match.group(1)
    allowed = [
        "engine/native_geometry/__init__.py",
        "engine/native_geometry/constraints.py",
        "engine/native_geometry/geometry.py",
        "engine/native_geometry/operators.py",
        "engine/native_geometry/evolution.py",
        "engine/production_kernel.py",
        "engine/v55_pirk_adapter.py",
        "engine/matter_system.py",
        "engine/matter_rhs.py",
        "engine/scalar_system.py",
    ]
    unexpected = [
        "engine/native_geometry/extra.py",
        "vendor/unexpected.py",
        "requirements.txt",
    ]

    allowed_result = subprocess.run(
        ["grep", "-Ev", pattern],
        input="\n".join(allowed) + "\n",
        capture_output=True,
        text=True,
        check=False,
    )
    assert allowed_result.stdout == ""

    unexpected_result = subprocess.run(
        ["grep", "-Ev", pattern],
        input="\n".join(allowed + unexpected) + "\n",
        capture_output=True,
        text=True,
        check=False,
    )
    assert unexpected_result.stdout.splitlines() == unexpected


def test_local_lane_repair_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        _drop_authorized_off_audit_paths,
    )

    blob = AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS["engine/local.py"]
    assert _drop_authorized_off_audit_paths(["engine/local.py"], lambda p: blob) == []
    assert _drop_authorized_off_audit_paths(["engine/local.py"], lambda p: "0" * 40) == ["engine/local.py"]
    assert _drop_authorized_off_audit_paths(["engine/other.py"], lambda p: blob) == ["engine/other.py"]


def test_true_cmc_reference_repair_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        _drop_authorized_off_audit_paths,
    )

    path = "engine/true_cmc_reference.py"
    blob = AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path]
    assert _drop_authorized_off_audit_paths([path], lambda p: blob) == []
    assert _drop_authorized_off_audit_paths([path], lambda p: "0" * 40) == [path]


def test_ledger_shift_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_LEDGER_SHIFT_HEAD_BLOBS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    assert AUTHORIZED_LEDGER_SHIFT_HEAD_BLOBS == {
        "engine/production_kernel.py": "216ba0a4fbfe2590bf704cae3ddc801dc8655ae0",
        "engine/worldtube.py": "c263a786b2057f4a427243899ae507e8a0c0c8c5",
    }
    for path, authorized_head in AUTHORIZED_LEDGER_SHIFT_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)


def test_sd_quartic_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_SD_QUARTIC_HEAD_BLOBS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    assert AUTHORIZED_SD_QUARTIC_HEAD_BLOBS == {
        "engine/scalar_system.py": "9c5ca6ee296315c1f631bababdd2964b6edc9fde",
        "engine/v55_initial.py": "d127e1f8ff4213eed1eb3369b0f16b66a5e203c7",
    }
    for path, authorized_head in AUTHORIZED_SD_QUARTIC_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)


def test_shared_constants_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        AUTHORIZED_SHARED_CONSTANTS_HEAD_BLOBS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    assert AUTHORIZED_SHARED_CONSTANTS_HEAD_BLOBS == {
        "engine/scalar_system.py": "9898f75a418456b54fa0255a9ca3873ef39af0bc",
        "engine/production_kernel.py": "8c77065e64ef14e50e7fd08e2a8cc165d58e055d",
    }
    for path, authorized_head in AUTHORIZED_SHARED_CONSTANTS_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
    # Re-authorized by the hand-floor removal step 2 (Nov 16 2026), then by the dark-matter replacement (Nov 16 2026);
    # see the tests below. Before step 2: model_constants.py 17851bea202b8748119b3c0c5d40f4c9e6e003e6, cosmos.py
    # f1e9c545f1d5fdc1233a11cf3a2624f33b6eb65c. Step 2: ae93e694193586ea6d2532c49f0f320b1a902e76,
    # 0475446f4cb020bb3c0f30b9bc74e3b711b55fc2. Dark-matter replacement: 65abb1028f51678c04dcb0309828418664614196,
    # 7f7ca759e5678c1f9a4b184cd3426560f3f2bc4e. Then the split following phi (Nov 17 2026).
    assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS["engine/model_constants.py"] == "decb3395d2280e8f40be48ab5eb96693bc30cfd6"
    assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS["engine/cosmos.py"] == "b3167ec972fa9b2511720ed87eb31bd77eda99ec"


def test_hand_floor_step2_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_HAND_FLOOR_STEP2_HEAD_BLOBS,
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _source_blob_matches,
    )

    assert AUTHORIZED_HAND_FLOOR_STEP2_HEAD_BLOBS == {
        "engine/scalar_system.py": "01a440955ccacf9a89bd0d68cec08c984216e9e8",
        "engine/production_kernel.py": "21e40c004938353e9b43bdbc9abf943f1deb5eef",
        "engine/v55_initial.py": "80e73e07916be87cc09abc017c3e16ed45525dc8",
    }
    for path, authorized_head in AUTHORIZED_HAND_FLOOR_STEP2_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
    # step 2's off-audit blobs (model_constants.py ae93e694, cosmos.py 0475446f, run_controls.py e1237ba6) are
    # superseded by the dark-matter replacement: test_sd_dark_matter_replacement_authorization_is_exact_blob.
    for path, old in (("engine/model_constants.py", "ae93e694193586ea6d2532c49f0f320b1a902e76"),
                      ("engine/cosmos.py", "0475446f4cb020bb3c0f30b9bc74e3b711b55fc2"),
                      ("engine/run_controls.py", "e1237ba6462234ef2b196e474f9945a19767b956")):
        assert _drop_authorized_off_audit_paths([path], lambda p, b=old: b) == [path]


def test_sd_dark_matter_replacement_authorization_is_exact_blob():
    """Dark-matter replacement (Nov 16 2026): S-D matter in two parts in the COSMOS lane. cosmos.py, model_constants.py
    and run_controls.py re-authorized as exact head blobs, off-audit (this audit imports none of them)."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        _drop_authorized_off_audit_paths,
    )

    # model_constants.py 65abb102 and cosmos.py 7f7ca759 are superseded by the split following phi (Nov 17 2026):
    # test_sd_split_follows_phi_authorization_is_exact_blob. run_controls.py's blob stands.
    path, blob = "engine/run_controls.py", "c553a80d027d923434356ca37bdfe239c5c672ff"
    assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path] == blob
    assert _drop_authorized_off_audit_paths([path], lambda p: blob) == []
    assert _drop_authorized_off_audit_paths([path], lambda p: "0" * 40) == [path]
    for path, old in (("engine/model_constants.py", "65abb1028f51678c04dcb0309828418664614196"),
                      ("engine/cosmos.py", "7f7ca759e5678c1f9a4b184cd3426560f3f2bc4e")):
        assert _drop_authorized_off_audit_paths([path], lambda p, b=old: b) == [path]


def test_lattice_wall_authorization_is_exact_blob():
    """Zero-flux (lattice-wall) closure, Nov 16 2026: production_kernel.py re-authorised; engine/lattice_wall.py new."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_LATTICE_WALL_HEAD_BLOBS,
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _source_blob_matches,
    )

    assert AUTHORIZED_LATTICE_WALL_HEAD_BLOBS == {
        "engine/production_kernel.py": "2d9a085667b2ef4adc96e32b6d57dbd610ee0eef",
    }
    for path, authorized_head in AUTHORIZED_LATTICE_WALL_HEAD_BLOBS.items():
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
    # lattice_wall.py re-authorized for the pocket fixtures on the wall (Nov 16 2026): see the test below.
    path, blob = "engine/lattice_wall.py", "a3becc6332d384eab3af662ba82d01512e6213e7"
    assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path] == blob
    assert _drop_authorized_off_audit_paths([path], lambda p: blob) == []
    assert _drop_authorized_off_audit_paths([path], lambda p: "0" * 40) == [path]


def test_pocket_fixtures_wall_authorization_is_exact_blob():
    """Pocket fixtures on the lattice wall by default (Nov 16 2026): production_kernel.py and v55_initial.py re-authorised;
    engine/lattice_wall.py re-authorised off-audit."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        AUTHORIZED_POCKET_FIXTURES_WALL_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _source_blob_matches,
    )

    assert AUTHORIZED_POCKET_FIXTURES_WALL_HEAD_BLOBS == {
        "engine/production_kernel.py": "4e6029eb5a7c12a9e905f27a17625325d9ed09ed",
        "engine/v55_initial.py": "9f8b2a038ebd53d1a6e18f0482dba99f4363e1e8",
    }
    for path, authorized_head in AUTHORIZED_POCKET_FIXTURES_WALL_HEAD_BLOBS.items():
        assert path in AUTHORIZED_RUNTIME_PATHS
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
    path, blob = "engine/lattice_wall.py", "a3becc6332d384eab3af662ba82d01512e6213e7"
    assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path] == blob
    assert _drop_authorized_off_audit_paths([path], lambda p: blob) == []
    assert _drop_authorized_off_audit_paths([path], lambda p: "0" * 40) == [path]


def test_sd_split_follows_phi_authorization_is_exact_blob():
    """The split follows phi (Nov 17 2026): the kernel's dust is S-D matter with beta_eff(phi) = BETA_DM f_D(phi).
    scalar_system.py, production_kernel.py and matter_system.py authorised as exact head blobs; cosmos.py and
    model_constants.py re-authorised off-audit."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        AUTHORIZED_SD_SPLIT_FOLLOWS_PHI_HEAD_BLOBS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _source_blob_matches,
    )

    assert AUTHORIZED_SD_SPLIT_FOLLOWS_PHI_HEAD_BLOBS == {
        "engine/scalar_system.py": "503efcf9f9a4189ea39d234d57e110c6a748ae6a",
        "engine/production_kernel.py": "94473996b6c3f6f9bebc25270df4f56a291ed181",
        "engine/matter_system.py": "6f23d05433de7a31581b8ac0c6eef2a745906c54",
    }
    for path, authorized_head in AUTHORIZED_SD_SPLIT_FOLLOWS_PHI_HEAD_BLOBS.items():
        assert path in AUTHORIZED_RUNTIME_PATHS
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)
    off = {"engine/model_constants.py": "decb3395d2280e8f40be48ab5eb96693bc30cfd6",
           "engine/cosmos.py": "b3167ec972fa9b2511720ed87eb31bd77eda99ec"}
    for path, blob in off.items():
        assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path] == blob
        assert _drop_authorized_off_audit_paths([path], lambda p, b=blob: b) == []
        assert _drop_authorized_off_audit_paths([path], lambda p: "0" * 40) == [path]


def test_reconstruction_window_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_RECONSTRUCTION_WINDOW_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    assert AUTHORIZED_RECONSTRUCTION_WINDOW_HEAD_BLOBS == {
        "engine/matter_system.py": "30995d2a879b9131b38e644bb83d9295bd2b9a0a",
    }
    for path, authorized_head in AUTHORIZED_RECONSTRUCTION_WINDOW_HEAD_BLOBS.items():
        assert path in AUTHORIZED_RUNTIME_PATHS
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)


def test_signed_scalar_momentum_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_SIGNED_SCALAR_MOMENTUM_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    assert AUTHORIZED_SIGNED_SCALAR_MOMENTUM_HEAD_BLOBS == {
        "engine/scalar_system.py": "fdfe3003142eadd53d6736e9447cf294c6276f63",
        "engine/v55_initial.py": "2f128586425468acd165a25c2a7c68387895542c",
    }
    for path, authorized_head in AUTHORIZED_SIGNED_SCALAR_MOMENTUM_HEAD_BLOBS.items():
        assert path in AUTHORIZED_RUNTIME_PATHS
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)


def test_w1_supplied_slice_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_W1_SUPPLIED_SLICE_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    assert AUTHORIZED_W1_SUPPLIED_SLICE_HEAD_BLOBS == {
        "engine/v55_initial.py": "f1bb4a4c025bdea0e2c9b701d77f90009053aeb1",
        "engine/production_kernel.py": "7adc5d03ca7124c5fc3919d2b27da9c17786ccca",
    }
    for path, authorized_head in AUTHORIZED_W1_SUPPLIED_SLICE_HEAD_BLOBS.items():
        assert path in AUTHORIZED_RUNTIME_PATHS
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)


def test_eight_node_areal_authorization_is_exact_blob():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_EIGHT_NODE_AREAL_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    assert AUTHORIZED_EIGHT_NODE_AREAL_HEAD_BLOBS == {
        "engine/v55_initial.py": "d613ab44efa6919c6de208a45ac0c2ee8559d25a",
        "engine/production_kernel.py": "849014d34c532b1f142def2b9b30ae02809e81d7",
    }
    for path, authorized_head in AUTHORIZED_EIGHT_NODE_AREAL_HEAD_BLOBS.items():
        assert path in AUTHORIZED_RUNTIME_PATHS
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)



def test_native_v1_static_authorization_exact_blobs():
    """Owner-authorized static transfer and I1–I5; both guards must fail closed."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        _drop_authorized_off_audit_paths,
        _unexpected_source_pinned_paths,
    )

    checkpoint = "engine/native_v1_checkpoint.py"
    runner = "engine/native_v1_research_runner.py"
    expected = {
        runner: "0297097118e31225a65cb1aae26267296390ae15",
        checkpoint: "0a43ab56804a085d760361a7c9a83837ac28ee12",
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
    }
    workflow = (Path(__file__).resolve().parents[1] / ".github" / "workflows"
                / "tracefree-ricci-proper-radial.yml").read_text(encoding="utf-8")
    block = workflow.split("declare -A authorized_off_audit_heads=(", 1)[1].split("\n          )", 1)[0]
    shell_pins = dict(re.findall(
        r'\["(engine/native_v1/[^"]+|engine/native_v1_contract\.py|'
        r'engine/native_v1_adapter\.py|engine/native_v1_step\.py|engine/native_v1_checkpoint\.py|'
        r'engine/native_v1_research_runner\.py)"\]="([0-9a-f]{40})"', block))
    assert shell_pins == expected
    assert {p: s for p, s in AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS.items()
            if p.startswith("engine/native_v1/") or p in ("engine/native_v1_contract.py",
                                                        "engine/native_v1_adapter.py",
                                                        "engine/native_v1_step.py", checkpoint, runner)} == expected
    paths = sorted(expected)
    assert _drop_authorized_off_audit_paths(paths, expected.__getitem__) == []
    for path in paths:
        changed = dict(expected, **{path: "0" * 40})
        assert _drop_authorized_off_audit_paths(paths, changed.__getitem__) == [path]
        assert _unexpected_source_pinned_paths([path], set()) == [path]
    extra = "engine/native_v1/unapproved.py"
    assert _drop_authorized_off_audit_paths([extra], lambda _: next(iter(expected.values()))) == [extra]
    assert _unexpected_source_pinned_paths([extra], set()) == [extra]

    # Execute the actual workflow filtering loop, with only git readback mocked.
    loop = workflow.split('          for path in "${!authorized_off_audit_heads[@]}"; do\n', 1)[1].split("          done\n", 1)[0]
    script = ("set -euo pipefail\n"
              + "declare -A authorized_off_audit_heads=(\n" + block + "\n)\n"
              + "declare -A observed=(\n"
              + "\n".join(f'["{p}"]="{s}"' for p, s in expected.items()) + "\n)\n"
              + 'git() { local p="${2#HEAD:}"; printf "%s\\n" "${observed[$p]:-}"; }\n'
              + 'unexpected="$(printf "%s\\n" "$@")"\n'
              + 'if [[ -n "${MUTATE:-}" ]]; then observed[$MUTATE]="' + "0" * 40 + '"; fi\n'
              + 'if [[ -n "${SIBLING_BLOB:-}" ]]; then observed[$SIBLING_PATH]="$SIBLING_BLOB"; fi\n'
              + 'for path in "${!authorized_off_audit_heads[@]}"; do\n' + loop + 'done\n'
              + 'printf "%s" "$unexpected"\n')
    def remaining(items, mutation="", sibling_blob="",
                  sibling_path="engine/native_v1_stage_adapter.py"):
        import os
        result = subprocess.run(["bash", "-c", script, "guard", *items],
                                env={**os.environ, "MUTATE": mutation,
                                     "SIBLING_BLOB": sibling_blob, "SIBLING_PATH": sibling_path},
                                capture_output=True, text=True, check=True)
        return result.stdout.splitlines()
    assert remaining(paths) == []
    for path in paths:
        assert remaining(paths, path) == [path]
    assert remaining(paths + [extra]) == [extra]
    contract = "engine/native_v1_contract.py"
    for previous in ("10aefd6d18cef35fb1fb06238065829351c87534",
                     "b2a32a25d790b5408d498ed304379b63e892473a"):
        assert _drop_authorized_off_audit_paths([contract], lambda _: previous) == [contract]
    adapter = "engine/native_v1_adapter.py"
    assert _drop_authorized_off_audit_paths([adapter], lambda _: expected[contract]) == [adapter]
    assert _drop_authorized_off_audit_paths([contract], lambda _: expected[adapter]) == [contract]
    sibling = "engine/native_v1_stage_adapter.py"
    assert _drop_authorized_off_audit_paths([sibling], lambda _: expected[adapter]) == [sibling]
    step = "engine/native_v1_step.py"
    assert _drop_authorized_off_audit_paths([sibling], lambda _: expected[step]) == [sibling]
    assert _unexpected_source_pinned_paths([sibling], set()) == [sibling]
    assert remaining(paths + [sibling]) == [sibling]
    assert remaining(paths + [sibling], sibling_blob=expected[step]) == [sibling]
    checkpoint_sibling = "engine/native_v1_checkpoint_sibling.py"
    assert _drop_authorized_off_audit_paths(
        [checkpoint_sibling], lambda _: expected[checkpoint]) == [checkpoint_sibling]
    assert _unexpected_source_pinned_paths([checkpoint_sibling], set()) == [checkpoint_sibling]
    assert remaining(paths + [checkpoint_sibling], sibling_blob=expected[checkpoint],
                     sibling_path=checkpoint_sibling) == [checkpoint_sibling]
    runner_sibling = "engine/native_v1_research_runner_sibling.py"
    assert _drop_authorized_off_audit_paths(
        [runner_sibling], lambda _: expected[runner]) == [runner_sibling]
    assert _unexpected_source_pinned_paths([runner_sibling], set()) == [runner_sibling]
    assert remaining(paths + [runner_sibling], sibling_blob=expected[runner],
                     sibling_path=runner_sibling) == [runner_sibling]


def test_rate_aware_step_off_audit_authorization_is_exact_blob():
    """PR #622 (GEAR G-8): the three campaign-path files are owner-authorized at exact blobs only (run_production.py at #621's)."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        _drop_authorized_off_audit_paths,
    )

    expected = {
        "engine/adaptive_step.py": "ac7276fe64a72f6a98174a591fddcf5b3aefc7ad",
        "engine/campaign.py": "362f24ef06af06cf16371c6aafc86c7427355720",
        # Moved to #621's blob (GEAR G-1, Dec 7 2026): #622's step limit plus the volume_reference block.
        "engine/run_production.py": "39a917ab1d393771185f6d737f06dd0da49dca05",
    }
    for path, blob in expected.items():
        assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path] == blob
    paths = list(expected)
    assert _drop_authorized_off_audit_paths(paths, lambda path: expected[path]) == []
    assert _drop_authorized_off_audit_paths(paths, lambda path: "f" * 40) == paths


def test_g1_volume_readout_authorization_is_exact_blob():
    """PR #621 (GEAR G-1): production_kernel.py on the runtime list, cosmology_observables.py and run_production.py off-audit."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_G1_VOLUME_READOUT_HEAD_BLOBS,
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _source_blob_matches,
    )

    assert AUTHORIZED_G1_VOLUME_READOUT_HEAD_BLOBS == {
        "engine/production_kernel.py": "5f090312d8739ca77ab694a0ae23f6727f3c47f7",
    }
    for path, authorized_head in AUTHORIZED_G1_VOLUME_READOUT_HEAD_BLOBS.items():
        assert path in AUTHORIZED_RUNTIME_PATHS
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, authorized_head)
        assert not _source_blob_matches(path, historical, historical, "f" * 40)

    off_audit = {
        "engine/cosmology_observables.py": "ffd6238d6999012781f345a02e58641294e566ca",
        "engine/run_production.py": "39a917ab1d393771185f6d737f06dd0da49dca05",
    }
    for path, blob in off_audit.items():
        assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path] == blob
    paths = list(off_audit)
    assert _drop_authorized_off_audit_paths(paths, lambda path: off_audit[path]) == []
    assert _drop_authorized_off_audit_paths(paths, lambda path: "f" * 40) == paths


def test_worldtube_wall_authorization_exact_blob_and_path():
    """Exercise both actual Ricci guards with only Git readbacks mocked."""
    import os
    import subprocess
    import textwrap
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        AUTHORIZED_WORLDTUBE_WALL_HEAD_BLOBS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _source_blob_matches,
    )

    path = "engine/worldtube.py"
    old = "c263a786b2057f4a427243899ae507e8a0c0c8c5"
    new = "7dd7ff8ee052156efd6223d2af63070ef7538ab2"
    sibling = "engine/valencia.py"
    assert AUTHORIZED_WORLDTUBE_WALL_HEAD_BLOBS == {path: new}
    assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[path] == old
    workflow = (Path(__file__).resolve().parents[1] / ".github" / "workflows"
                / "tracefree-ricci-proper-radial.yml").read_text(encoding="utf-8")
    guard = workflow.split("      - name: Fail closed on source/vendor drift and physics edits\n", 1)[1]
    guard = textwrap.dedent(guard.split("        run: |\n", 1)[1].split(
        "\n      - name: Run full repository regression suite", 1)[0])
    mock = r'''
git() {
  case "$1" in
    fetch) return 0 ;;
    diff) printf '%s\n' "$CHANGED_PATH" ;;
    rev-parse)
      local path="${2#*:}"
      if [[ "$path" == "vendor/bb-palatini-unified-r0" ]]; then
        printf '%s\n' "$VENDOR_COMMIT"
      elif [[ "$2" == HEAD:* && "$path" == "$CHANGED_PATH" ]]; then
        printf '%s\n' "$CHANGED_BLOB"
      else
        printf '%s\n' "${blobs[$path]:-}"
      fi ;;
    *) return 99 ;;
  esac
}
'''
    for blob in (old, new, "0" * 40):
        match = blob != "0" * 40
        assert _source_blob_matches(path, SOURCE_BLOBS[path], SOURCE_BLOBS[path], blob) is match
        assert _drop_authorized_off_audit_paths([path], lambda _: blob) == ([] if match else [path])
        env = dict(os.environ, SOURCE_COMMIT="historical", VENDOR_COMMIT="vendor",
                   CHANGED_PATH=path, CHANGED_BLOB=blob)
        result = subprocess.run(["bash", "-c", mock + guard], env=env, text=True, capture_output=True)
        assert (result.returncode == 0) is match, result.stdout + result.stderr
    assert not _source_blob_matches(sibling, SOURCE_BLOBS[sibling], SOURCE_BLOBS[sibling], new)
    assert _drop_authorized_off_audit_paths([sibling], lambda _: new) == [sibling]
    for changed in (sibling, "engine/worldtube_sibling.py"):
        env = dict(os.environ, SOURCE_COMMIT="historical", VENDOR_COMMIT="vendor",
                   CHANGED_PATH=changed, CHANGED_BLOB=new)
        result = subprocess.run(["bash", "-c", mock + guard], env=env, text=True, capture_output=True)
        assert result.returncode != 0 and changed in result.stdout, result.stdout + result.stderr


def test_quartic_wall_off_audit_authorization_is_exact():
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_QUARTIC_WALL_HEAD_BLOBS,
        _drop_authorized_off_audit_paths,
    )

    path = "engine/lattice_wall.py"
    blob = "35a4091fbf3a4dbed9a62b7ff88fa435b06c9e26"
    assert AUTHORIZED_QUARTIC_WALL_HEAD_BLOBS == {path: blob}
    drop = _drop_authorized_off_audit_paths
    assert drop([path], lambda _: blob) == []
    assert drop([path], lambda _: blob[:-1] + "b") == [path]
    other = "engine/production_kernel.py"
    assert drop([other], lambda _: blob) == [other]


def test_p3_node_caller_authorizes_only_exact_paths_and_blobs(tmp_path):
    """Run the actual Python and workflow scoped-path filters on committed fixtures."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS,
        AUTHORIZED_P3_NODE_CALLER_HEAD_BLOBS,
        NATIVE_CANDIDATE_PATHS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _unexpected_source_pinned_paths,
    )

    root = Path(__file__).resolve().parents[1]
    reviewed = {
        "engine/sd_populations.py": "6875b6118e6fec5723a7fc83d3ce137eaa55bc04",
        "engine/sd_held_node.py": "76b3605b54ad2a3fea5fdac0231f2edcb37fa266",
        "engine/cosmos_lane_run.py": "3f6e4a232dbad7516e60ef703be370f226cb6807",
    }
    assert AUTHORIZED_P3_NODE_CALLER_HEAD_BLOBS == reviewed
    historical_path = "engine/sd_populations.py"
    historical_blob = "88bc44071f492b67350e7aac897b8c5c3a67b849"
    assert AUTHORIZED_OFF_AUDIT_REPAIR_HEAD_BLOBS[historical_path] == historical_blob
    assert _drop_authorized_off_audit_paths([historical_path], lambda _: historical_blob) == []
    assert not set(reviewed) & (set(SOURCE_BLOBS) | set(NATIVE_CANDIDATE_PATHS))
    contents = {path: (root / path).read_bytes() for path in reviewed}

    workflow = (root / ".github/workflows/tracefree-ricci-proper-radial.yml").read_text()
    begin = '          changed="$(git diff --name-only "$SOURCE_COMMIT" HEAD -- engine vendor .gitmodules requirements.txt)"'
    end = "          for path in engine/native_geometry/__init__.py"
    assert workflow.count(begin) == 1 and workflow.count(end) == 1
    # Exercise the workflow's real regex, exact-blob maps, filters and rejection,
    # without entering its independent baseline checks or numerical diagnostic.
    scoped = workflow[workflow.index(begin):workflow.index(end)]
    assert f'["{historical_path}"]="{historical_blob}"' in scoped
    shell = 'set -euo pipefail\nSOURCE_COMMIT="$1"\n' + scoped

    def git(*args):
        return subprocess.check_output(
            ["git", "-c", "user.name=P3 Fixture", "-c", "user.email=fixture@example.invalid",
             "-c", "commit.gpgsign=false", *args],
            cwd=tmp_path, text=True,
        ).strip()

    git("init", "--quiet", "--object-format=sha1")
    git("commit", "--quiet", "--allow-empty", "-m", "Fixture baseline")
    source = git("rev-parse", "HEAD")
    extra = "engine/p3_node_unlisted_extra.py"
    cases = [("all approved paths and blobs", contents, [])]
    for path, content in contents.items():
        mutated = bytes((content[0] ^ 1,)) + content[1:]
        sibling = path.removesuffix(".py") + "_unlisted_sibling.py"
        other = next(p for p in reviewed if p != path)
        cases.extend((
            (f"mutated {path}", {**contents, path: mutated}, [path]),
            (f"wrong approved blob at {path}", {**contents, path: contents[other]}, [path]),
            (f"approved blob at {sibling}", {**contents, sibling: content}, [sibling]),
        ))
    cases.append(("approved paths plus extra file", {**contents, extra: b"not authorized\n"}, [extra]))
    for label, files, expected in cases:
        git("checkout", "--quiet", "--detach", source)
        for name, data in files.items():
            target = tmp_path / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        git("add", "--", *files)
        git("commit", "--quiet", "-m", label)
        for path, approved in reviewed.items():
            assert (git("rev-parse", f"HEAD:{path}") == approved) == (
                files[path] == contents[path]
            ), label
        changed = git("diff", "--name-only", source, "HEAD", "--",
                      "engine", "vendor", ".gitmodules", "requirements.txt").splitlines()
        remaining = _drop_authorized_off_audit_paths(
            changed, lambda candidate: git("rev-parse", f"HEAD:{candidate}")
        )
        assert _unexpected_source_pinned_paths(remaining, set()) == expected, label

        check = subprocess.run(
            ["bash", "-c", shell, "p3-workflow-scope", source],
            cwd=tmp_path, text=True, capture_output=True, check=False,
        )
        assert check.stderr == "", (label, check.stderr)
        assert check.returncode == (1 if expected else 0), (label, check.stdout)
        want = ["Unexpected production/vendor/dependency changes:", *expected] if expected else []
        assert check.stdout.splitlines() == want, label


def _check_p4_exact_permits(tmp_path, expected, shell_map, *, current_heads=None):
    """Exercise the full workflow's two gate checks with exact byte-derived hashes."""
    import os
    import shlex
    import textwrap
    from tools.audit_tracefree_ricci_proper_radial import (
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _source_blob_matches,
        _unexpected_source_pinned_paths,
    )

    root = Path(__file__).resolve().parents[1]
    workflow = (root / ".github/workflows/tracefree-ricci-proper-radial.yml").read_text()
    guard = workflow.split("      - name: Fail closed on source/vendor drift and physics edits\n",1)[1]
    guard = textwrap.dedent(guard.split("        run: |\n",1)[1].split(
        "\n      - name: Run full repository regression suite",1)[0])
    block = guard.split(f"declare -A {shell_map}=(\n",1)[1].split("\n)",1)[0]
    assert dict(re.findall(r'\["([^"]+)"\]="([0-9a-f]{40})"',block)) == expected
    mock = r'''
git() {
  case "$1" in
    fetch) return 0 ;;
    diff) printf '%s\n' "$CHANGED_PATHS" ;;
    rev-parse)
      local path="${2#*:}"
      if [[ "$path" == vendor/bb-palatini-unified-r0 ]]; then
        printf '%s\n' "$VENDOR_COMMIT"
      elif [[ "$2" == HEAD:* && -n "${fixture_heads[$path]:-}" ]]; then
        printf '%s\n' "${fixture_heads[$path]}"
      else
        printf '%s\n' "${blobs[$path]:-}"
      fi ;;
    *) return 99 ;;
  esac
}
'''
    def check_workflow(heads, changed):
        fixtures = "declare -A fixture_heads=(\n" + "".join(
            f"[{shlex.quote(path)}]={shlex.quote(blob)}\n" for path,blob in heads.items()
        ) + ")\n"
        return subprocess.run(
            ["bash","-c",fixtures+mock+guard], text=True, capture_output=True, check=False,
            env=dict(os.environ,SOURCE_COMMIT="fixture-baseline",VENDOR_COMMIT="fixture-vendor",
                     CHANGED_PATHS="\n".join(sorted(changed))),
        )

    def python_unexpected(heads, changed):
        for path,base in SOURCE_BLOBS.items():
            if not _source_blob_matches(path,base,base,heads.get(path,base)):
                return [path]
        remaining = _drop_authorized_off_audit_paths(changed,heads.__getitem__)
        return _unexpected_source_pinned_paths(remaining,set())

    approved = check_workflow(expected,expected)
    assert approved.returncode == 0 and approved.stderr == "", approved.stdout+approved.stderr
    assert python_unexpected(expected,list(expected)) == []

    for path,blob in expected.items():
        raw = (root/path).read_bytes()
        current = (current_heads or {}).get(path, blob)
        assert subprocess.check_output(["git","hash-object",str(root/path)],text=True).strip() == current
        original = tmp_path/Path(path).name
        original.write_bytes(bytes((raw[0]^1,))+raw[1:])
        mutation = subprocess.check_output(["git","hash-object",str(original)],text=True).strip()
        assert mutation != blob
        sibling = path.removesuffix(".py")+"_unlisted_sibling.py"
        extra = "engine/p4_zero_step_unlisted_extra.py"
        other_hash = next((b for p,b in expected.items() if p != path), "f" * 40)
        cases = (
            ({path:mutation}, [path], path),
            ({path:other_hash}, [path], path),
            ({sibling:blob}, [sibling], sibling),
            ({path:blob,extra:mutation}, [path,extra], extra),
        )
        for heads,changed,rejected in cases:
            assert python_unexpected(heads,changed) == [rejected]
            result = check_workflow(heads,changed)
            assert result.returncode == 1 and result.stderr == "", result.stdout+result.stderr
            assert rejected in result.stdout, result.stdout

def test_p4_zero_step_authorizes_only_four_exact_paths(tmp_path):
    """Check both gate implementations without fetching or running the Ricci diagnostic."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_P4_ZERO_STEP_HEAD_BLOBS,
        SOURCE_BLOBS,
    )

    expected = {
        "engine/sd_p4_zero_step.py": "65dddcf0f94f072770f1d7ec88158b8f589a7222",
        "engine/scalar_system.py": "26f908fce2623f2bd239670da3e5b4fd3dd27492",
        "engine/v55_matter.py": "b54f30923c0815c89a2a982ac49b129a5cddca97",
        "engine/v55_pirk_adapter.py": "2d37b7e4f2661632b5faa21247ccf94ecd014586",
    }
    assert AUTHORIZED_P4_ZERO_STEP_HEAD_BLOBS == expected
    assert set(expected) & set(SOURCE_BLOBS) == {
        "engine/scalar_system.py", "engine/v55_matter.py", "engine/v55_pirk_adapter.py"
    }
    _check_p4_exact_permits(
        tmp_path, expected, "authorized_p4_zero_step_heads",
        current_heads={"engine/sd_p4_zero_step.py": "d935f605b07b017f67c6ccb4b29010ccfb5b128a"},
    )


def test_bound_wall_source_authorizes_only_the_reviewed_blob(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_P4_BOUND_WALL_SOURCE_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
    )

    path = "engine/sd_p4_zero_step.py"
    expected = {path: "d935f605b07b017f67c6ccb4b29010ccfb5b128a"}
    assert AUTHORIZED_P4_BOUND_WALL_SOURCE_HEAD_BLOBS == expected
    assert path not in SOURCE_BLOBS and path not in AUTHORIZED_RUNTIME_PATHS
    _check_p4_exact_permits(tmp_path, expected, "authorized_p4_bound_wall_source_heads")


def test_p4_stage_consumer_authorizes_only_three_exact_paths(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS,
        AUTHORIZED_P4_STAGE_CONSUMER_HEAD_BLOBS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    expected = {
        "engine/cmc_gauge.py": "41079b97f44a4366ef1fc06e3511a0604d91dd44",
        "engine/stress_energy.py": "c28aeb13dbe6d3ceaa0c6b3b0d5f793b96ead112",
        "engine/sd_p4_stage_source.py": "571d9f07f5877d5bdf6c77a425388a9e4c607c5e",
    }
    assert AUTHORIZED_P4_STAGE_CONSUMER_HEAD_BLOBS == expected
    assert set(expected) & set(SOURCE_BLOBS) == {"engine/cmc_gauge.py", "engine/stress_energy.py"}
    for path in set(expected) & set(SOURCE_BLOBS):
        historical = SOURCE_BLOBS[path]
        assert _source_blob_matches(path, historical, historical, expected[path])
        assert not _source_blob_matches(path, historical, expected[path], expected[path])
    path = "engine/cmc_gauge.py"
    historical = SOURCE_BLOBS[path]
    assert _source_blob_matches(path, historical, historical,
                                AUTHORIZED_CMC_CENTRE_ROW_HEAD_BLOBS[path])
    # Continue to probe the old allow-list while verifying the bytes present on
    # this head for the single superseded stage-source path.
    _check_p4_exact_permits(
        tmp_path, expected, "authorized_p4_stage_consumer_heads",
        current_heads={"engine/sd_p4_stage_source.py": "62935d0de5ba2ac45bf44b03c13236c98576f8cc"},
    )


def test_p4_native_caller_authorizes_only_two_exact_paths(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_N8_HEAD_BLOBS,
        AUTHORIZED_P4_NATIVE_CALLER_HEAD_BLOBS,
        SOURCE_BLOBS,
        _source_blob_matches,
    )

    expected = {
        "engine/production_kernel.py": "b6853ab6c0c0b4f9b1e22e6760fd340fa6c5832f",
        "engine/sd_p4_stage_source.py": "62935d0de5ba2ac45bf44b03c13236c98576f8cc",
    }
    assert AUTHORIZED_P4_NATIVE_CALLER_HEAD_BLOBS == expected
    path = "engine/production_kernel.py"
    assert set(expected) & set(SOURCE_BLOBS) == {path}
    historical = SOURCE_BLOBS[path]
    assert _source_blob_matches(path, historical, historical, expected[path])
    assert _source_blob_matches(path, historical, historical, AUTHORIZED_N8_HEAD_BLOBS[path])
    assert not _source_blob_matches(path, historical, expected[path], expected[path])
    # Keep probing this historical permit; the kernel on this head is the F32 blob below.
    _check_p4_exact_permits(tmp_path, expected, "authorized_p4_native_caller_heads",
                            current_heads={path: "a7c4852fb724ce6d7086706d3b377298a074ad30"})


def test_dust_shell_authorizes_only_two_exact_paths(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_DUST_SHELL_HEAD_BLOBS, SOURCE_BLOBS, _source_blob_matches)

    path = "engine/production_kernel.py"
    expected = {
        path: "a7c4852fb724ce6d7086706d3b377298a074ad30",
        "engine/dust_shell.py": "504f468b6033b4e4df2ffb3ba68fa35c36aeab91",
    }
    assert AUTHORIZED_DUST_SHELL_HEAD_BLOBS == expected
    assert set(expected) & set(SOURCE_BLOBS) == {path}
    historical = SOURCE_BLOBS[path]
    assert _source_blob_matches(path, historical, historical, expected[path])
    assert not _source_blob_matches(path, historical, expected[path], expected[path])
    _check_p4_exact_permits(tmp_path, expected, "authorized_dust_shell_heads")


@pytest.mark.parametrize("present", ((), (0,), (1,), (0, 1)))
def test_the_two_dust_shell_blobs_are_permitted_only_together(present):
    import textwrap
    from tools.audit_tracefree_ricci_proper_radial import AUTHORIZED_DUST_SHELL_HEAD_BLOBS, _dust_shell_pair_complete

    items = list(AUTHORIZED_DUST_SHELL_HEAD_BLOBS.items())
    heads = {path: blob if i in present else "f" * 40 for i, (path, blob) in enumerate(items)}
    allowed = len(present) in (0, 2)
    assert _dust_shell_pair_complete(heads.get) == allowed
    workflow = (Path(__file__).resolve().parents[1] / ".github/workflows/tracefree-ricci-proper-radial.yml").read_text()
    permit = "declare -A authorized_dust_shell_heads=(" + workflow.split(
        "declare -A authorized_dust_shell_heads=(", 1)[1].split("\n          )", 1)[0] + "\n)\n"
    guard = textwrap.dedent("          # The two F32 blobs" + workflow.split("          # The two F32 blobs", 1)[1].split(
        "          for path in engine/native_geometry", 1)[0])
    mock = "git() { case \"$2\" in " + " ".join(f"HEAD:{p}) echo {b} ;;" for p, b in heads.items()) + " esac; }\n"
    run = subprocess.run(["bash", "-c", permit + mock + guard], text=True, capture_output=True)
    assert run.stderr == "" and (run.returncode == 0) == allowed
    assert ("Incomplete F32 pair" in run.stdout) != allowed


def test_p4_wall_install_authorizes_only_the_reviewed_blob(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_P4_WALL_INSTALL_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
    )

    path = "engine/sd_p4_wall_install.py"
    expected = {path: "f14d82c451a8977e4d8be3f71e81573d86bcc87e"}
    assert AUTHORIZED_P4_WALL_INSTALL_HEAD_BLOBS == expected
    assert path not in SOURCE_BLOBS and path not in AUTHORIZED_RUNTIME_PATHS
    _check_p4_exact_permits(tmp_path, expected, "authorized_p4_wall_install_heads")


def test_p4_reflecting_field_authorizes_only_the_reviewed_blobs(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_P4_REFLECTING_FIELD_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
    )

    expected = {
        "engine/sd_p4_field_source.py": "03ed1a5aa7759b6decee32773cd56c084949db4d",
        "engine/sd_p4_field_observer.py": "fae974c3a0daf11be7a612cb1475729a98f705f8",
        "engine/sd_p4_scalar_wall.py": "bcb01991846a64ebbf058916c3011fa57f034996",
        "engine/sd_p4_coupled_step.py": "58600f50471a449e2399aedf78b0dd5835fec429",
        "engine/sd_p4_coupled_restart.py": "1fdd37e17b044a3d1597e4c0770c21d016d60e2e",
    }
    assert AUTHORIZED_P4_REFLECTING_FIELD_HEAD_BLOBS == expected
    for path in expected:
        assert path not in SOURCE_BLOBS and path not in AUTHORIZED_RUNTIME_PATHS
    _check_p4_exact_permits(tmp_path, expected, "authorized_p4_reflecting_field_heads")


def test_p4_constrained_step_authorizes_only_the_reviewed_blobs(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_P4_CONSTRAINED_STEP_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
    )

    expected = {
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
    assert AUTHORIZED_P4_CONSTRAINED_STEP_HEAD_BLOBS == expected
    for path in expected:
        assert path not in SOURCE_BLOBS and path not in AUTHORIZED_RUNTIME_PATHS
    _check_p4_exact_permits(tmp_path, expected, "authorized_p4_constrained_step_heads")


def test_p4_packet_step_authorizes_only_the_reviewed_blobs(tmp_path):
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_P4_PACKET_STEP_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
    )

    expected = {
        "engine/sd_p4_packet_step.py": "3999160192bf7972b9565e8adeef07dc9e684ae6",
        "engine/sd_p4_scalar_step.py": "edf90549fcc35ba01779cdd665c329145246918c",
    }
    assert AUTHORIZED_P4_PACKET_STEP_HEAD_BLOBS == expected
    for path in expected:
        assert path not in SOURCE_BLOBS and path not in AUTHORIZED_RUNTIME_PATHS
    _check_p4_exact_permits(tmp_path, expected, "authorized_p4_packet_step_heads")


@pytest.mark.parametrize(("stem", "pinned"), [
    ("sd_p4_step", "f567dc715a96ad6e9a5046150f7a3956df36857a"),
    ("sd_p4_force_step", "91fd79b31f2e795d24c415e70077a52607a5e30c"),
    ("sd_p4_centre_step", "4fd7452afdb190d5ba555b7596115b2d195c80af"),
    ("sd_p4_open_step", "12879d71fe78b52c9f09dc767a7bbebb4fd22eb1"),
    ("sd_p4_matched_step", "b01cfe8fbbc3b7307c85e0b767a3ac4211e8934c"),
    ("sd_p4_gradient_step", "ca0c26c8a1535654a39a00eb55e56a0b9cf8a683"),
])
def test_p4_frozen_stepper_guard_is_exact(tmp_path, stem, pinned):
    """Run both off-audit filters with real Git blobs, not the Ricci simulation."""
    from tools.audit_tracefree_ricci_proper_radial import (
        AUTHORIZED_P4_FROZEN_STEPPER_HEAD_BLOBS,
        AUTHORIZED_RUNTIME_PATHS,
        SOURCE_BLOBS,
        _drop_authorized_off_audit_paths,
        _unexpected_source_pinned_paths,
    )

    root = Path(__file__).resolve().parents[1]
    path = f"engine/{stem}.py"
    assert AUTHORIZED_P4_FROZEN_STEPPER_HEAD_BLOBS == {
        "engine/sd_p4_step.py": "f567dc715a96ad6e9a5046150f7a3956df36857a",
        "engine/sd_p4_force_step.py": "91fd79b31f2e795d24c415e70077a52607a5e30c",
        "engine/sd_p4_centre_step.py": "4fd7452afdb190d5ba555b7596115b2d195c80af",
        "engine/sd_p4_open_step.py": "12879d71fe78b52c9f09dc767a7bbebb4fd22eb1",
        "engine/sd_p4_matched_step.py": "b01cfe8fbbc3b7307c85e0b767a3ac4211e8934c",
        "engine/sd_p4_gradient_step.py": "ca0c26c8a1535654a39a00eb55e56a0b9cf8a683",
    }
    assert path not in SOURCE_BLOBS and path not in AUTHORIZED_RUNTIME_PATHS
    data = (root / path).read_bytes()
    mutated = data + b"\n"
    sibling = f"engine/{stem}_sibling.py"
    extra = f"engine/{stem}_extra.py"

    workflow = (root / ".github/workflows/tracefree-ricci-proper-radial.yml").read_text()
    start = '          changed="$(git diff --name-only "$SOURCE_COMMIT" HEAD -- engine vendor .gitmodules requirements.txt)"'
    end = "          for path in engine/native_geometry/__init__.py"
    assert workflow.count(start) == workflow.count(end) == 1
    guard = 'set -euo pipefail\nSOURCE_COMMIT="$1"\n' + workflow[workflow.index(start):workflow.index(end)]

    def git(*args):
        return subprocess.check_output(
            ["git", "-c", "user.name=P4 Fixture", "-c", "user.email=fixture@example.invalid",
             "-c", "commit.gpgsign=false", *args],
            cwd=tmp_path, text=True,
        ).strip()

    git("init", "--quiet", "--object-format=sha1")
    git("commit", "--quiet", "--allow-empty", "-m", "Frozen fixture baseline")
    source = git("rev-parse", "HEAD")
    cases = (
        ({path: data}, []),
        ({path: mutated}, [path]),
        ({sibling: data}, [sibling]),
        ({path: data, extra: b"not authorized\n"}, [extra]),
    )
    for files, rejected in cases:
        git("checkout", "--quiet", "--detach", source)
        for name, payload in files.items():
            target = tmp_path / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(payload)
        git("add", "--", *files)
        git("commit", "--quiet", "-m", "Exact P4 permit fixture")
        def head(p):
            return git("rev-parse", f"HEAD:{p}")
        for p, payload in files.items():
            assert (head(p) == pinned) == (payload == data)
        changed = git("diff", "--name-only", source, "HEAD", "--", "engine").splitlines()
        remaining = _drop_authorized_off_audit_paths(changed, head)
        assert _unexpected_source_pinned_paths(remaining, set()) == rejected
        result = subprocess.run(["bash", "-c", guard, "p4-frozen-guard", source],
                                cwd=tmp_path, text=True, capture_output=True, check=False)
        assert result.stderr == "", result.stderr
        assert result.returncode == bool(rejected), result.stdout
        want = ["Unexpected production/vendor/dependency changes:", *rejected] if rejected else []
        assert result.stdout.splitlines() == want
