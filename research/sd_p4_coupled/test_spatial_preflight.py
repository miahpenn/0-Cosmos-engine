"""Exercise the coupled-P4 entry point without saved fixtures or solver calls."""

import json

import numpy as np
import pytest

from research.sd_p4_coupled import spatial_preflight


@pytest.mark.parametrize("cells,status", ((216, "HOLD"), (1080, "PASS")))
def test_preflight_routes_both_signs_to_uniform_harness(cells, status):
    paired = spatial_preflight.preflight(cells)
    assert paired["retained_total_status"] == status
    assert paired["qualification"] == "unscored"
    assert paired["scientific_admission"] is False
    assert paired["physical_evolution"] is False
    assert set(paired["cases"]) == {"negative", "positive"}
    positive, negative = (paired["cases"][sign] for sign in ("positive", "negative"))
    for sign, receipt in paired["cases"].items():
        assert (receipt["cells"], receipt["shear_sign"], receipt["radial_derivative"]) == (
            cells, sign, "uniform",
        )
        assert receipt["retained_total_status"] == status
        assert receipt["qualification"] == "unscored"
    for probe in ("fine", "wide", "complex"):
        np.testing.assert_array_equal(
            np.asarray(positive["probes"][probe]) * [-1, 1, -1, 1, -1],
            negative["probes"][probe],
        )


def test_cli_defaults_to_216_hold(capsys):
    spatial_preflight.main([])
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["cells"] == 216
    assert receipt["retained_total_status"] == "HOLD"


def test_mixed_pair_cannot_pass(monkeypatch):
    real_evaluate = spatial_preflight.evaluate

    def read(cells, sign, *, derivative):
        case = real_evaluate(cells, sign, derivative=derivative)
        if sign == "negative":
            case["probes"]["fine"][0][0] = 1.
            case["max_abs"]["fine"][0] = 1.
            case["absolute_limits_met"] = False
            case["retained_total_status"] = "HOLD"
        return case

    monkeypatch.setattr(spatial_preflight, "evaluate", read)
    assert spatial_preflight.preflight(1080)["retained_total_status"] == "HOLD"


@pytest.mark.parametrize("fault,expected", (
    ("sign", "identity mismatch"),
    ("truncated", "incomplete or nonfinite"),
    ("nonfinite", "incomplete or nonfinite"),
    ("integer_minimum", "incomplete or nonfinite float64"),
    ("missing_base", "incomplete or nonfinite"),
    ("missing_rates", "incomplete or nonfinite"),
    ("missing_radii", "incomplete or nonfinite"),
    ("missing_input", "incomplete or nonfinite"),
    ("changed_input", "input digest mismatch"),
    ("wrong_maximum", "maxima mismatch"),
    ("truthy", "verdict mismatch"),
    ("false_pass", "verdict mismatch"),
))
def test_preflight_refuses_a_bad_return(monkeypatch, capsys, fault, expected):
    real_evaluate = spatial_preflight.evaluate

    def read(cells, sign, *, derivative):
        case = real_evaluate(cells, sign, derivative=derivative)
        if sign == "negative":
            if fault == "sign":
                case["shear_sign"] = "positive"
            elif fault == "truncated":
                case["probes"]["fine"].pop()
            elif fault == "nonfinite":
                case["probes"]["complex"][0][4] = float("nan")
            elif fault == "integer_minimum":
                rows = [[0]*5 for _ in range(cells)]
                rows[0][0] = -(2**63)
                case["probes"]["fine"] = rows
                case["absolute_limits_met"] = True
                case["retained_total_status"] = "PASS"
            elif fault.startswith("missing_"):
                key = fault.removeprefix("missing_")
                del case["retained_state" if key == "input" else key]
            elif fault == "changed_input":
                case["retained_state"][0][0] += 1.
            elif fault == "wrong_maximum":
                case["max_abs"]["wide"][0] = 0.
            elif fault == "truthy":
                case["absolute_limits_met"] = 1
            else:
                case["absolute_limits_met"] = True
                case["retained_total_status"] = "PASS"
        return case

    monkeypatch.setattr(spatial_preflight, "evaluate", read)
    with pytest.raises(ValueError, match=expected):
        spatial_preflight.main([])
    assert capsys.readouterr().out == ""


def test_refusal_emits_no_partial_receipt(monkeypatch, capsys):
    calls = []
    real_evaluate = spatial_preflight.evaluate

    def read(cells, sign, *, derivative):
        calls.append(sign)
        if sign == "negative":
            raise ArithmeticError("nonfinite retained case")
        return real_evaluate(cells, sign, derivative=derivative)

    monkeypatch.setattr(spatial_preflight, "evaluate", read)
    with pytest.raises(ArithmeticError, match="nonfinite retained case"):
        spatial_preflight.main([])
    assert calls == ["positive", "negative"]
    assert capsys.readouterr().out == ""
