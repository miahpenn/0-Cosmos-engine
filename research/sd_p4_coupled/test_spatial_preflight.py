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
    def read(cells, sign, *, derivative):
        return {"absolute_limits_met": sign == "positive"}

    monkeypatch.setattr(spatial_preflight, "evaluate", read)
    assert spatial_preflight.preflight()["retained_total_status"] == "HOLD"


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
