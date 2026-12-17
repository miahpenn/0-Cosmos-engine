"""Regression checks for the standalone P4 synthetic research entry point."""

import json

import numpy as np
import pytest

from engine.lattice_wall import _poly_weights

from ._p4_retained import FACE_VALUE, WALL_NEUMANN, WALL_VALUE, _d4, _d6_inner
from .p4_spatial import _closed_r13, _probe_retained, evaluate, main


def test_reflected_seven_point_moments():
    cells = 216
    radius = (cells - np.arange(-2, cells + 2) - .5)
    score = radius[4:-2] < 3
    for degree in (0, 2, 4, 6):
        measured = _d6_inner(radius**degree, 1)[score]
        expected = degree * radius[4:-2][score] ** (degree - 1)
        np.testing.assert_array_equal(measured, expected)
    r = radius[4:-2][score]
    np.testing.assert_array_equal(_d6_inner(radius**8, 1)[score] - 8 * r**7, 288 * r)


def test_wall_weights_match_the_existing_quartics():
    np.testing.assert_array_equal(WALL_NEUMANN, _poly_weights(2, False)[:, :4])
    np.testing.assert_array_equal(WALL_VALUE, _poly_weights(2, True)[:, :4])
    np.testing.assert_array_equal(FACE_VALUE, _poly_weights(2, True)[:, 4])


def test_checkerboard_and_modulated_checkerboard():
    j = -np.arange(-2, 218)
    phase = np.where(j % 2, -1, 1)
    probe = 50
    assert _d4(phase, 1)[probe] == 0
    assert _d6_inner(phase, 1)[probe - 2] == 0
    assert _d4(phase*j, 1)[probe] == -5 / 3
    assert _d6_inner(phase*j, 1)[probe - 2] == -11 / 5


def test_uniform_change_preserves_outer_rates_and_fixed_reader_gap():
    state = _closed_r13(216, "positive")
    hold = state.tobytes()
    baseline = _probe_retained(state, derivative="baseline")
    uniform = _probe_retained(state, derivative="uniform")

    assert state.tobytes() == hold
    np.testing.assert_array_equal(baseline[0], uniform[0])
    np.testing.assert_array_equal(baseline[1], uniform[1])
    np.testing.assert_array_equal(baseline[2][:, :2], uniform[2][:, :2])
    np.testing.assert_array_equal(baseline[2][[0, 1, 2, 5, 6]], uniform[2][[0, 1, 2, 5, 6]])

    base, new = baseline[4]["complex"], uniform[4]["complex"]
    np.testing.assert_allclose(base[:, 0] - base[:, 2], new[:, 0] - new[:, 2], atol=2e-16, rtol=0)
    np.testing.assert_array_equal(base[-2:, 0], new[-2:, 0])
    np.testing.assert_array_equal(base[-2:, 2], new[-2:, 2])
    assert np.all(base[-2:, 1] != new[-2:, 1])
    assert not np.isclose(baseline[3], uniform[3], rtol=0, atol=1e-12)


@pytest.mark.parametrize("shear_sign", ("positive", "negative"))
def test_total_ceilings_are_resolution_specific(shear_sign):
    coarse = evaluate(216, shear_sign, derivative="uniform")
    fine = evaluate(1080, shear_sign, derivative="uniform")

    assert coarse["absolute_limits_met"] is False
    assert fine["absolute_limits_met"] is True
    assert coarse["retained_total_status"] == "HOLD"
    assert fine["retained_total_status"] == "PASS"
    assert fine["qualification"] == "unscored"
    assert fine["scientific_admission"] is False
    assert fine["physical_evolution"] is False
    assert fine["row_order"] == "centre_first"
    assert np.all(np.diff(fine["radii"]) > 0)
    assert np.asarray(fine["probes"]["complex"]).shape == (1080, 5)


@pytest.mark.parametrize("derivative", ("baseline", "uniform"))
def test_shear_reversal_parity(derivative):
    positive = evaluate(216, "positive", derivative=derivative)
    negative = evaluate(216, "negative", derivative=derivative)
    # H′ and C′ are odd in the shear sign. M′ is even.
    parity = np.array([-1, 1, -1, 1, -1])
    for name, rows in positive["probes"].items():
        np.testing.assert_array_equal(np.asarray(rows) * parity, negative["probes"][name])


def test_zero_direction_and_invalid_input():
    state = np.zeros((6, 216))
    base, connection, rates, slope, probes = _probe_retained(state, derivative="uniform")
    assert not (base.any() or connection.any() or rates.any() or slope)
    assert all(not rows.any() for rows in probes.values())
    state[0, 10] = np.nan
    with pytest.raises(ValueError, match="invalid retained"):
        _probe_retained(state, derivative="uniform")
    with pytest.raises(ValueError, match="unsupported"):
        evaluate(24, "positive", derivative="uniform")
    with pytest.raises(ValueError, match="unknown shear sign"):
        evaluate(216, "zero", derivative="uniform")
    with pytest.raises(ValueError, match="unknown radial derivative"):
        evaluate(216, "positive", derivative="other")


def test_cli_publishes_hold_without_scientific_admission(capsys):
    main(["--cells", "216", "--shear", "positive", "--radial-derivative", "baseline"])
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["absolute_limits_met"] is False
    assert receipt["qualification"] == "unscored"
    assert receipt["scientific_admission"] is False
