"""Term-by-term checks of the default-off scalar wall exchange (zero time, no step, no packet path)."""
from dataclasses import replace

import numpy as np
import pytest

from engine.sd_p4_scalar_wall import scalar_wall_exchange
from engine.sd_p4_field_source import _action_terms, prepare_field_stage


def fixture(n=64, wall_L=1.0, wall_T=1.0, centre_N=1.0, curved=1.0):
    f = np.linspace(0, 12, n + 1); r = (f[1:] + f[:-1]) * .5
    nr = lambda x: 1 + .025 * (1 + np.cos(np.pi * x / 12))
    lr = lambda x: 1 + .004 * (1 + np.cos(np.pi * x / 12))
    N, L, T = centre_N * nr(r), wall_L * lr(r), wall_T * lr(r)
    fn, fl, ft = nr(f) / nr(f)[-1], wall_L * lr(f), wall_T * lr(f)
    V = 4 * np.pi / 3 * np.diff(f ** 3) * L * T * T
    # zero wall slope; the cubic piece keeps the last-cell two-hop K q nonzero
    q = np.c_[.2 * np.cos(np.pi * r / 12),
              1.2 + .09 * np.cos(np.pi * r / 6) + curved * .05 * ((r - 12) / 12) ** 2]
    p = V[:, None] * np.c_[.05 * np.cos(np.pi * r / 12), .03 * np.cos(np.pi * r / 6)]
    a = dict(q=q, p=p, radius=12., lapse=N, radial_scale=L, angular_scale=T,
             face_lapse=fn, face_radial_scale=fl, face_angular_scale=ft,
             coarse_face_indices=tuple(range(0, n + 1, 4)), medium=.81, stage_id='scalar-wall',
             clock='i-w1-face', metric_log_rates=np.zeros((4, n)), face_metric_log_rates=np.zeros((3, n + 1)))
    return a, f, r


def stage(**kw):
    a, f, r = fixture(**kw)
    return prepare_field_stage(**a, enabled=True), a, f, r


def post(s, dl, a=None, **kw):
    L_W = 1.0 if a is None else a['face_radial_scale'][-1]       # default fixture has L(W) = 1 exactly
    return scalar_wall_exchange(s, dl, **{'wall_radial_scale': L_W, 'enabled': True, **kw})


def H(a, f, r, width):
    E = _action_terms(f, r, a['q'], a['p'], a['lapse'], a['radial_scale'], a['angular_scale'], a['medium'],
                      fixed_kdk_width=width)
    return float(np.sum(E['legs'])), E


def test_default_off():
    s, *_ = stage()
    with pytest.raises(ValueError):
        scalar_wall_exchange(s, 1e-3, wall_radial_scale=1.0)
    with pytest.raises(ValueError):
        post(s, 1e-3, enabled=1)
    with pytest.raises(ValueError):
        post(s, np.nan)


def test_posts_once_equal_and_opposite_and_reverses():
    s, *_ = stage()
    fw, ww, rb = post(s, 1e-3)
    assert fw == -ww and rb['posted_once']
    assert ww == pytest.approx(rb['posted_force'] * 1e-3, rel=0, abs=0)
    fr, wr, _ = post(s, -1e-3)
    assert (fr, wr) == (-fw, -ww)
    assert post(s, 0.0)[:2] == (-0.0, 0.0)


def test_itemized_legs_against_analytic_endpoint():
    s, a, f, r = stage()
    legs = np.asarray(s.endpoint_legacy_legs)
    h = 12 / len(r)
    _, E = H(a, f, r, np.full(len(r), h))
    N, L, T = a['lapse'][-1], a['radial_scale'][-1], a['angular_scale'][-1]
    dVdy = 4 * np.pi * f[-1] ** 2 * L * T * T
    v2 = np.sum(E['velocity'][-1] ** 2)
    sq, dq = a['q'][-1]; P = sq * sq / 2 + (sq ** 4 + 6 * sq * sq * dq * dq + (dq * dq - 2 * a['medium']) ** 2) / 8
    assert legs[0] == pytest.approx(-N * v2 / (2 * N * N) * dVdy, rel=1e-12)   # dK/dy = -(M v^2/2)/V dV/dy
    assert legs[1] == pytest.approx(N * P * dVdy, rel=1e-12)
    assert legs[2] == 0.0                                                    # k uses interior faces only
    g2 = -E['z_energy'][-1] * dVdy / E['V'][-1]                              # Dot: through M only, fixed h
    assert legs[3] == pytest.approx(g2, rel=1e-10)
    assert abs(g2) > 1e-6 * abs(legs[0] + legs[1])                           # curved control is live


def test_posted_force_is_per_proper_length_with_non_unit_metric():
    for kw in (dict(), dict(wall_L=1.9), dict(wall_T=0.8), dict(centre_N=0.55, wall_L=1.9, wall_T=0.8)):
        s, a, f, r = stage(**kw)
        assert s.exact_discrete_traction_on_wall == pytest.approx(
            -np.sum(s.endpoint_legacy_legs) / a['face_radial_scale'][-1], rel=1e-14)


def test_wrong_g2_sign_and_moving_width_not_posted():
    s, a, f, r = stage()
    legacy = np.asarray(s.endpoint_legacy_legs); moving = np.asarray(s.endpoint_moving_width_legs)
    assert np.sign(legacy[3]) == -np.sign(moving[3]) != 0
    rb = post(s, 1e-3)[2]
    assert rb['posted_force'] == s.exact_discrete_traction_on_wall != rb['moving_width_force']
    assert rb['posted_force'] != rb['w1_face_traction']                      # W1 is a readback only


def test_field_leg_matches_action_change_missing_and_double_fail():
    s, a, f, r = stage()
    h = 12 / len(r); width = np.full(len(r), h)
    H0, _ = H(a, f, r, width)
    for dy in (1e-4, 5e-5):
        f1 = f.copy(); f1[-1] += dy
        H1, _ = H(a, f1, r, width)
        dl = a['face_radial_scale'][-1] * dy
        fw, ww, _ = post(s, dl, a)
        closed = (H1 - H0) - fw                     # field energy change is the posted field work
        assert abs(closed) < 1e-3 * abs(fw)
        assert abs((H1 - H0) - 0.0) > 0.5 * abs(fw)          # missing post fails
        assert abs((H1 - H0) - 2 * fw) > 0.5 * abs(fw)       # double post fails
    # the residual is second order in the displacement
    r1 = H(a, (lambda g: (g.__setitem__(-1, g[-1] + 1e-4), g)[1])(f.copy()), r, width)[0] - H0 \
        - post(s, a['face_radial_scale'][-1] * 1e-4, a)[0]
    r2 = H(a, (lambda g: (g.__setitem__(-1, g[-1] + 5e-5), g)[1])(f.copy()), r, width)[0] - H0 \
        - post(s, a['face_radial_scale'][-1] * 5e-5, a)[0]
    assert 3.5 < r1 / r2 < 4.5


def test_wall_fixed_displacement_posts_nothing():
    s, *_ = stage()
    assert post(s, 0.0)[1] == 0.0


def test_seam_guard_refuses_forged_receipts_and_keeps_force_visible():
    s, a, f, r = stage(wall_L=1.9)
    fw, ww, rb = post(s, 1e-3, a)
    assert rb['posted_force'] == s.exact_discrete_traction_on_wall == -np.sum(s.endpoint_legacy_legs) / 1.9
    assert post(s, 0.0, a)[2]['posted_force'] == rb['posted_force'] != 0.0      # visible at zero displacement
    with pytest.raises(ValueError):
        post(replace(s, clock='i'), 1e-3, a)                                    # wrong clock
    with pytest.raises(ValueError):
        post(s, 1e-3, a, wall_radial_scale=0.0)
    for forged in (dict(exact_discrete_traction_on_wall=s.wall_traction_on_wall),  # W1 readback swapped in
                   dict(exact_discrete_traction_on_wall=np.nan),
                   dict(boundary_field_dH_dcoordinate_wall=0.0)):
        with pytest.raises(ArithmeticError):
            post(replace(s, **forged), 1e-3, a)
    with pytest.raises(ArithmeticError):
        post(s, 1e-3, None)                                                     # wrong L(W) for this stage
    with pytest.raises(ValueError):
        post(replace(s, endpoint_legacy_legs=np.array([np.nan, 0, 0, 0])), 1e-3, a)


def test_reject_overflow_and_sum_preserving_leg_substitution():
    s, *_ = stage()
    assert abs(s.exact_discrete_traction_on_wall) > 1.
    with pytest.raises(ArithmeticError, match="nonfinite scalar wall work"):
        scalar_wall_exchange(s, np.finfo(float).max, wall_radial_scale=1., enabled=True)
    legacy = s.endpoint_legacy_legs
    wrong = legacy.copy()
    wrong[2] = 2 * wrong[3]
    wrong[3] = -wrong[3]
    # The total and stored force can agree even with a false G1/G2 report.
    wrong[0] += float(np.sum(legacy)) - float(np.sum(wrong))
    assert np.sum(legacy) == np.sum(wrong)
    forged = replace(s, endpoint_legacy_legs=wrong)
    with pytest.raises(ArithmeticError, match="G1/G2"):
        scalar_wall_exchange(forged, .25, wall_radial_scale=1., enabled=True)
