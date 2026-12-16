"""Callable zero-time witnesses for the passive wall-stage draft. No CLI."""
from copy import deepcopy
from dataclasses import replace
from math import pi

import numpy as np

import check_wall_bounded as bounded
import check_wall_direct_comparison as reference
import check_wall_gate0 as gate
from engine.model_constants import BETA_DM, KAPPA
from wall_stage import condition, raw_projection


def _physical(state):
    return (gate.physical_bytes(state.grid, state.geometry, state.scalars,
                                state.matter), state.t, state.tau, state.e_folds)


def _result(out):
    return (out.state.geometry.alpha.tobytes(), out.kdot.hex(),
            out.alpha_face.hex(), out.raw, out.binding[3])


def _q(state, packets):
    binding = bounded._binding(state, packets)
    coef, total = bounded._coefficients(state, packets, binding)
    return coef[1], raw_projection(state, binding, coef, total)


def _nodal_oracle(state, spec):
    # Independent triangular hats and radial mass shell, not _support/_mass.
    g, q, f = state.grid, state.geometry, state.scalars
    _, species, count, r, p = spec
    outer = g.centers + g.dr / 2
    inner = g.centers - g.dr / 2
    volume = (np.sqrt(q.a) * q.b / q.X**3) * (outer**3 - inner**3) / 3
    G = q.a / q.X**2
    u = np.exp(-2 * BETA_DM * f.phi)
    m2 = 2 * u if species == "d" else 1 + 3 * u
    eps = np.sqrt(m2 + p * p / G)
    hats = np.maximum(0., 1 - np.abs(g.centers - r) / g.dr)
    return count * hats / volume, G, u, eps


def _q_oracle(state, spec):
    n, G, _, eps = _nodal_oracle(state, spec)
    p = spec[-1]
    return 4 * pi * n * (eps + p*p/(G*eps)) / KAPPA


# Raw ExchangeLeg rates, not a time-integrated transfer.
RATE_ATOL = 2e-15
RATE_RTOL = 2e-12
RATE_MIN = 100 * RATE_ATOL


def _rate_oracle(state):
    q, f, g = state.geometry, state.scalars, state.grid
    H = q.b * g.centers**2 / q.X**2
    expected = {}
    for spec in gate.PACKETS:
        ident, species, *_ = spec
        n, G, u, eps = _nodal_oracle(state, spec)
        dm2 = (-2 * BETA_DM) * (2 if species == "d" else 3) * u
        charge = -n * dm2 / (2 * eps)
        for i in np.flatnonzero(n > 0):
            if not 2 <= i < g.n - 2:
                raise AssertionError("independent rate stencil outside interior")
            # Both supported packet pairs use the ordinary centred W1b stencil.
            dphi = (f.phi[i-2] - 8*f.phi[i-1] + 8*f.phi[i+1] - f.phi[i+2])/(12*g.dr)
            measure = q.alpha[i] * np.sqrt(G[i]) * H[i]
            e = -measure * charge[i] * f.Pi[i]
            p = measure * charge[i] * dphi
            expected[i, ident] = (e, p, -e, -p)
        rates = np.asarray([v[:2] for (i, key), v in expected.items() if key == ident])
        if rates.shape != (2, 2) or np.any(np.max(np.abs(rates), axis=0) <= RATE_MIN):
            raise AssertionError("unresolved energy or momentum rate for " + ident)
    return expected


def _verify_rates(legs, expected):
    actual = {(x.cell, x.stream_id): (x.matter_energy, x.matter_momentum,
                                     x.scalar_energy, x.scalar_momentum)
              for x in legs}
    if len(actual) != len(legs) or actual.keys() != expected.keys():
        raise ValueError("signed exchange ownership mismatch")
    for key, target in expected.items():
        if not np.allclose(actual[key], target, rtol=RATE_RTOL, atol=RATE_ATOL):
            raise ValueError("signed exchange rate mismatch: " + repr(key))



def _refuses(fn, fragment):
    try:
        fn()
    except ValueError as exc:
        if fragment not in str(exc):
            raise
    else:
        raise AssertionError("expected refusal: " + fragment)


def check(ops, vacuum, *, enabled=False):
    """Future reviewed entry only; this draft does not invoke it."""
    if enabled is not True:
        raise ValueError("explicit reviewed zero-time check opt-in required")
    start, packets = bounded.fixture(ops, vacuum)
    original = _physical(start), start.geometry.alpha.tobytes()
    empty, _ = _q(start, ())
    full, raw = _q(start, packets)
    targets = tuple(_q_oracle(start, spec) for spec in gate.PACKETS)
    for packet, target in zip(packets, targets, strict=True):
        if np.max(np.abs(target)) <= gate.Q_MIN:
            raise AssertionError("per-species Q signal below the frozen floor")
        single, _ = _q(start, (packet,))
        np.testing.assert_allclose(single-empty, target, rtol=gate.Q_REL, atol=gate.Q_ABS)
    np.testing.assert_allclose(full-empty, sum(targets), rtol=gate.Q_REL, atol=gate.Q_ABS)

    alt = deepcopy(start)
    rr = alt.grid.centers / alt.grid.centers[-1]
    alt.geometry.alpha[:] += 2**-10 * (1-rr**2)**2
    if alt.geometry.alpha.tobytes() == original[1]:
        raise AssertionError("alternate seed is vacuous")
    if _q(alt, packets)[1] != raw:
        raise AssertionError("raw pre-solve Q, stress or charge depends on seed")

    exact = None
    readings = {}
    for name, seed in (("baseline", start), ("alternate", alt)):
        state = seed
        for count in range(1, 5):
            out = condition(state, packets, enabled=True)
            if (out.packets is not packets or out.raw != raw
                    or _physical(out.state) != original[0]):
                raise AssertionError("zero-time conditioning changed accepted inputs")
            expected_rates = _rate_oracle(out.state)
            _verify_rates(out.binding[3], expected_rates)
            result = _result(out)
            if exact is None:
                exact = result
            if result != exact:
                raise AssertionError("zero-time refresh or incoming lapse changed the result")
            if count in (1, 2, 4):
                readings[name, count] = {
                    "kdot": out.kdot, "alpha_face": out.alpha_face, **out.diagnostics}
            state = out.state

    if (_physical(start), start.geometry.alpha.tobytes()) != original:
        raise AssertionError("conditioning mutated the source slice")
    legs = out.binding[3]
    for ident, *_ in gate.PACKETS:
        # Break the strongest material-energy leg without changing its scalar opposite.
        slot = max((i for i, x in enumerate(legs) if x.stream_id == ident),
                   key=lambda i: abs(legs[i].matter_energy))
        for wrong in (0., -legs[slot].matter_energy):
            altered = (*legs[:slot], replace(legs[slot], matter_energy=wrong), *legs[slot+1:])
            _refuses(lambda: _verify_rates(altered, expected_rates), "signed exchange rate")
    charged = replace(start, matter=replace(start.matter, charged_dust=start.matter.dark_matter))
    _refuses(lambda: condition(charged, packets, enabled=True), "charged dust")

    bound = out.state
    coeff = bounded._coefficients(bound, packets, out.binding)[0]
    _refuses(lambda: reference.read_rows(bound.grid, bound.geometry,
                                        bound.geometry.a.copy(), out.kdot, coeff),
             "falsely aliases")
    bound.geometry.alpha[0] = np.nextafter(bound.geometry.alpha[0], np.inf)
    _refuses(lambda: out.binding[0].stress(bound.grid, bound.geometry,
                                         bound.scalars, bound.matter), "different frozen slice")
    return readings
