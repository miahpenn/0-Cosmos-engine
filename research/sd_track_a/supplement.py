"""Review regressions for the supplied-population adapter."""
from dataclasses import replace
from math import exp, isfinite, sqrt

from .model import evaluate, from_legacy, midpoint


def recovery(cos, p, legacy, step, require):
    results = []
    for n in (16, 32, 64, 128):
        ref = tuple(legacy)
        state = initial = from_legacy(ref, p)
        worst = misses = 0
        for i in range(1, n + 1):
            ref = step(lambda v: cos.cosmos_rhs(v, p), ref, 1/n)
            state, _, _, end = midpoint(cos, state, p, 1/n)
            require(state == replace(initial, background=state.background),
                    'unexpected population change')
            a, H, phi, pi, b, r, z = state.background
            u = exp(-2*p.beta_D*phi)
            s = end.sectors['free_s'][0]
            d = end.sectors['cold_d'][0]
            values = (a, H, phi, pi, d + 3*u*s/(1+3*u), b, r, z, s/(1+3*u))
            for slot, (obs, target) in enumerate(zip(values, ref, strict=True), 1):
                err = abs(obs-target)/(1e-18 + 1e-10*abs(target))
                require(isfinite(err), (n, i, slot))
                misses += err > 1
                if err > worst:
                    worst, location = err, (i, slot)
        require(worst > 0, 'missing convergence signal')
        row = dict(steps=n, worst_band_units=worst, step_slot=location,
                   slot_misses=misses)
        if results:
            ratio = results[-1]['worst_band_units']/worst
            require(3 <= ratio <= 5, ('midpoint convergence', n, ratio))
            row['ratio'] = ratio
        results.append(row)
    require(results[-1]['slot_misses'] == 0, 'finest recovery failed')
    return results


def signed_checks(cos, p, state, same, require):
    from research.sd_x2_held.law import family
    a, H, phi, pi, *_ = state.background
    beta = p.beta_D
    u = exp(-2*beta*phi)
    held = state.held
    density = held.weight/a**3
    E, _, Eu, _ = family(held.J, u)
    h = 1e-5

    def fixed_energy(f):
        return density*family(held.J, exp(-2*beta*f))[0]

    charge = 2*beta*u*density*Eu
    same(charge, (fixed_energy(phi-h)-fixed_energy(phi+h))/(2*h),
         atol=1e-16, rtol=1e-7)
    # Derivatives at fixed comoving q and fixed action, independent
    # of Stage.sectors. Expansion includes both dilution and redshift.
    expected = {'held': (-pi*charge, -3*H*density*E)}
    for name in ('free_s', 'cold_d', 'hot_d'):
        m2, coefficient = (1+3*u, 3*u) if name == 'free_s' else (2*u, 2*u)
        medium = expansion = 0.
        for c in getattr(state, name):
            k2 = (c.q/a)**2
            energy = sqrt(m2+k2)
            medium -= pi*beta*coefficient*c.weight/(a**3*energy)
            expansion -= H*c.weight*(3*energy+k2/energy)/a**3
        expected[name] = medium, expansion
    stage = evaluate(cos, state, p, enabled=True)
    entries = stage.ledger()
    credit = -sum(pair[0] for pair in expected.values())
    target = {'scalar_credit': credit}
    actual = {'scalar_credit': entries['scalar_credit']}
    for name, pair in expected.items():
        for i in (0, 1):
            target[name, i] = pair[i]
            actual[name, i] = entries[name][i]

    def validate(observed):
        for key, value in target.items():
            same(observed[key], value)

    validate(actual)
    faults = [{k: factor*v} for k, v in actual.items() for factor in (0, -1, 2)]
    for name in expected:
        leg = actual[name, 0]
        faults.append({(name, 0): 2*leg, 'scalar_credit': actual['scalar_credit']-leg})
    for fault in faults:
        try:
            validate(actual | fault)
        except AssertionError:
            continue
        raise AssertionError(('undetected medium ledger fault', fault))
    return len(faults)


def stop_at_boundary(cos, p, state, require):
    from research.sd_x2_held.law import slices
    lower = max(points[0]['J'] for points in slices)
    edge = replace(state, held=replace(state.held, J=lower))
    start = evaluate(cos, edge, p, enabled=True, x2_clock=1.)
    require(start.Jdot < 0, 'fixture must drain out of coverage')
    try:
        midpoint(cos, edge, p, 1/128, x2_clock=1.)
    except ValueError as exc:
        require('action outside common branch' in str(exc), str(exc))
        return 'stopped outside table'
    raise AssertionError('unsupported continuation or inferred release')
