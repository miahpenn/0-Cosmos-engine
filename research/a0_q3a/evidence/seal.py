"""Held Q3a receipt reducer. No probe, capture access, comparison or admission."""
from fractions import Fraction
import json
from importer import digest, parse, require, valid_hash

COVERAGE = dict(cache_ticks=[10000, 14000], drift_steps=[10000, 13999],
                cells=[0, 801], halo=802, fields=['S', 'D'], force_count=6417604,
                comparisons_per_update_stage=6416000)
REPLAY_FIELDS = ('schema','preflight','profile','runtime_pin','same_process_checks',
                 'process_evidence','scope','audit')
HELD = dict(status='INDETERMINATE', admitted=False, access=False, scoring=False,
            cross_host_equivalence='UNPROVEN')


def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False).encode('ascii')


def authenticated(raw, pin):
    require(type(raw) is bytes and valid_hash(pin) and digest(raw) == pin, 'external digest')
    obj = parse(raw)
    require(type(obj) is dict, 'receipt object')
    return obj


def fraction(x):
    require(type(x) is Fraction, 'expected exact fraction')
    return f'{x.numerator}/{x.denominator}'


def arithmetic(row, scope):
    steps = row['steps']
    require(type(steps) is tuple and len(steps) == 4000, 'step count')
    lines = []
    total = Fraction(0)
    for i, (tick, bound) in enumerate(steps, 10000):
        require(type(tick) is int and tick == i and type(bound) is Fraction and bound >= 0,
                'bound or tick')
        total += bound
        lines.append(f'{tick} {fraction(bound)}\n')
    wire = ''.join(lines).encode('ascii')
    scoped = digest(b'Q3a/r2\x00' + encode(scope) + b'\x00' + wire)
    require(row['trace_sha256'] == digest(wire) and row['scoped_trace_sha256'] == scoped,
            'trace binding')
    require(type(row['B_update']) is Fraction and total == row['B_update'], 'exact total')
    result = dict(B_update=fraction(total), trace_sha256=digest(wire), scoped_trace_sha256=scoped)
    for key, length in [('C', 4), ('R', 3)]:
        parts = row[key]
        require(type(parts) is tuple and len(parts) == length, 'reader shape')
        result[key] = [fraction(x) for x in parts]
        require(parts[0] == parts[1] + parts[2], 'signed decomposition')
    return result


def check_scope(scope, expected):
    require(encode(scope) == encode(expected), 'independent scope')
    require(type(scope['face']) is int and scope['face'] in (300, 800)
            and type(scope['onset']) is int and scope['onset'] in (80, 90)
            and valid_hash(scope['completion']), 'selection')
    require(encode([scope[k] for k in ('first_step','last_step','terminal')])
            == b'[10000,13999,14000]', 'window')
    ident = scope['identity']
    require(ident['completion'] == scope['completion'] and type(ident['onset']) is int
            and ident['onset'] == scope['onset'] and valid_hash(ident['runtime_pin']), 'identity')
    methods = scope['methods']
    require(set(methods) == {'oracle.py','joined.py','receipt.py','fixed_c.py','reader_r.py','enclosure.py'}
            and all(valid_hash(v) for v in methods.values()), 'methods')


def reduce_row(row, expected, preflight, preflight_pin, replay, replay_pin):
    """Inputs are independent verified envelope bytes and pins. No live trust root here."""
    out = dict(HELD, candidate='MISSING_OR_MISMATCHED', discrimination='UNKNOWN',
               runtime='MISSING_OR_MISMATCHED', scan='NOT_CHECKED')
    try:
        pre = authenticated(preflight, preflight_pin)
        require(set(pre) == {'schema','profile','checks','measurement','runtime_pin',
                             'checks_met','max_ulp_matches','libm_same_max','word_differences'},
                'unexpected candidate fields')
        require(pre['schema'] == 'q3a-candidate-review/1' and
                all(valid_hash(pre[k]) for k in ('profile','checks','measurement','runtime_pin')),
                'candidate receipt')
        require(pre['checks_met'] is True and pre['max_ulp_matches'] is True
                and type(pre['libm_same_max']) is bool
                and type(pre['word_differences']) is int and pre['word_differences'] >= 0,
                'candidate checks')
        require(pre['libm_same_max'] or pre['word_differences'] > 0, 'inconsistent discrimination')
        out.update(candidate='SYNTHETIC_CHECKS_MET',
                   discrimination='NON-DISCRIMINATING' if pre['libm_same_max'] else 'DISTINCT_MAXIMA')
        scope = row['scope']
        check_scope(scope, expected)
        audit = row['audit']
        require(row['admitted'] is False and row['status'] == 'INDETERMINATE'
                and audit['admitted'] is False and audit['runtime_equivalence'] == 'UNPROVEN'
                and encode(audit['identity']) == encode(scope['identity'])
                and audit['oracle'] == scope['methods']['oracle.py'], 'audit identity')
        rr = authenticated(replay, replay_pin)
        require(set(rr) in (set(REPLAY_FIELDS), set(REPLAY_FIELDS) | {'result'}),
                'unexpected runtime fields')
        require(rr['schema'] == 'q3a-process-review/1' and rr['preflight'] == preflight_pin
                and rr['profile'] == pre['profile'] and rr['same_process_checks'] is True
                and rr['runtime_pin'] == pre['runtime_pin'] == scope['identity']['runtime_pin']
                and valid_hash(rr['process_evidence']) and rr['scope'] == digest(encode(scope))
                and rr['audit'] == digest(encode(audit)), 'runtime binding')
        out.update(runtime='RECEIPTS_BOUND', scan='INCOMPLETE')
        scan = audit['result']
        if scan.get('first_ambiguity') is not None:
            return dict(out, scan='AMBIGUOUS', first_ambiguity=scan['first_ambiguity'],
                        mismatch_observed=scan.get('status') == 'MISMATCH',
                        first_mismatch=scan.get('first') if scan.get('status') == 'MISMATCH' else None)
        if scan.get('status') == 'MISMATCH':
            return dict(out, scan='MISMATCH', mismatch_observed=True, first_mismatch=scan.get('first'))
        require(encode(scan) == encode(dict(status='LOCAL_BITS_AGREE', first_ambiguity=None,
                                           coverage=COVERAGE)), 'incomplete scan')
        out.update(scan='LOCAL_BITS_AGREE')
        result = arithmetic(row, scope)
        require(rr['result'] == digest(encode(result)), 'independent arithmetic binding')
        body = encode(dict(schema='q3a-held-seal/1', scope=scope, audit_sha256=rr['audit'],
                           candidate_sha256=preflight_pin, replay_sha256=replay_pin,
                           result=result, decision=out))
        return dict(out, seal_bytes=body, seal_sha256=digest(body))
    except (KeyError, ValueError, TypeError, AttributeError, OverflowError, RecursionError):
        return dict(out, seal_error='MISSING_OR_INVALID_EVIDENCE')
