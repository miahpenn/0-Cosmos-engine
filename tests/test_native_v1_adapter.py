"""I2a schedule, reference and zero-step adapter contracts; no advances."""
import gzip
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pytest

from engine import native_v1_adapter as A
from engine.native_v1_contract import V1AcceptedState, V1RunSpec

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / 'results/research/native_v1_i2a/reference.json.gz'
FROZEN = ROOT / 'results/research/native_v1_static_consolidation/evidence'
PINNED = pytest.mark.skipif(os.environ.get('V1_FROZEN_REPLAY') != '1',
                            reason='requires pinned V1 replay environment')


@pytest.mark.parametrize('stride', [1, 2])
def test_schedule(stride):
    spec = V1RunSpec(8, stride)
    assert A.stage_half_tick(spec, 0, 'initial') == 0
    for k in range(0, 8, stride):
        assert [A.stage_half_tick(spec, k, kind) for kind in
                ('start', 'midpoint_predictor', 'endpoint_candidate')] == [2*k, 2*k+stride, 2*(k+stride)]
    for k, kind in ((8, 'start'), (8, 'endpoint_candidate'), (stride, 'initial'),
                    (-1, 'start'), (True, 'start'), (0, 'unknown')):
        with pytest.raises(ValueError):
            A.stage_half_tick(spec, k, kind)


def test_reference_binding_and_invalid_inputs():
    raw = gzip.decompress(REF.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == A.REFERENCE_SHA256
    for i, expected in enumerate(json.loads(raw)['primary']):
        sample = A.reference_sample(raw, i)
        assert np.array_equal(sample, expected)
        sample[:] = 0.
        assert np.array_equal(A.reference_sample(raw, i), expected)
    for altered in (raw+b' ', bytearray(raw), b'{}'):
        with pytest.raises(ValueError, match='hash mismatch'):
            A.reference_sample(altered, 0)
    for tick in (-1, 17, True, 0.):
        with pytest.raises(ValueError, match='half tick'):
            A.reference_sample(raw, tick)


def test_source_pin_rejects_drift(monkeypatch):
    A.verify_source()
    original = Path.read_bytes
    def changed(path):
        data = original(path)
        return data+b'\n' if path.name == 'A8_certificate.json' else data
    monkeypatch.setattr(Path, 'read_bytes', changed)
    with pytest.raises(ValueError, match='A8_certificate.json'):
        A.verify_source()


@PINNED
@pytest.mark.parametrize('n,stride', [(8,1),(8,2),(16,1),(16,2)])
def test_initial_replay_and_no_overwrite(n, stride, tmp_path):
    from engine.native_v1 import witness as D
    _, (S, raw, sc), z, _ = D.initial(n)
    spec = V1RunSpec(n, stride)
    state = V1AcceptedState(spec, 0, S, raw, sc, z)
    ref = gzip.decompress(REF.read_bytes())
    before = D.R.snapshot(*state.kernel_input()[0])
    out = tmp_path / 'attempt'
    row = A.evaluate_initial(state, ref, out)
    expected = json.loads((FROZEN / f'N{n}.json').read_text())
    expected['kind'] = 'initial'
    assert row == expected
    assert row['scalar_flux'] == row['rate']['weak']['boundary_flux']
    assert row['pre_solved_z'] == row['rate']['outgoing_z']
    meta = json.loads((out/'binding.json').read_text())
    assert meta['status'] == 'valid' and meta['reference_sha256'] == A.REFERENCE_SHA256
    assert meta['record_sha256'] == hashlib.sha256((out/'initial.json').read_bytes()).hexdigest()
    row['state'][0]['K'] = 123.
    assert D.R.snapshot(*state.kernel_input()[0]) == before and state.tick == 0
    assert state.packed_gauge.tobytes() == z.tobytes()
    with pytest.raises(FileExistsError):
        A.evaluate_initial(state, ref, out)
    assert json.loads((out/'initial.json').read_text()) == expected


@PINNED
@pytest.mark.parametrize('n,stride', [(8,1),(8,2),(16,1),(16,2)])
def test_guard_failure_retained_and_invalid_interface(n, stride, tmp_path):
    from engine.native_v1 import guards as G, witness as D
    _, (S, raw, sc), z, _ = D.initial(n)
    spec = V1RunSpec(n, stride)
    ref = gzip.decompress(REF.read_bytes())
    later = V1AcceptedState(spec, stride, S, raw, sc, z)
    with pytest.raises(ValueError, match='initial accepted-state'):
        A.evaluate_initial(later, ref, tmp_path/'later')
    assert not (tmp_path/'later').exists()
    bad = V1AcceptedState(spec, 0, S, raw, [sc[0]+1e-6,*sc[1:]], z)
    with pytest.raises(ValueError, match='hash mismatch'):
        A.evaluate_initial(bad, ref+b' ', tmp_path/'wrong-ref')
    assert not (tmp_path/'wrong-ref').exists()
    out = tmp_path/'failed'
    with pytest.raises(G.Stop, match='homogeneous departure limit'):
        A.evaluate_initial(bad, ref, out)
    assert json.loads((out/'initial.json').read_text())['status'] == 'failed'
    assert json.loads((out/'binding.json').read_text())['status'] == 'failed'
    assert bad.tick == 0


# I2a independent-review hardening: exercise each safeguard through the public
# entry point, not just its helper. These are negative zero-step controls.


@pytest.fixture
def pinned_initial_case():
    from engine.native_v1 import witness as D
    _, (S, raw, sc), z, _ = D.initial(8)
    state = V1AcceptedState(V1RunSpec(8, 1), 0, S, raw, sc, z)
    return state, gzip.decompress(REF.read_bytes())


@PINNED
def test_initial_rejects_source_drift_before_attempt(
        pinned_initial_case, monkeypatch, tmp_path):
    state, ref = pinned_initial_case
    original = Path.read_bytes

    def changed(path):
        data = original(path)
        return data + b'\n' if path.name == 'native_v1_contract.py' else data

    monkeypatch.setattr(Path, 'read_bytes', changed)
    out = tmp_path / 'source-drift'
    with pytest.raises(ValueError, match='frozen source mismatch: native_v1_contract.py'):
        A.evaluate_initial(state, ref, out)
    assert not out.exists()
    assert state.tick == 0


@PINNED
def test_initial_rejects_environment_drift_before_attempt(
        pinned_initial_case, monkeypatch, tmp_path):
    state, ref = pinned_initial_case
    # Each pin is exercised separately; no environmental mutation leaks to
    # the next arm or to another test.
    for label, obj, attr, value in (
            ('python', A.platform, 'python_version', lambda: '0.0.0'),
            ('numpy', A.np, '__version__', '0.0.0'),
            ('scipy', A.scipy, '__version__', '0.0.0')):
        with monkeypatch.context() as m:
            m.setattr(obj, attr, value)
            out = tmp_path / label
            with pytest.raises(ValueError, match='outside pinned V1 replay environment'):
                A.evaluate_initial(state, ref, out)
            assert not out.exists()
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
        for value in (None, '2'):
            with monkeypatch.context() as m:
                if value is None:
                    m.delenv(key, raising=False)
                else:
                    m.setenv(key, value)
                out = tmp_path / (key + '-' + str(value))
                with pytest.raises(ValueError, match='outside pinned V1 replay environment'):
                    A.evaluate_initial(state, ref, out)
                assert not out.exists()
    assert state.tick == 0


@PINNED
def test_initial_rejects_wrong_assembly_before_attempt(
        pinned_initial_case, monkeypatch, tmp_path):
    from engine.native_v1 import witness as D
    state, ref = pinned_initial_case
    # Construct a real but incompatible assembly, without changing its
    # internals or the reviewed adapter.
    wrong = D.C.Integrated(16)
    monkeypatch.setattr(D.C, 'Integrated', lambda n: wrong)
    out = tmp_path / 'wrong-assembly'
    with pytest.raises(ValueError, match='frozen assembly identity mismatch'):
        A.evaluate_initial(state, ref, out)
    assert not out.exists()
    assert state.tick == 0


@PINNED
def test_initial_readback_mismatch_preserves_record_and_rejects_binding(
        pinned_initial_case, monkeypatch, tmp_path):
    from engine.native_v1 import guards as G, witness as D
    state, ref = pinned_initial_case
    x, z = state.kernel_input()
    before = D.R.snapshot(*x)
    gauge_before = z.tobytes()
    original = G.attempt

    def mismatched_return(*args, **kwargs):
        rate, zout = original(*args, **kwargs)
        # The frozen attempt really ran and wrote a valid record. Inject
        # disagreement only in the returned gauge, not the archived row.
        altered = zout.copy()
        altered[0] += 1.
        return rate, altered

    monkeypatch.setattr(G, 'attempt', mismatched_return)
    out = tmp_path / 'readback-mismatch'
    with pytest.raises(ValueError, match='initial evaluation readback mismatch'):
        A.evaluate_initial(state, ref, out)
    expected = json.loads((FROZEN / 'N8.json').read_text())
    expected['kind'] = 'initial'
    assert json.loads((out / 'initial.json').read_text()) == expected
    meta = json.loads((out / 'binding.json').read_text())
    assert meta['status'] == 'failed'
    assert meta['error'] == 'ValueError: initial evaluation readback mismatch'
    assert 'record_sha256' not in meta
    assert meta['input_digest'] == before
    x_after, z_after = state.kernel_input()
    assert D.R.snapshot(*x_after) == before
    assert z_after.tobytes() == gauge_before
    assert state.tick == 0
