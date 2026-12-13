"""Synthetic metadata, one-byte members and rational arithmetic only."""
import copy
from fractions import Fraction as F
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import importer as imp
from importer import digest
import seal
from seal import encode


class Inventory(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / 'chunks').mkdir()
        entries = []
        for name in sorted(imp.MEMBERS):
            (self.root / name).write_bytes(b'x')
            entries.append(dict(path=name, bytes=1, sha256=digest(b'x')))
        self.cm = dict(schema='a0-completion-manifest/1', kind='capture', onset=90, files=entries)

    def load(self, raw=None, pin=None):
        if raw is None:
            raw = encode(self.cm)
        (self.root / imp.COMPLETION).write_bytes(raw)
        return imp.read_bundle(self.root, 90, pin or digest(raw))

    def test_valid(self):
        data, original = self.load()
        self.assertEqual(len(data), 200)
        self.assertEqual(original, encode(self.cm))
        self.assertEqual(data['r.npy'], b'x')
        with self.assertRaises(TypeError):
            data['r.npy'] = b'y'

    def test_capture_writer_onset(self):
        # capture_driver.py at 295cbd3b uses float(a.onset) in completion metadata.
        for ruler in (80, 90):
            self.cm['onset'] = float(ruler)
            raw = encode(self.cm)
            (self.root / imp.COMPLETION).write_bytes(raw)
            self.assertEqual(len(imp.read_bundle(self.root, ruler, digest(raw))[0]), 200)
            for bad in (170-ruler, float(ruler), True, str(ruler)):
                with self.assertRaises(ValueError):
                    imp.read_bundle(self.root, bad, digest(raw))
        for bad in ('90', True, 90.5):
            self.cm['onset'] = bad
            with self.assertRaises(ValueError):
                self.load()

    def test_inventory_before_payload(self):
        for marker in ('INCOMPLETE.json','completion_manifest.REJECTED.json','chunks/extra'):
            p = self.root / marker
            p.touch()
            with patch.object(imp,'read_one',side_effect=AssertionError), self.assertRaises(ValueError):
                self.load()
            p.unlink()
        (self.root/'r.npy').unlink()
        with patch.object(imp,'read_one',side_effect=AssertionError), self.assertRaises(ValueError):
            self.load()

    def test_duplicate_and_alias(self):
        for path in (self.cm['files'][1]['path'], '../r.npy', '/r.npy', 'chunks\\file', 'R.npy'):
            self.cm['files'][0]['path'] = path
            with self.assertRaises(ValueError):
                self.load()
        with self.assertRaisesRegex(ValueError,'duplicate JSON'):
            self.load(b'{"files":[],"files":[]}')

    def test_bad_pin_and_member(self):
        with self.assertRaises(ValueError):
            self.load(pin='0'*64)
        self.cm['onset'] = 80
        with self.assertRaises(ValueError):
            self.load()
        self.cm['onset'] = 90
        (self.root/'r.npy').write_bytes(b'z')
        with self.assertRaisesRegex(ValueError,'member digest'):
            self.load()

    def test_link_alias(self):
        target = self.root / 'r.npy'
        target.unlink()
        target.hardlink_to(self.root / 'sig.npy')
        with self.assertRaisesRegex(ValueError, 'regular file'):
            self.load()

    def test_late_marker(self):
        read = imp.read_one
        def change(path, expected):
            if path.name == 'sig.npy':
                (self.root/'INCOMPLETE.json').touch()
            return read(path, expected)
        with patch.object(imp,'read_one',change), self.assertRaises(ValueError):
            self.load()


class Seal(unittest.TestCase):
    def setUp(self):
        h = digest(b'toy')
        identity = dict(onset=90,completion=h,runtime_pin=h)
        methods = dict.fromkeys(['oracle.py','joined.py','receipt.py','fixed_c.py',
                                 'reader_r.py','enclosure.py'],h)
        scope = dict(onset=90,face=300,completion=h,first_step=10000,last_step=13999,
                     terminal=14000,methods=methods,identity=identity)
        self.expected = copy.deepcopy(scope)
        self.pre = dict(schema='q3a-candidate-review/1',profile=h,checks=h,measurement=h,
                        runtime_pin=h,checks_met=True,max_ulp_matches=True,
                        libm_same_max=True,word_differences=7)
        self.scan = dict(status='LOCAL_BITS_AGREE',first_ambiguity=None,
                         coverage=copy.deepcopy(seal.COVERAGE))
        audit = dict(identity=identity,oracle=h,admitted=False,runtime_equivalence='UNPROVEN',
                     result=self.scan)
        wire = ''.join(f'{i} 1/4000\n' for i in range(10000,14000)).encode()
        scoped = digest(b'Q3a/r2\0'+encode(scope)+b'\0'+wire)
        self.row = dict(scope=scope,audit=audit,admitted=False,status='INDETERMINATE',
                        C=(F(1),F(3),F(-2),F(1,7)),R=(F(-1),F(-3),F(2)),B_update=F(1),
                        steps=tuple((t,F(1,4000)) for t in range(10000,14000)),
                        trace_sha256=digest(wire),scoped_trace_sha256=scoped)
        result = dict(C=['1/1','3/1','-2/1','1/7'],R=['-1/1','-3/1','2/1'],
                      B_update='1/1',trace_sha256=digest(wire),scoped_trace_sha256=scoped)
        self.rr = dict(schema='q3a-process-review/1',preflight=digest(encode(self.pre)),
                       profile=h,runtime_pin=h,process_evidence=h,same_process_checks=True,
                       scope=digest(encode(scope)),audit=digest(encode(audit)),result=digest(encode(result)))

    def report(self, **kw):
        pre, rr = encode(self.pre), encode(self.rr)
        args = dict(preflight=pre,preflight_pin=digest(pre),replay=rr,replay_pin=digest(rr))
        args.update(kw)
        out = seal.reduce_row(self.row,self.expected,**args)
        for key,value in seal.HELD.items():
            self.assertEqual(out[key],value)
        return out

    def test_non_discriminating(self):
        out = self.report()
        self.assertEqual(out['discrimination'],'NON-DISCRIMINATING')
        self.assertEqual(out['seal_sha256'],digest(out['seal_bytes']))
        self.assertEqual(imp.parse(out['seal_bytes'])['result']['C'][-1],'1/7')
        self.assertEqual(out,self.report())

    def test_missing_or_mismatched_runtime(self):
        for change in (dict(preflight=None),dict(replay=None),dict(replay_pin='0'*64)):
            out = self.report(**change)
            self.assertNotIn('seal_bytes',out)
            self.assertEqual(out['runtime'],'MISSING_OR_MISMATCHED')
        for key in ('process_evidence','same_process_checks','scope','audit','preflight','profile','runtime_pin'):
            old = self.rr[key]
            self.rr[key] = 1
            self.assertNotIn('seal_bytes',self.report())
            self.rr[key] = old

    def test_not_maximum_alone(self):
        self.pre['checks_met'] = False
        self.rr['preflight'] = digest(encode(self.pre))
        self.assertNotIn('seal_bytes',self.report())
        self.pre.update(checks_met=True,libm_same_max=False)
        self.rr['preflight'] = digest(encode(self.pre))
        self.assertEqual(self.report()['discrimination'],'DISTINCT_MAXIMA')

    def test_scan(self):
        for key, value, label in [('first_ambiguity',{},'AMBIGUOUS'),('status','MISMATCH','MISMATCH'),
                                 ('coverage',dict(seal.COVERAGE,halo=802.0),'INCOMPLETE'),
                                 ('coverage',dict(seal.COVERAGE,comparisons_per_update_stage=1),'INCOMPLETE')]:
            old = self.scan[key]
            self.scan[key] = value
            self.rr['audit'] = digest(encode(self.row['audit']))
            out = self.report()
            self.assertEqual(out['scan'],label)
            self.assertNotIn('seal_bytes',out)
            self.scan[key] = old

    def test_duplicate_runtime_fields(self):
        raw = encode(self.rr).replace(b'{', b'{"same_process_checks":false,', 1)
        out = self.report(replay=raw,replay_pin=digest(raw))
        self.assertNotIn('seal_bytes',out)
        self.rr['authorize_run'] = True
        self.assertNotIn('seal_bytes',self.report())

    def test_two_scan_diagnostics(self):
        self.scan.update(first_ambiguity={'tick': 10000}, status='MISMATCH',
                         first={'tick': 13000, 'stage': 'kick1'})
        self.rr['audit'] = digest(encode(self.row['audit']))
        out = self.report()
        self.assertNotIn('seal_bytes', out)
        self.assertEqual(out['first_ambiguity']['tick'], 10000)
        self.assertTrue(out['mismatch_observed'])
        self.assertEqual(out['first_mismatch']['tick'], 13000)

    def test_scope(self):
        for key,value in [('face',800),('onset',80),('terminal',13999),('completion','0'*64)]:
            old = self.expected[key]
            self.expected[key] = value
            self.assertNotIn('seal_bytes',self.report())
            self.expected[key] = old

    def test_arithmetic(self):
        steps = self.row['steps']
        for k,v in [('C',(F(1),F(3),F(-2),F(0))),('R',(F(1),F(3),F(-2))),
                    ('B_update',F(2)),('steps',steps[:-1]),('steps',steps[::-1]),
                    ('steps',((10000,F(-1)),)+steps[1:]),('trace_sha256','0'*64),
                    ('scoped_trace_sha256','0'*64)]:
            old = self.row[k]
            self.row[k] = v
            self.assertNotIn('seal_bytes',self.report())
            self.row[k] = old


class SyntheticBridge(unittest.TestCase):
    """Explicit full-size test only. Uses the parent manufactured fixture."""
    def test_joined_stop(self):
        import sys
        with patch.object(sys, 'path', [str(Path(__file__).resolve().parents[1]), *sys.path]):
            import checks_joined as parent
        bundle, cm, pair = parent.build('halo', onset=90.0)
        trust, stdout = pair
        trust['onset'] = 90
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'chunks').mkdir()
            for name, raw in bundle.items():
                (root / name).write_bytes(raw)
            (root / imp.COMPLETION).write_bytes(cm)
            del bundle
            data, completion = imp.joined_inputs(root, 90, trust['completion'])
        self.assertIs(type(data), dict)
        self.assertEqual(completion, cm)
        with (patch.dict(parent.receipt.FRESH, {90:trust['completion']}),
              patch.object(parent.receipt, 'load', return_value=(trust,stdout)),
              patch.object(parent.joined.fixed_c,'read') as c,
              patch.object(parent.joined.reader_r,'read') as r,
              patch.object(parent.e,'_trace') as trace):
            row = parent.joined.candidate(data, completion, b'', b'', 90, 800)
            for mock in (c, r, trace):
                mock.assert_not_called()
        fault = row['audit']['result']['first']
        self.assertEqual((fault['stage'],fault['field'],fault['cell'],fault['tick']),
                         ('force','D',801,14000))
        self.assertFalse(row['admitted'])
