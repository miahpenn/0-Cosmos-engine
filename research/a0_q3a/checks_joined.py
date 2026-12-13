import unittest
from unittest.mock import patch
from pathlib import Path
import json
import numpy as np
import receipt, joined, oracle, enclosure as e
from synthetic import R, fixture, npy

import os

# Only the receipt-specific test may read external evidence.
orig = idx = b''

def build(fault=None,onset=90):
    t=np.zeros(oracle.SHAPES['trajectory'])
    if fault=='ambiguity':
        t[1,0,1]=t[1,0,3]=-0.
    if fault=='halo':
        t[-2,1,802]=1.
    f=dict(trajectory=npy(t),r=npy(R),sig=npy(.3*np.clip((R-onset)/30,0,1)**2))
    del t
    for k in ('q3_cache','q3_drift'):
        f[k]=npy(np.zeros(oracle.SHAPES[k]))
    proof,trust=fixture(f,onset)
    trust['whole_sha256']={k:oracle.digest(f[k]) for k in oracle.START}
    b={'r.npy':f['r'],'sig.npy':f['sig'],'run_record.json':proof['run'],
       'tick_row_sha256.txt':proof['ticks'],'SHA256SUMS':proof['sums']}
    for name,m in proof['manifests'].items():
        b['chunks/'+name+'.manifest.json']=m
        for c in json.loads(m)['chunks']:
            i=c['offset']
            b['chunks/'+c['file']]=f[name][i:i+c['length']]
    return b,proof['completion'],(trust,proof['stdout'])


class Tests(unittest.TestCase):
    @unittest.skipUnless(os.environ.get('Q3A_RECEIPTS'), 'external receipt pair not supplied')
    def test_receipt(self):
        root = Path(os.environ['Q3A_RECEIPTS'])
        orig = (root / 'RECEIPT-duet-readback-r2.md').read_bytes()
        idx = (root / 'duet.json').read_bytes()
        for n in (80,90):
            trust,out=receipt.load(orig,idx,n)
            self.assertEqual(trust['completion'],receipt.FRESH[n])
            self.assertEqual(trust['stdout_sha256'],oracle.digest(out))
            self.assertTrue(out.endswith(b'\n'))
            self.assertIn(out,orig)
        for a,b in ((orig[:-1],idx),(orig,idx.replace(b'"exit": 0',b'"exit": 1')),
                    (orig,idx+b' '),(orig.replace(b'\n',b'\r\n'),idx)):
            with self.assertRaises(ValueError): receipt.load(a,b,90)
        for n in (80.,'90',True,81):
            with self.assertRaises(ValueError): receipt.load(orig,idx,n)

    def test_reset(self):
        for j in (300,800):
            z={k:[[0.]*(j+3) for _ in range(2)] for k in 'qpa'}
            mid={k:[x[:] for x in z[k]] for k in z}
            mid['p'][0][j-1]=1/32
            # The all-zero physical state is exactly stationary. Chaining
            # its mathematical endpoint would lose the stored momentum.
            chained=e.one(j,z,z)
            direct=e.one(j,mid,z)
            self.assertGreater(direct,chained)
            seen=[]
            one=e.one
            def spy(face,a,b):
                if len(seen)==2: raise StopIteration
                seen.append(one(face,a,b))
                return seen[-1]
            with patch.object(e,'one',spy),self.assertRaises(StopIteration):
                e._trace(j,enumerate([z,mid,z,z],10000))
            self.assertEqual(seen,[one(j,z,mid),direct])

    def test_swap(self):
        b,cm,pair=build()
        # Preserve every payload byte and supply another ruler's completion pin.
        wrong=dict(pair[0],onset=80,completion=receipt.FRESH[80])
        with patch.object(receipt,'load',return_value=(wrong,pair[1])),patch.object(oracle,'review') as review:
            with self.assertRaisesRegex(ValueError,'digest mismatch'):
                joined.candidate(b,cm,orig,idx,80,800)
            review.assert_not_called()
        for k in oracle.START:
            altered=dict(pair[0],whole_sha256=dict(pair[0]['whole_sha256'],**{k:'0'*64}))
            with self.assertRaisesRegex(ValueError,'independent whole-record'):
                joined.reconstruct(b,cm,altered,pair[1])
        b['chunks/q3_cache.chunk0001.bin']=b'x'+b['chunks/q3_cache.chunk0001.bin'][1:]
        with self.assertRaisesRegex(ValueError,'digest mismatch'):
            joined.reconstruct(b,cm,*pair)

    def check_stop(self,fault):
        b,cm,pair=build(fault)
        self.assertEqual(len(b),200)
        with patch.dict(receipt.FRESH,{pair[0]['onset']:pair[0]['completion']}),patch.object(receipt,'load',return_value=pair),patch.object(joined.fixed_c,'read') as c,patch.object(joined.reader_r,'read') as r,patch.object(e,'_trace') as trace:
            row=joined.candidate(b,cm,orig,idx,90,800)
            for mock in (c,r,trace): mock.assert_not_called()
        self.assertFalse(row['admitted'])
        self.assertTrue({'C','R','steps','B_update'}.isdisjoint(row))
        return row['audit']['result']

    def test_first_cache(self):
        x=self.check_stop('ambiguity')
        self.assertEqual(x['status'],'INDETERMINATE')
        self.assertEqual(x['first_ambiguity']['tick'],10000)
        self.assertEqual(x['coverage']['force_count'],6417604)

    def test_terminal(self):
        x=self.check_stop('halo')['first']
        self.assertEqual((x['tick'],x['field'],x['cell'],x['stage']),(14000,'D',801,'force'))

    def test_handoff(self):
        # Exercise real verification and projection. Instrument only downstream
        # numerical calls and substitute a synthetic trust root at the test seam.
        from fractions import Fraction as F
        b,cm,pair=build(onset=80)
        rows_seen=[]
        def cr(face,rows):
            self.assertEqual(face,300)
            self.assertEqual(len(rows),4001)
            self.assertEqual([len(rows[-1][k][0]) for k in 'qpa'],[303,302,301])
            rows_seen.append(rows)
            return (F(0),)*3
        def trace(face,it):
            self.assertEqual(face,300)
            self.assertIs(rows_seen[0],rows_seen[1])
            data=tuple(it)
            self.assertEqual(len(data),4001)
            for i,(tick,row) in enumerate(data):
                self.assertEqual(tick,10000+i)
                self.assertIs(row,rows_seen[0][i])
            return F(4000),(F(1),)*4000
        with patch.dict(receipt.FRESH,{pair[0]['onset']:pair[0]['completion']}),patch.object(receipt,'load',return_value=pair),patch.object(joined.fixed_c,'read',cr),patch.object(joined.reader_r,'read',cr),patch.object(e,'_trace',trace):
            row=joined.candidate(b,cm,orig,idx,80,300)
        self.assertEqual(row['scope']['completion'],pair[0]['completion'])
        self.assertEqual(row['steps'][-1],(13999,1))
        self.assertEqual(row['status'],'INDETERMINATE')
        self.assertFalse(row['admitted'])
        self.assertNotEqual(row['trace_sha256'],row['scoped_trace_sha256'])
        # Recompute the wire independently with the same 4000 unit bounds.
        import hashlib
        wire = b''.join(('%d 1/1\n' % tick).encode('ascii') for tick in range(10000,14000))
        def seal(scope):
            body = json.dumps(scope, separators=(',', ':'), sort_keys=True).encode('ascii')
            return hashlib.sha256(b'Q3a/r2\0' + body + b'\0' + wire).hexdigest()
        self.assertEqual(row['trace_sha256'], hashlib.sha256(wire).hexdigest())
        self.assertEqual(row['scoped_trace_sha256'], seal(row['scope']))
        self.assertNotEqual(row['scoped_trace_sha256'], seal(dict(row['scope'],face=800)))
