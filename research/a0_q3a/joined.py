"""Held diagnostic adapter. No score, runtime clearance or CLI."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from types import MappingProxyType
import oracle, fixed_c, reader_r, enclosure

import receipt
PINS = {
    receipt: 'dcb56999b4d5f5d8654e341009660fe1597612f7a1aeda69c4682f77eda9dbd2',
    oracle: '44e1b4b102ccf752cce24be5348d988c1eeacff15bba8e06c8b047010f8863a4',
    fixed_c: 'fe0e565c981e9e97ca585a086532101a69090290e0676a22779321023378cbf4',
    reader_r: '6f5bf5c2b7a84c16dcfa488cf091ad89276bc2448252557a378321800ffdd0da',
    enclosure: 'a151d22a6b7f581874925ca6dfd1a1045a64bf28c0cfbcad2dc5f6adf758eaf2',
}


def methods():
    root = Path(__file__).resolve().parent
    pins = {}
    for mod, expected in PINS.items():
        path = root / (mod.__name__ + '.py')
        oracle.require(Path(mod.__file__).resolve() == path, 'module origin')
        oracle.checked(path.read_bytes(), expected)
        pins[path.name] = expected
    pins['joined.py'] = sha256(Path(__file__).read_bytes()).hexdigest()
    return pins


def reconstruct(bundle, completion, trusted, stdout):
    """Exactly the 200 listed members, relative paths to immutable bytes."""
    oracle.require(type(bundle) is dict and all(type(k) is str and type(v) is bytes
                   for k,v in bundle.items()), 'bundle types')
    members = bundle.copy()
    oracle.require(type(completion) is bytes, 'completion bytes')
    oracle.checked(completion,trusted['completion'])
    proof = dict(stdout=stdout,completion=completion,run=members['run_record.json'],
                 ticks=members['tick_row_sha256.txt'],sums=members['SHA256SUMS'],
                 manifests={k:members['chunks/'+k+'.manifest.json'] for k in oracle.START})
    hashes, manifests, entries, _ = oracle.bind(proof,trusted)
    oracle.require(members.keys()==entries.keys(),'inventory')
    for path,raw in members.items():
        oracle.require(len(raw)==entries[path]['bytes'],'size '+path)
        oracle.checked(raw,entries[path]['sha256'])
    files = {k:members[k+'.npy'] for k in ('r','sig')}
    for name in oracle.START:
        expected = trusted['whole_sha256'][name]
        oracle.require(hashes[name]==expected,'independent whole-record pin')
        parts = manifests[name]['chunks']
        paths = ['chunks/%s.chunk%04d.bin'%(name,i) for i in range(64)]
        oracle.require(['chunks/'+c['file'] for c in parts]==paths,'ordered chunks')
        files[name] = oracle.checked(b''.join(members[k] for k in paths),expected)
    return files, proof


def candidate(bundle, completion, original, index, onset, face):
    """One face. Exceptions block the row. No caller-supplied trust flags."""
    pins = methods()
    oracle.require(type(face) is int and face in (300,800), 'face')
    trusted, stdout = receipt.load(original,index,onset)
    oracle.require(trusted['onset']==onset and trusted['completion']==receipt.FRESH[onset],
                   'independent ruler')
    files, proof = reconstruct(bundle,completion,trusted,stdout)
    # Force and stage checks run on the original full widths, including force
    # at tick 14000 with trajectory cell 802. Do not pass in a scan receipt.
    audit = oracle.review(files, proof, trusted)
    scan = audit['result']
    scope = dict(onset=onset, completion=trusted['completion'], face=face,
                 first_step=10000, last_step=13999, terminal=14000,
                 methods=pins, identity=audit['identity'])
    held = dict(scope=scope, audit=audit, status='INDETERMINATE', admitted=False)
    if (scan['status'] != 'LOCAL_BITS_AGREE' or scan['first_ambiguity'] is not None
            or scan.get('coverage') != oracle.COVERAGE):
        return dict(held, reason='force or stage not established')
    # Reopen views of the very same immutable NPY bytes. No caller-provided
    # projection, separate trace, end-only replacement or grouped substitute.
    hashes, manifests, entries, _ = oracle.bind(proof, trusted)
    def view(name):
        return oracle.array(name, files[name], hashes[name], manifests[name], entries)
    trajectory, cache = view('trajectory'), view('q3_cache')
    def row(k):
        t = trajectory[k+1]  # native trajectory begins at 9999
        def pair(lines, width):
            return tuple(tuple(line[:width].tolist()) for line in lines)
        return MappingProxyType(dict(q=pair(t[:2],face+3), p=pair(t[2:],face+2),
                                     a=pair(cache[k],face+1)))
    rows = tuple(row(k) for k in range(4001))
    c = fixed_c.read(face, rows)
    r = reader_r.read(face, rows)
    total, bounds = enclosure._trace(face, enumerate(rows,10000))
    oracle.require(len(bounds)==4000 and all(type(x) is F and x>=0 for x in bounds)
                   and type(total) is F and sum(bounds,F())==total, 'allowance')
    oracle.require(c[0]==c[1]+c[2] and r[0]==r[1]+r[2], 'signed decomposition')
    trace = tuple(enumerate(bounds,10000))
    wire = ''.join(f'{k} {x.numerator}/{x.denominator}\n' for k,x in trace).encode('ascii')
    import json
    context = json.dumps(scope,sort_keys=True,separators=(',',':')).encode('ascii')
    scoped = sha256(b'Q3a/r2\x00'+context+b'\x00'+wire).hexdigest()
    return dict(held, scoped_trace_sha256=scoped, reason='runtime equivalence unproven; diagnostics only',
                C=c, R=r, steps=trace, trace_sha256=sha256(wire).hexdigest(),
                B_update=total)
