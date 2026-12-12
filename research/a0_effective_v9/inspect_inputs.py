import sys, hashlib, json, numpy as np
npz, fb = sys.argv[1], sys.argv[2]
z = np.load(npz, allow_pickle=False)
out = {}
for k in sorted(z.files):
    a = z[k]
    if k.startswith('t0_') or k=='r':
        out[k] = dict(shape=list(a.shape), dtype=str(a.dtype), sha256_c_bytes=hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest())
print(json.dumps(dict(keys=z.files, arrays=out), indent=1))
r = z['r'] if 'r' in z.files else None
if r is not None:
    i = np.arange(len(r)); print('r grid (i+0.5)*0.05 exact:', bool(np.array_equal(r, (i+0.5)*0.05)), len(r))
DR, DT, W = .05, .025, 1.8995
k = 2/DR*np.arcsin(DR/2*np.sqrt((2/DT*np.sin(W*DT))**2-2))
c = dict(k=float(k), cos_phase=float(np.cos(k*DR)), sin_phase=float(np.sin(k*DR)), omega_v=float(np.sin(2*W*DT)/DT))
print(json.dumps({n:[repr(v), v.hex()] for n,v in c.items()}, indent=1))
f = json.load(open(fb))
print({kk:f.get(kk) for kk in ('v7_sha256','source_hashes','dr','dt','end','platform','python','numpy','scipy')})
print({lab:{kk:v.get(kk) for kk in ('box','sponge_start','frequency')} for lab,v in f['cases'].items()})
