"""I/O and binding helpers shared by the Q3a dry-control stages (no physics)."""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
EVO_PATH = os.path.join(HERE, "pinned", "evo.py")

CAPTURE_NPZ = "capture.npz"
MANIFEST = "capture_manifest.json"
COMPLETION = "capture_completion.json"
STAGE_CHECKS = "stage_checks.json"
R_OUT = "R.json"
B_OUT = "B_update.json"
SEAL = "seal.json"
C_INTACT = "C_intact.json"
C_OMIT = "C_omit.json"
VERDICT = "verdict.json"

# Arrays in the capture: per step n = 0..N_s-1, full grid.
STAGE_ARRAYS = ("q0S", "q0D", "p0S", "p0D", "a0S", "a0D",
                "wS", "wD", "q1S", "q1D", "a1S", "a1D", "p1S", "p1D")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_array(a):
    import numpy as np
    b = np.ascontiguousarray(a, dtype="<f8").tobytes()
    return hashlib.sha256(b).hexdigest()


def write_json(path, obj):
    if os.path.exists(path):
        raise SystemExit("refusing to overwrite %s (one capture, one read)" % path)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write("\n")
    os.replace(tmp, path)


def read_json(path):
    with open(path) as f:
        return json.load(f)


def frac_str(x):
    """Exact rational as 'num/den'."""
    return "%d/%d" % (x.numerator, x.denominator)


def frac_parse(s):
    from fractions import Fraction
    n, d = s.split("/")
    return Fraction(int(n), int(d))


def source_shas():
    """sha256 of every file of the fixture (the build binding)."""
    out = {}
    for root, _dirs, files in os.walk(HERE):
        if "__pycache__" in root:
            continue
        for fn in sorted(files):
            p = os.path.join(root, fn)
            out[os.path.relpath(p, HERE)] = sha256_file(p)
    return dict(sorted(out.items()))


def fail(msg):
    sys.stderr.write("STOP: %s\n" % msg)
    raise SystemExit(2)


def load_capture(outdir):
    """Load the sealed capture after checking its manifest and completion record."""
    import numpy as np
    man_p = os.path.join(outdir, MANIFEST)
    comp_p = os.path.join(outdir, COMPLETION)
    npz_p = os.path.join(outdir, CAPTURE_NPZ)
    for p in (man_p, comp_p, npz_p):
        if not os.path.exists(p):
            fail("missing evidence %s (INDETERMINATE)" % p)
    man = read_json(man_p)
    comp = read_json(comp_p)
    if sha256_file(npz_p) != man["npz_sha256"]:
        fail("capture sha does not match manifest")
    if comp.get("manifest_sha256") != sha256_file(man_p):
        fail("completion record does not bind this manifest")
    z = np.load(npz_p, allow_pickle=False)
    arrs = {k: z[k] for k in z.files}
    for k, v in man["arrays"].items():
        a = arrs[k]
        if a.dtype.str != "<f8" or list(a.shape) != v["shape"] or sha256_array(a) != v["sha256"]:
            fail("array %s does not match manifest" % k)
    return man, arrs
