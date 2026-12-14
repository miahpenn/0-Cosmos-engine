"""Frozen JOIN1 research law. No engine registration or inferred release."""
from functools import lru_cache
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "sd_x2_held"
PINS = {
    HERE / "right.json": "37eb4c3121d4d628c43e08d858f08cd72e085cc379334b179d06cc08c4c25f79",
    OLD / "law.py": "d097fb713065f4243487332018aa3d69f305be5737176052d5f96e0c2fc49a8c",
    OLD / "knots.json": "7fdabad29cee460a7435a654c5bb13e78801cf19bc44704181fc17f72e2a513a",
}
J_LO, J_HI = 90.38, 90.43
U_SEAM, U_HI = 1.02, 1.03


def _verified_bytes(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"JOIN1 input pin mismatch: {path.name}")
    return raw


@lru_cache(maxsize=1)
def _inputs():
    data = {p: _verified_bytes(p, digest) for p, digest in PINS.items()}
    # Load the unchanged legacy family only after its source and knots verify.
    from research.sd_x2_held.law import family as old
    return old, tuple(tuple(row) for row in json.loads(data[HERE / "right.json"]))


def _basis(x):
    return ((1-x*x*(3-2*x), x*(1-x)**2, x*x*(3-2*x), x*x*(x-1)),
            (6*x*(x-1), 1-4*x+3*x*x, 6*x*(1-x), 3*x*x-2*x))


def _dot(a, b):
    return sum(i*j for i,j in zip(a,b,strict=True))


def _cell(j, u, old, ends):
    a,b=ends
    d=J_HI-J_LO
    s=(j-J_LO)/d
    h,g=_basis(s)
    v=(a[0],d*a[1],b[0],d*b[1])
    right=_dot(h,v)
    wr=_dot(g,v)/d
    er=a[2]+s*(b[2]-a[2])
    pr=a[3]+s*(b[3]-a[3])
    E,w,eu,P=old(j,U_SEAM)
    z=(U_SEAM-1)*50
    # Mixed derivative of the old quadratic-in-u energy, via its J derivative.
    wu=50*_dot((z-.5,-2*z,z+.5),[old(j,x)[1] for x in (.98,1.,U_SEAM)])
    D=U_HI-U_SEAM
    t=(u-U_SEAM)/D
    h,g=_basis(t)
    V=(E,D*eu,right,D*er)
    W=(w,D*wu,wr,D*(b[2]-a[2])/d)
    return _dot(h,V),_dot(h,W),_dot(g,V)/D,P+t*(pr-P)


def family(j, u):
    """Return (E, E_J, E_u at fixed J, P); reject unsupported calls."""
    try:
        finite = all(not isinstance(x, bool) and isfinite(x) for x in (j,u))
    except (TypeError, OverflowError):
        finite = False
    if not finite:
        raise ValueError("JOIN1 requires finite real coordinates")
    old,ends=_inputs()
    if u<=U_SEAM:
        return old(j,u)
    # This cell is branch-local. There is no implied continuation or release.
    if not (J_LO<=j<=J_HI and u<=U_HI):
        raise ValueError("outside JOIN1 local cell (J,u)")
    return _cell(j,u,old,ends)
