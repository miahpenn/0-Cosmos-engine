"""Explicit saved-boundary P4 install and checkpoint sibling.

Only the trusted #674 tick-1/tick-2 pair is supported. This is not a stepper,
a general ProductionState restorer, or a change to legacy checkpoint dispatch.
"""
from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import BadZipFile, ZipFile

import numpy as np

from . import lattice_wall as wall, production_kernel as native, v55_pirk_adapter
from .atomic_io import atomic_write_text

PAIR = ("e0e43f055b38d2dd486aa76bef21c5584a89626573364512a4821da986a1c78a",
        "98079561dc4d6f2d580fc0bf48b813c7bd96435232f93cd2f71dc7774b961932")
VERSION = "p4-native-wall-install-1"
LIMIT = 1 << 20
GEOM = ("a","b","X","alpha","beta","Aa","K","Lambda","B")
SCALAR = ("S","PS","D","PD","phi","Pi")
CONS = ("rest","energy_t","momentum_r")
FLUID = ("dm","baryon","radiation")
COORD = ("t","tau","e_folds")
NAMES = ("r",*GEOM,*SCALAR,*(f"{p}_{k}" for p in FLUID for k in CONS))


@dataclass(frozen=True)
class WallCheckpoint:
    native_npz: bytes
    companion: bytes


@dataclass(frozen=True)
class InstalledWall:
    state: native.ProductionState
    wall_tick: int
    tau_wall: float
    kdot: float
    roster: tuple
    ledger: tuple
    held: bytes


def _enable(enabled):
    if enabled is not True:
        raise ValueError("explicit saved wall install opt-in required")


def _sha(data):
    return sha256(data).hexdigest()


def _json(value):
    return json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False).encode()


def _sealed(data):
    digest,body=data.split(b"\n",1)
    if digest.decode()!=_sha(body):
        raise ValueError("invalid sealed research checkpoint")
    return json.loads(body)


def _trusted(saved,tick):
    if type(tick) is not int or tick not in (1,2) or type(saved) is not bytes:
        raise ValueError("unsupported trusted wall endpoint")
    if _sha(saved)!=PAIR[tick-1]:
        raise ValueError("wrong trusted wall endpoint")
    outer=_sealed(saved)
    inner=_sealed(bytes.fromhex(outer["inner"]))
    t_wall=tick*2**-11
    if (outer["tick"]!=tick or inner["tick"]!=tick
            or float.fromhex(outer["wall_time"])!=t_wall
            or float.fromhex(inner["tau_wall"])!=t_wall
            or len(inner["history"])!=tick):
        raise ValueError("trusted clock or ledger mismatch")
    held=inner["bind"]["held"]
    if (not bytes.fromhex(held)
            or any(row.get("held")!=held for row in inner["history"])):
        raise ValueError("held bytes disagree with trusted ledger")
    state=json.loads(bytes.fromhex(inner["state"]))
    if (state["grid"]!=[24,float(.5).hex(),float(12.).hex()]
            or state["slice"][-1] is not None or state["cycle"]!={"events":[]}
            or state["history"] or state["handoffs"] or state["lnv"] is not None):
        raise ValueError("unsupported fixture grid or omitted native metadata")
    arrays={}
    for key,(shape,dtype,buffer) in zip(NAMES,state["slice"][:-1],strict=True):
        arrays[key]=np.frombuffer(bytes.fromhex(buffer["bytes"]),dtype=dtype).reshape(shape)
    arrays.update({k:np.asarray(float.fromhex(state[k])) for k in COORD})
    return arrays,state,inner


def _construct(arrays):
    _,vacuum,_=v55_pirk_adapter.vendor_modules()
    g=wall.lattice_wall_grid(24,12.,clock="i")
    if not np.array_equal(arrays["r"],g.centers):
        raise ValueError("wall grid mismatch")
    q=vacuum.VacuumState(**{k:arrays[k].copy() for k in GEOM})
    f=native.ScalarFields(**{k:arrays[k].copy() for k in SCALAR})
    m=native.V55MatterState(*(native.ConservedSpecies(
        **{k:arrays[f"{p}_{k}"].copy() for k in CONS}) for p in FLUID))
    # _trusted already checked the fixture-default cycle/history/handoffs/volume reference.
    return native.ProductionState(grid=wall.bind(g,q),geometry=q,scalars=f,matter=m,
                                  **{k:float(arrays[k]) for k in COORD})


def _side(npz,saved,tick,state,inner):
    return _json(dict(version=VERSION, pair=PAIR, native_sha=_sha(npz),
        trusted_sha=_sha(saved), tick=tick, tau_wall=inner["tau_wall"],
        accepted_kdot=inner["alpha_kdot"], roster=inner["roster"], ledger=inner["history"],
        held=inner["bind"]["held"],
        native_omitted=dict(clock="i",cycle=state["cycle"],history=state["history"],
                            handoffs=state["handoffs"],volume_reference=state["lnv"])))


def _checked_npz(npz,expected):
    if type(npz) is not bytes or not 0<len(npz)<=LIMIT:
        raise ValueError("invalid native NPZ payload size")
    try:
        with ZipFile(BytesIO(npz)) as arc:
            entries=arc.infolist()
            if (sorted(x.filename for x in entries)!=sorted(k+".npy" for k in expected)
                    or sum(x.file_size for x in entries)>LIMIT):
                raise ValueError("native NPZ members or expanded size mismatch")
        with np.load(BytesIO(npz),allow_pickle=False) as z:
            actual={name:z[name] for name in z.files}
    except (OSError, EOFError, BadZipFile) as exc:
        raise ValueError("invalid native NPZ archive") from exc
    for k,wanted in expected.items():
        value=actual[k]
        if (value.dtype.str!=wanted.dtype.str or value.shape!=wanted.shape
                or value.tobytes(order="C")!=wanted.tobytes(order="C")):
            raise ValueError("native checkpoint field mismatch: "+k)
    return actual


def prepare(saved, *, tick, enabled=False):
    """Run the existing native writer on a detached, authenticated endpoint."""
    _enable(enabled)
    expected,state,inner=_trusted(saved,tick)
    with TemporaryDirectory(prefix="wall-native-stage-") as temp:
        path=Path(temp)/"state.npz"
        native.write_checkpoint_npz(_construct(expected),path)
        npz=path.read_bytes()
    bundle=WallCheckpoint(npz,_side(npz,saved,tick,state,inner))
    reload(bundle,saved,tick=tick,enabled=True)
    return bundle


def reload(bundle,saved,*,tick,enabled=False):
    """Exact bounded NPZ inverse; no initialize, source, gauge, RHS, or step."""
    _enable(enabled)
    if type(bundle) is not WallCheckpoint or type(bundle.companion) is not bytes:
        raise ValueError("expected immutable wall checkpoint bundle")
    expected,state,inner=_trusted(saved,tick)
    arrays=_checked_npz(bundle.native_npz,expected)
    if bundle.companion!=_side(bundle.native_npz,saved,tick,state,inner):
        raise ValueError("wall companion mismatch")
    meta=json.loads(bundle.companion)
    return InstalledWall(_construct(arrays),tick,float.fromhex(meta["tau_wall"]),
        float.fromhex(meta["accepted_kdot"]),tuple(meta["roster"]),tuple(meta["ledger"]),
        bytes.fromhex(meta["held"]))


class WallInstallOwner:
    """Single-threaded in-memory owner of one immutable NPZ/companion pair."""
    def __init__(self,bundle,left,*,enabled=False):
        _enable(enabled)
        reload(bundle,left,tick=1,enabled=True)
        self._accepted=bundle
        self._busy=False

    def checkpoint_bytes(self):
        return self._accepted

    def install(self,left,right,candidate,*,enabled=False,veto=None):
        _enable(enabled)
        if self._busy:
            raise ValueError("reentrant wall install")
        prior=self._accepted
        self._busy=True
        try:
            reload(prior,left,tick=1,enabled=True)
            detached=reload(candidate,right,tick=2,enabled=True)
            # The callback sees a separate freshly decoded object, not the return.
            if veto is not None and veto(reload(candidate,right,tick=2,enabled=True)) is not None:
                raise ValueError("late saved wall install veto")
            if self._accepted is not prior:
                raise ValueError("wall owner changed during staging")
        finally:
            self._busy=False
        self._accepted=candidate  # no fallible work after the sole commit point
        return detached


def publish(path,bundle,saved,*,tick,enabled=False):
    """Single durable-file replacement, separate from in-memory installation."""
    _enable(enabled)
    reload(bundle,saved,tick=tick,enabled=True)
    payload=_json(dict(version=VERSION,npz=bundle.native_npz.hex(),
                       companion=bundle.companion.hex())).decode()
    atomic_write_text(path,payload)


def read_published(path,saved,*,tick,enabled=False):
    _enable(enabled)
    with Path(path).open("rb") as stream:
        raw=stream.read(4*LIMIT+1)
    if len(raw)>4*LIMIT:
        raise ValueError("oversize wall publication")
    row=json.loads(raw)
    if type(row) is not dict or set(row)!={"version","npz","companion"} or row["version"]!=VERSION:
        raise ValueError("wrong wall publication version or schema")
    bundle=WallCheckpoint(bytes.fromhex(row["npz"]),bytes.fromhex(row["companion"]))
    reload(bundle,saved,tick=tick,enabled=True)
    return bundle
