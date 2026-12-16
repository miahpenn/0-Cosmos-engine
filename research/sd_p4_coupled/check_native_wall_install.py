"""Explicit solver-free controls. Not a test-discovery or CLI entry."""
from dataclasses import replace
from importlib import import_module
from io import BytesIO
from pathlib import Path
import json
import sys
from unittest.mock import patch
import warnings
from zipfile import ZipFile

import numpy as np

from engine import atomic_io, production_kernel as native, lattice_wall


def _refuses(fn, expected):
    try:
        fn()
    except expected:
        return
    raise AssertionError("expected refusal")


def _never(*args, **kwargs):
    raise AssertionError("forbidden solver, RHS, P4 hook or evolution")


class _PreReplaceError:
    def __getattr__(self,key):
        return getattr(atomic_io_os,key)

    def replace(self,*args):
        raise OSError("injected before atomic replacement")


# Capture the real OS object so the proxy never patches the global os module.
atomic_io_os=atomic_io.os
MODULE="engine.sd_p4_wall_install"


def _legacy_bytes(state):
    g=state.grid
    geometry=("a","b","X","alpha","beta","Aa","K","Lambda","B")
    scalars=("S","PS","D","PD","phi","Pi")
    arrays=[g.centers]
    arrays.extend(getattr(state.geometry,key) for key in geometry)
    arrays.extend(getattr(state.scalars,key) for key in scalars)
    for species in ("dark_matter","baryons","radiation"):
        arrays.extend(getattr(getattr(state.matter,species),key)
                      for key in ("rest","energy_t","momentum_r"))
    return (tuple((a.dtype.str,a.shape,a.tobytes()) for a in arrays),
            repr((type(g),g.n,g.dr,g.r_max,getattr(g,"clock",None),state.t,state.tau,
                  state.e_folds,state.cycle,state.history,state.handoffs,
                  state.ln_proper_volume_initial,state.electromagnetic,
                  state.matter.charged_dust)))


def _legacy_checkpoint(kernel,state,path):
    with patch.object(lattice_wall,"lattice_wall_grid",side_effect=_never), \
            patch.object(native,"write_checkpoint_npz",wraps=native.write_checkpoint_npz) as writer:
        kernel.checkpoint(state,path)
        writer.assert_called_once_with(state,path)
    return path.read_bytes()


def check(folder,left,right,legacy_state,*,enabled=False):
    """Future reviewed entry, in a fresh process with a valid nonempty legacy state."""
    if enabled is not True:
        raise ValueError("explicit native wall install check opt-in required")
    if MODULE in sys.modules:
        raise ValueError("run legacy baseline before importing the opt-in sibling")
    folder=Path(folder)
    if (type(legacy_state) is not native.ProductionState
            or not np.any(legacy_state.matter.dark_matter.rest>0)
            or legacy_state.electromagnetic is not None
            or legacy_state.matter.charged_dust is not None):
        raise ValueError("ordinary nonempty legacy state required")
    kernel=native.V55ProductionKernel()
    with patch.object(native.V55ProductionKernel,"step",side_effect=_never), \
            patch.object(native.V55ProductionKernel,"initialize",side_effect=_never), \
            patch.object(native.V55ProductionKernel,"_rhs",side_effect=_never), \
            patch.object(native.V55ProductionKernel,"diagnostics",side_effect=_never), \
            patch.object(native.V55ProductionKernel,"_solve_lapse_for_state",side_effect=_never), \
            patch.object(native.V55ProductionKernel,"_wall_rhs",side_effect=_never), \
            patch.object(lattice_wall,"wall_lapse_shape",side_effect=_never), \
            patch.object(lattice_wall,"solve_wall_lapse",side_effect=_never), \
            patch.object(lattice_wall,"wall_species_rhs",side_effect=_never), \
            patch.object(np.linalg,"solve",side_effect=_never):
        original=_legacy_bytes(legacy_state)
        before=_legacy_checkpoint(kernel,legacy_state,folder/"legacy-before.npz")
        if _legacy_bytes(legacy_state)!=original:
            raise AssertionError("legacy baseline mutated the input")
        # Import only after the baseline has been captured, with no-entry spies active.
        api=import_module(MODULE)
        _check(api,folder,left,right)
        with patch.object(api,"_trusted",side_effect=_never):
            after=_legacy_checkpoint(kernel,legacy_state,folder/"legacy-after.npz")
        if after!=before or _legacy_bytes(legacy_state)!=original:
            raise AssertionError("legacy checkpoint or its input bytes changed")
    return True


def _bound(view,other=None):
    state=view.state
    for name in ("a","b","Aa","Lambda"):
        arr=getattr(state.geometry,name)
        if getattr(state.grid.tensor_fields,name) is not arr:
            raise AssertionError("wall tensor not rebound to fresh geometry: "+name)
        if other is not None and np.shares_memory(arr,getattr(other.state.geometry,name)):
            raise AssertionError("detached wall tensor aliases sibling geometry: "+name)


def _reserialized(api,folder,name,view,saved,tick,original):
    path=folder/(name+".npz")
    native.write_checkpoint_npz(view.state,path)
    npz=path.read_bytes()
    _,state,inner=api._trusted(saved,tick)
    side=api._side(npz,saved,tick,state,inner)
    meta=json.loads(side)
    loaded=view.state
    omitted=dict(clock=loaded.grid.clock,cycle={"events":loaded.cycle.events},
                 history=loaded.history,handoffs=loaded.handoffs,
                 volume_reference=loaded.ln_proper_volume_initial)
    if (omitted!=meta["native_omitted"] or not lattice_wall.is_lattice_wall(loaded.grid)
            or (loaded.grid.n,loaded.grid.dr,loaded.grid.r_max)!=(24,.5,12.)
            or loaded.electromagnetic is not None or loaded.matter.charged_dust is not None):
        raise AssertionError("reconstructed omitted native metadata mismatch")
    if (view.wall_tick!=tick or view.tau_wall!=float.fromhex(meta["tau_wall"])
            or view.kdot!=float.fromhex(meta["accepted_kdot"])
            or view.roster!=tuple(meta["roster"]) or view.ledger!=tuple(meta["ledger"])
            or view.held!=bytes.fromhex(meta["held"])
            or api.WallCheckpoint(npz,side)!=original):
        raise AssertionError("native reserialization or companion byte mismatch")
    (folder/(name+".companion.json")).write_bytes(side)


def _malformed_arrays(api,b,right):
    with ZipFile(BytesIO(b.native_npz)) as src:
        members=[(name,src.read(name)) for name in src.namelist()]
    def pack(items):
        output=BytesIO()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",UserWarning)  # Duplicate member is intentional.
            with ZipFile(output,"w") as arc:
                for name,value in items:
                    arc.writestr(name,value)
        return output.getvalue()
    with np.load(BytesIO(b.native_npz),allow_pickle=False) as z:
        arrays={k:z[k] for k in z.files}
    bad_arrays=[]
    for delta in (arrays["alpha"].astype(np.float32),arrays["alpha"].reshape(1,-1)):
        output=BytesIO()
        np.savez_compressed(output,**{**arrays,"alpha":delta})
        bad_arrays.append(output.getvalue())
    _,state,inner=api._trusted(right,2)
    for npz in (pack(members+[members[0]]),pack(members[1:]),*bad_arrays):
        yield api.WallCheckpoint(npz,api._side(npz,right,2,state,inner))


def _check(api,folder,left,right):
    a=api.prepare(left,tick=1,enabled=True)
    b=api.prepare(right,tick=2,enabled=True)
    owner=api.WallInstallOwner(a,left,enabled=True)
    sibling=api.WallInstallOwner(a,left,enabled=True)
    unpublished=folder/"flag-off-must-not-exist"
    with patch.object(api,"_trusted",side_effect=_never), \
            patch.object(api,"_checked_npz",side_effect=_never), \
            patch.object(native,"write_checkpoint_npz",side_effect=_never), \
            patch.object(api,"atomic_write_text",side_effect=_never), \
            patch.object(Path,"open",side_effect=_never):
        for kwargs in ({},{"enabled":False}):
            witnesses=(
                lambda: api.prepare(left,tick=1,**kwargs),
                lambda: api.reload(a,left,tick=1,**kwargs),
                lambda: api.WallInstallOwner(a,left,**kwargs),
                lambda: owner.install(left,right,b,**kwargs),
                lambda: api.publish(unpublished,b,right,tick=2,**kwargs),
                lambda: api.read_published(unpublished,right,tick=2,**kwargs),
            )
            for witness in witnesses:
                _refuses(witness,ValueError)
        if unpublished.exists() or owner.checkpoint_bytes()!=a:
            raise AssertionError("flag-off entry wrote or committed data")
    staged=[]
    def veto(view):
        staged.append(view)
        _refuses(lambda: owner.install(left,right,b,enabled=True),ValueError)
        return False
    for kwargs in ({},{"enabled":False}):
        _refuses(lambda: owner.install(left,right,b,**kwargs),ValueError)
    _refuses(lambda: owner.install(left,right,b,enabled=True,veto=veto),ValueError)
    if len(staged)!=1 or owner.checkpoint_bytes()!=a or sibling.checkpoint_bytes()!=a:
        raise AssertionError("veto did not stage tick 2 or changed accepted bytes")
    _reserialized(api,folder,"staged-veto",staged[0],right,2,b)
    target=api.reload(b,right,tick=2,enabled=True)
    _bound(staged[0],target)
    malformed=replace(b,native_npz=b"not an NPZ")
    swapped=replace(b,native_npz=a.native_npz)
    stale=replace(b,companion=a.companion)
    wrong=json.loads(b.companion)
    wrong["pair"]=[api.PAIR[1],api.PAIR[0]]
    mismatched=replace(b,companion=json.dumps(wrong,sort_keys=True,separators=(",",":")).encode())
    for bad in (malformed,swapped,stale,mismatched,*_malformed_arrays(api,b,right)):
        _refuses(lambda: owner.install(left,right,bad,enabled=True),ValueError)
        if owner.checkpoint_bytes()!=a:
            raise AssertionError("malformed-payload refusal changed accepted bytes")
    result=owner.install(left,right,b,enabled=True)
    _bound(result,target)
    _reserialized(api,folder,"accepted-detached",result,right,2,b)
    result.state.geometry.alpha[0]+=1
    result.state.geometry.Aa[0]+=1
    result.ledger[0]["clock"]["t0"]="branch-only"
    if owner.checkpoint_bytes()!=b or sibling.checkpoint_bytes()!=a:
        raise AssertionError("returned branch mutated an owner")
    _reserialized(api,folder,"post-branch-owner",
                  api.reload(owner.checkpoint_bytes(),right,tick=2,enabled=True),right,2,b)
    _reserialized(api,folder,"post-branch-sibling",
                  api.reload(sibling.checkpoint_bytes(),left,tick=1,enabled=True),left,1,a)
    _refuses(lambda: owner.install(left,right,b,enabled=True),ValueError)

    path=folder/"one-wall-bundle.json"
    api.publish(path,a,left,tick=1,enabled=True)
    previous=path.read_bytes()
    with patch.object(atomic_io,"os",_PreReplaceError()):
        _refuses(lambda: api.publish(path,b,right,tick=2,enabled=True),OSError)
    if path.read_bytes()!=previous or api.read_published(path,left,tick=1,enabled=True)!=a:
        raise AssertionError("failed publication changed previous complete payload")
    api.publish(path,b,right,tick=2,enabled=True)
    readback=api.read_published(path,right,tick=2,enabled=True)
    if readback!=b:
        raise AssertionError("published wall pair bytes changed")
    fresh=api.reload(readback,right,tick=2,enabled=True)
    _bound(fresh,target)
    _reserialized(api,folder,"published-reload",fresh,right,2,b)
