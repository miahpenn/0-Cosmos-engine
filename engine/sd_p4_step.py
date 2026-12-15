"""Explicit frozen-interior P4 transport. No integration into existing callers."""
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
import json
from math import fsum, isfinite, sqrt, ulp
from pathlib import Path
from types import MappingProxyType

import numpy as np

from .sd_p4_zero_step import Stream, _prepare


class StepRefused(ValueError):
    """The caller keeps its previous immutable state on refusal."""


FROZEN_SOURCES = (
    "sd_p4_step.py", "sd_p4_zero_step.py", "valencia.py",
    "lattice_wall.py", "matter_system.py", "model_constants.py",
)
METRIC = ("a", "b", "X", "alpha", "beta", "Aa", "K", "Lambda", "B")
FIELDS = ("S", "PS", "D", "PD", "phi", "Pi")


def _source_pins():
    root = Path(__file__).resolve().parent
    return {name: sha256((root/name).read_bytes()).hexdigest() for name in FROZEN_SOURCES}


def _canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def _finite(x):
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, (int, float, np.integer, np.floating)):
        raise StepRefused("expected a finite number")
    x = float(x)
    if not isfinite(x):
        raise StepRefused("expected a finite number")
    return x


def _array(value, n):
    result = np.asarray(value, dtype=np.float64)
    if result.shape != (n,) or not np.all(np.isfinite(result)):
        raise StepRefused("invalid frozen array")
    return result


@dataclass(frozen=True)
class Beam:
    stream_id: str
    p_r: float


@dataclass(frozen=True)
class Transfer:
    face: int
    donor: int
    receiver: int
    stream_id: str
    credit: tuple

    @property
    def debit(self):
        return tuple(-x for x in self.credit)


@dataclass(frozen=True)
class Snapshot:
    index: int
    stocks: tuple
    ledger: tuple
    identity: str


class FrozenInteriorStepper:
    """Narrow launch surface: flat unit radial cells, resolved D, constant phi.

    A Beam's canonical momentum is fixed, and identities are separate even
    when directions or weights match. Each moving beam has an empty closing
    guard cell. The step refuses rather than treating it as a boundary model.
    The caller owns the returned snapshot.
    """

    def __setattr__(self, name, value):
        if getattr(self, "_sealed", False):
            raise AttributeError("stepper binding is immutable")
        super().__setattr__(name, value)

    def __init__(self, grid, geometry, fields, matter, *, active, beams, dt,
                 beta=-0.04, enabled=False):
        if enabled is not True:
            raise StepRefused("frozen interior stepping requires explicit opt-in")
        self._slice = (grid, geometry, fields, matter)
        self.dt, self.beta = _finite(dt), _finite(beta)
        if self.dt <= 0:
            raise StepRefused("dt must be positive")
        self.active = tuple(active)
        self.beams = tuple(beams)
        if (len(self.active) < 2 or any(type(i) is not int for i in self.active)
                or self.active != tuple(range(self.active[0], self.active[-1]+1))):
            raise StepRefused("active cells must form an interior interval")
        if (not self.beams or any(type(b) is not Beam or type(b.stream_id) is not str
                                  or not b.stream_id for b in self.beams)):
            raise StepRefused("invalid beam roster")
        self._pr = MappingProxyType({b.stream_id: _finite(b.p_r) for b in self.beams})
        if len(self._pr) != len(self.beams):
            raise StepRefused("duplicate beam identity")
        self._slice_binding, phi = self._read_background()
        u = float(np.exp(-2*self.beta*phi))
        if not isfinite(u) or u <= 0:
            raise StepRefused("invalid constant medium")
        self.mass = sqrt(2*u)
        try:
            energy = {beam: sqrt(self.mass**2 + p*p) for beam,p in self._pr.items()}
        except OverflowError as exc:
            raise StepRefused("kinematics out of range") from exc
        if not all(isfinite(e) and e>0 for e in energy.values()):
            raise StepRefused("kinematics out of range")
        self._energy = MappingProxyType(energy)
        self.faces = self.active[1:]
        self._volumes = MappingProxyType({i: Fraction(3*i*i+3*i+1, 3) for i in self.active})
        rates = []
        for beam,p in self._pr.items():
            speed = max(Fraction.from_float(abs(p/self._energy[beam])),
                        Fraction.from_float(abs(p))/Fraction.from_float(self._energy[beam]))
            for f in self.faces:
                donor = f-1 if p>0 else f
                rates.append(Fraction(3,2)*speed*f*f/self._volumes[donor])
        fastest = max(rates)
        self.cfl_cap = 1/fastest if fastest else None
        pins = _source_pins()
        manifest = dict(version=1, sources=pins, background=self._slice_binding,
                        active=self.active, beams=sorted(self._pr.items()),
                        dt=self.dt.hex(), beta=self.beta.hex(),
                        cfl_cap=None if self.cfl_cap is None else str(self.cfl_cap),
                        numpy=np.__version__)

        self.identity = sha256(_canonical(manifest)).hexdigest()
        self._sealed = True

    def _read_background(self):
        grid, geometry, fields, matter = self._slice
        r = np.asarray(grid.centers,dtype=np.float64)
        if (r.ndim != 1 or not np.array_equal(r,np.arange(r.size)+0.5)
                or not (1 <= self.active[0] and self.active[-1] < r.size-1)):
            raise StepRefused("requires unit radial cells and inert padding")
        n = r.size
        arrays = [r]
        for key in METRIC:
            a = _array(getattr(geometry,key),n)
            if not np.all(a == (1. if key in ("a","b","X","alpha") else 0.)):
                raise StepRefused("requires flat frozen geometry")
            arrays.append(a)
        phi = _array(fields.phi,n)
        for key in FIELDS:
            a = _array(getattr(fields,key),n)
            if not np.all(a == (phi[0] if key == "phi" else 0.)):
                raise StepRefused("requires constant scalar and no live fields")
            arrays.append(a)
        for key in ("dark_matter", "baryons", "radiation", "charged_dust"):
            species = getattr(matter,key)
            if species is None:
                if key == "dark_matter":
                    raise StepRefused("requires explicit empty legacy dark matter")
                continue
            for attr in ("rest","energy_t","momentum_r"):
                a = _array(getattr(species,attr),n)
                if not np.all(a == 0):
                    raise StepRefused("legacy matter is outside scope")
                arrays.append(a)
        # d1 and optional fourth-order gradients are additionally checked by
        # the face kernel's exchange readout before any accepted update.
        payload = [x.astype("<f8",copy=False).tobytes().hex() for x in arrays]
        return sha256(_canonical(payload)).hexdigest(),float(phi[0])

    def _unchanged(self):
        if self._read_background()[0] != self._slice_binding:
            raise StepRefused("frozen slice changed")

    def _closing(self, cell, beam):
        p = self._pr[beam]
        return (p > 0 and cell == self.active[-1]) or (p < 0 and cell == self.active[0])

    def initialize(self, streams):
        self._unchanged()
        stocks = {}
        for s in streams:
            if (type(s) is not Stream or type(s.cell) is not int or
                    s.cell not in self.active or s.species != "d" or
                    s.stream_id not in self._pr or _finite(s.L2) != 0 or
                    _finite(s.p_r) != self._pr[s.stream_id]):
                raise StepRefused("seed is outside resolved radial D scope")
            if self._closing(s.cell,s.stream_id):
                raise StepRefused("seed in beam closing cell")
            key = (s.cell,s.stream_id)
            n = _finite(s.number) * float(self._volumes[s.cell])
            if not isfinite(n) or n <= 0 or key in stocks:
                raise StepRefused("duplicate, empty or nonfinite seed")
            stocks[key] = (n,n*self.mass,n*self._energy[s.stream_id],n*self._pr[s.stream_id])
        state = Snapshot(0,tuple(sorted(stocks.items())),(),self.identity)
        self._validate(state)
        return state

    def _validate(self,state):
        if (type(state) is not Snapshot or state.identity != self.identity or
                type(state.index) is not int or state.index < 0 or
                type(state.ledger) is not tuple or len(state.ledger) != state.index or
                type(state.stocks) is not tuple):
            raise StepRefused("snapshot identity or shape differs")
        owners = [key for key,_ in state.stocks]
        if len(set(owners)) != len(owners) or tuple(sorted(owners)) != tuple(owners):
            raise StepRefused("noncanonical owner roster")
        for (cell,beam),vals in state.stocks:
            if (type(cell) is not int or cell not in self.active or beam not in self._pr
                    or type(vals) is not tuple or len(vals) != 4):
                raise StepRefused("invalid stock owner")
            if self._closing(cell,beam):
                raise StepRefused("stock in beam closing cell")
            n,m,e,p = map(_finite,vals)
            if n <= 0:
                raise StepRefused("nonpositive stored number")
            ref = (n*self.mass,n*self._energy[beam],n*self._pr[beam])
            for got,want in zip((m,e,p),ref,strict=True):
                # Future multi-stream collision/merge laws are not part of this stepper.
                if not isfinite(want) or abs(got-want) > 64*ulp(want):
                    raise StepRefused("stock is off its fixed radial mass shell")
        for step in state.ledger:
            if type(step) is not tuple:
                raise StepRefused("invalid ledger step")
            keys = []
            for t in step:
                if (type(t) is not Transfer or type(t.face) is not int or
                        type(t.donor) is not int or type(t.receiver) is not int or
                        t.face not in self.faces or {t.donor,t.receiver} != {t.face-1,t.face}
                        or t.stream_id not in self._pr or type(t.credit) is not tuple
                        or len(t.credit) != 4 or _finite(t.credit[0]) <= 0):
                    raise StepRefused("invalid ledger face")
                if self._closing(t.receiver,t.stream_id):
                    raise StepRefused("ledger credits beam closing cell")
                for v in t.credit:
                    _finite(v)
                keys.append((t.face,t.donor,t.stream_id))
            if keys != sorted(set(keys)):
                raise StepRefused("duplicate or out-of-order ledger owner")

    def step(self,state,*,veto=None):
        """Return one newly accepted state, or throw before the caller commits it."""
        self._unchanged()
        self._validate(state)
        old = dict(state.stocks)
        streams = tuple(Stream(i,beam,"d",v[0]/float(self._volumes[i]),self._pr[beam],0.)
                        for (i,beam),v in state.stocks)
        _, rows, exchange, blocked = _prepare(*self._slice,streams,self.faces,self.beta,
                                              centre_open=False)
        if blocked or any(x.matter_energy != 0 or x.matter_momentum != 0 for x in exchange):
            raise StepRefused("boundary or exchange is outside scope")
        transfers = []
        gross = {}
        updates = {}
        owners = set()
        keyed = set()
        for row in sorted(rows,key=lambda x:(x.face,x.donor,x.stream_id)):
            donor,receiver = (row.donor,row.stream_id),(row.receiver,row.stream_id)
            key = (row.face,*donor)
            if (key in keyed or row.face not in self.faces or donor not in old
                    or {row.donor,row.receiver} != {row.face-1,row.face}
                    or (row.receiver-row.donor)*self._pr[row.stream_id] <= 0
                    or row.species != "d" or row.donor_delta != tuple(-x for x in row.receiver_delta)):
                raise StepRefused("invalid or duplicate face rate")
            if self._closing(row.receiver,row.stream_id):
                raise StepRefused("transfer into beam closing cell")
            keyed.add(key)
            tr = Transfer(row.face,row.donor,row.receiver,row.stream_id,
                          tuple(_finite(self.dt*x) for x in row.receiver_delta))
            if tr.credit[0] <= 0:
                raise StepRefused("nonpositive extensive transfer")
            gross.setdefault(donor,[]).append(tr.credit[0])
            for owner,vals in ((donor,tr.debit),(receiver,tr.credit)):
                owners.add(owner)
                buckets=updates.setdefault(owner,[[] for _ in vals])
                for acc,v in zip(buckets,vals,strict=True):
                    acc.append(v)
            transfers.append(tr)
        if any(fsum(v) > old[k][0] for k,v in gross.items()):
            raise StepRefused("gross old-stock overdraw")
        if self.cfl_cap is not None and Fraction.from_float(self.dt) > self.cfl_cap:
            raise StepRefused("CFL limit")
        staged=[]
        for k in sorted(old.keys() | owners):
            vals=old.get(k,(0.,)*4)
            if k in updates:
                vals=tuple(fsum([v,*a]) for v,a in zip(vals,updates[k],strict=True))
            if vals[0] == 0. and all(v==0. for v in vals):
                continue
            staged.append((k,vals))
        trial=Snapshot(state.index+1,tuple(staged),state.ledger+(tuple(transfers),),self.identity)
        self._validate(trial)
        if veto is not None:
            veto(trial)
        self._unchanged()
        return trial

    def encode(self,state):
        self._unchanged()
        self._validate(state)
        data=dict(index=state.index,identity=state.identity,stocks=state.stocks,
                  ledger=[[list((t.face,t.donor,t.receiver,t.stream_id,t.credit)) for t in step]
                          for step in state.ledger])
        return _canonical(dict(data=data,sha256=sha256(_canonical(data)).hexdigest()))

    def resume(self,raw,*,expected_step):
        try:
            env=json.loads(raw)
            data=env["data"]
            stocks=tuple((tuple(key),tuple(vals)) for key,vals in data["stocks"])
            ledger=tuple(tuple(Transfer(a,b,c,d,tuple(e)) for a,b,c,d,e in row)
                         for row in data["ledger"])
            state=Snapshot(data["index"],stocks,ledger,data["identity"])
            if type(expected_step) is not int or expected_step != state.index or self.encode(state)!=raw:
                raise StepRefused("different checkpoint identity, step or encoding")
        except (KeyError,TypeError,ValueError,OverflowError) as exc:
            raise StepRefused("refused checkpoint") from exc
        return state
