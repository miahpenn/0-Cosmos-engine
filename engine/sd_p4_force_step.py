"""Off-by-default P4 characteristics on a flat, frozen, off-centre slice.

No legacy stepping, remap, boundary model, or registration. Stock and
transfers are extensive per steradian. The caller owns the accepted snapshot.
Midpoint and Hermite event math follow the reviewed #662 research witness.
"""
from bisect import bisect_right
from dataclasses import asdict, dataclass, replace
from hashlib import sha256
import json
from math import copysign, fsum, isfinite, sqrt, ulp
from pathlib import Path

import numpy as np

from .sd_p4_step import FIELDS, METRIC, StepRefused, _array, _canonical, _finite, _source_pins
from .sd_p4_zero_step import Stream, radial_force


@dataclass(frozen=True)
class Packet:
    id: str
    owner: int
    r: float
    p: float
    weight: float
    l2: float
    species: str = "d"


@dataclass(frozen=True)
class Transfer:
    face: int
    packet: str
    ordinal: int
    t: float
    donor: int
    receiver: int
    credit: tuple  # (number, rest, energy, signed radial momentum, angular label)

    @property
    def debit(self):
        return tuple(-x for x in self.credit)

    @property
    def oriented(self):
        return tuple((self.receiver - self.donor) * x for x in self.credit)


@dataclass(frozen=True)
class Impulse:
    packet: str
    owner: int
    start: float
    stop: float
    value: float


@dataclass(frozen=True)
class Stage:
    transfers: tuple
    impulses: tuple


@dataclass(frozen=True)
class Snapshot:
    identity: str
    index: int
    t: float
    packets: tuple
    ledger: tuple


@dataclass(frozen=True)
class _Cubic:
    y0: float
    y1: float
    d0: float
    d1: float

    def coefficients(self):
        delta = self.y1 - self.y0
        return self.d0, 3 * delta - 2 * self.d0 - self.d1, -2 * delta + self.d0 + self.d1

    def __call__(self, x):
        if x == 0:
            return self.y0
        if x == 1:
            return self.y1
        b, c, d = self.coefficients()
        return self.y0 + x * (b + x * (c + x * d))

    def extrema(self):
        c, b, a = self.coefficients()
        b, a = 2 * b, 3 * a
        if a == 0:
            roots = () if b == 0 else (-c / b,)
        else:
            disc = b * b - 4 * a * c
            if disc <= 0:
                return ()
            q = -(b + copysign(sqrt(disc), b)) / 2
            roots = (q / a, c / q)
        return tuple(sorted({x for x in roots if 0 < x < 1}))


def _crossings(radius, face):
    """Split at extrema and keep only transverse roots in (0, 1]."""
    cuts = (0., *radius.extrema(), 1.)
    for left, right in zip(cuts, cuts[1:]):
        a, b = radius(left) - face, radius(right) - face
        if a * b < 0:
            lo, hi = left, right
            for _ in range(60):
                mid = (lo + hi) / 2
                if mid in (lo, hi):
                    break
                c = radius(mid) - face
                if c == 0:
                    lo = hi = mid
                    break
                if (c < 0) == (a < 0):
                    lo = mid
                else:
                    hi = mid
            yield (lo + hi) / 2, 1 if b > 0 else -1
        elif right == 1 and b == 0 and a != 0 and radius.d1 != 0:
            yield 1., 1 if radius.d1 > 0 else -1


def _energy(r, p, l2):
    value = sqrt(2 + p*p + l2/(r*r))
    if not isfinite(value):
        raise StepRefused("nonfinite packet energy")
    return value


class FrozenForceStepper:
    """Explicit resolved-D route; positive L² turns without a boundary rule."""

    def __setattr__(self, name, value):
        if getattr(self, "_sealed", False):
            raise AttributeError("stepper binding is immutable")
        super().__setattr__(name, value)

    def __init__(self, grid, geometry, fields, matter, *, active, packets, t0, dt,
                 beta=-0.04, enabled=False):
        if enabled is not True:
            raise StepRefused("force stepping requires explicit opt-in")
        self._slice = grid, geometry, fields, matter
        self.active = tuple(active)
        if (not self.active or any(type(i) is not int for i in self.active) or
                self.active != tuple(range(self.active[0], self.active[-1]+1))):
            raise StepRefused("active cells must be a contiguous interval")
        self.dt, self.t0, self.beta = map(_finite, (dt, t0, beta))
        if self.dt <= 0 or not isfinite(self.t0 + self.dt) or self.t0 + self.dt <= self.t0:
            raise StepRefused("invalid timestep")
        self.dr, self._frozen = self._background()
        self.faces = tuple((i, self.dr*i) for i in self.active[1:])
        self.initial = tuple(sorted((self._packet(s, seed=True) for s in packets),
                                    key=lambda s: s.id))
        self.roster = tuple((s.id, s.weight, s.l2, s.species) for s in self.initial)
        if not self.roster or len({s.id for s in self.initial}) != len(self.initial):
            raise StepRefused("empty or duplicate packet roster")
        pins = _source_pins()
        pins[Path(__file__).name] = sha256(Path(__file__).read_bytes()).hexdigest()
        self.identity = sha256(_canonical(dict(
            version=1, mode="flat-interior-force", sources=pins, numpy=np.__version__,
            background=self._frozen, active=self.active, faces=self.faces,
            initial=[asdict(s) for s in self.initial], t0=self.t0.hex(),
            dt=self.dt.hex(), beta=self.beta.hex(),
        ))).hexdigest()
        self._sealed = True

    def _background(self):
        grid, geometry, fields, matter = self._slice
        r = np.asarray(grid.centers, dtype=np.float64)
        if (r.ndim != 1 or r.size < 4 or not 1 <= self.active[0] or
                self.active[-1] >= r.size-1):
            raise StepRefused("requires two permanent guards")
        dr = 2*float(r[0])
        if not isfinite(dr) or dr <= 0 or not np.array_equal(r, dr*(np.arange(r.size)+0.5)):
            raise StepRefused("requires a uniform off-centre radial grid")
        arrays = [r]
        for obj, names, ones in (
            (geometry, METRIC, ("a", "b", "X", "alpha")),
            (fields, FIELDS, ()),
        ):
            for name in names:
                arr = _array(getattr(obj, name), r.size)
                if not np.all(arr == (1. if name in ones else 0.)):
                    raise StepRefused("requires flat frozen geometry and zero fields")
                arrays.append(arr)
        presence = []
        for name in ("dark_matter", "baryons", "radiation", "charged_dust"):
            fluid = getattr(matter, name)
            presence.append(fluid is not None)
            if fluid is None:
                if name == "dark_matter":
                    raise StepRefused("requires explicit empty legacy dark matter")
                continue
            for column in ("rest", "energy_t", "momentum_r"):
                arr = _array(getattr(fluid, column), r.size)
                if not np.all(arr == 0.):
                    raise StepRefused("legacy matter is outside scope")
                arrays.append(arr)
        payload = [a.astype("<f8", copy=False).tobytes().hex() for a in arrays]
        return dr, sha256(_canonical((presence, payload))).hexdigest()

    def _unchanged(self):
        if self._background() != (self.dr, self._frozen):
            raise StepRefused("frozen background changed")

    def _guard(self, r):
        if not self.dr*self.active[0] < r < self.dr*(1+self.active[-1]):
            raise StepRefused("packet path hits inactive guard")

    def _packet(self, s, *, seed=False):
        if (type(s) is not Packet or type(s.id) is not str or not s.id or
                type(s.owner) is not int or s.owner not in self.active or s.species != "d"):
            raise StepRefused("invalid packet owner or species")
        r,p,w,l2 = map(_finite, (s.r,s.p,s.weight,s.l2))
        self._guard(r)
        if w <= 0 or l2 < 0:
            raise StepRefused("invalid packet weight or angular label")
        right = self.active[0] + bisect_right([f for _, f in self.faces], r)
        at_face = any(f == r for _,f in self.faces)
        if at_face and p == 0:
            if seed or s.owner not in (right-1,right):
                raise StepRefused("ambiguous owner at face")
        elif s.owner != (right-1 if at_face and p < 0 else right):
            raise StepRefused("packet radius and sequential owner disagree")
        _energy(r,p,l2)
        return replace(s,r=r,p=p,weight=w,l2=l2)

    def initialize(self):
        self._unchanged()
        return Snapshot(self.identity,0,self.t0,self.initial,())

    def _rhs(self,s,r,p,owner):
        self._guard(r)
        eps = _energy(r,p,s.l2)
        stream = Stream(owner,s.id,"d",s.weight,p,s.l2)
        force = radial_force(stream,G=1.,H=r*r,alpha=1.,u=1.,beta=self.beta,
                             dr_alpha=0.,dr_shift=0.,dr_G=0.,dr_H=2*r,dr_phi=0.)
        return p/eps,force.total

    def _trial_packet(self,s,t,t1):
        h = self.dt
        r,p,owner = s.r,s.p,s.owner
        vr,fr = self._rhs(s,r,p,owner)
        vm,fm = self._rhs(s,r+h*vr/2,p+h*fr/2,owner)
        end_r,end_p = r+h*vm,p+h*fm
        ve,fe = self._rhs(s,end_r,end_p,owner)
        rr = _Cubic(r,end_r,h*vr,h*ve)
        pp = _Cubic(p,end_p,h*fr,h*fe)
        for x in rr.extrema():
            self._guard(rr(x))
        events = sorted((x,i,face,direction)
                        for i,face in self.faces for x,direction in _crossings(rr,face))
        transfers, impulses = [], []
        left = 0.

        def event_time(x):
            return t1 if x == 1 else t + h*x

        def integrate(right):
            if right <= left:
                return
            mid = (left+right)/2
            fa,fb,fc = (self._rhs(s,rr(x),pp(x),owner)[1] for x in (left,mid,right))
            impulses.append(Impulse(s.id,owner,event_time(left),event_time(right),
                                    s.weight*h*(right-left)*fsum((fa,4*fb,fc))/6))

        for ordinal,(x,i,face,direction) in enumerate(events):
            pr = pp(x)
            donor,receiver = (i-1,i) if direction == 1 else (i,i-1)
            if owner != donor or direction*pr <= 0 or x <= left:
                raise StepRefused("unresolved crossing or wrong donor")
            integrate(x)
            vals = (s.weight,s.weight*sqrt(2),s.weight*_energy(face,pr,s.l2),
                    s.weight*pr,s.weight*s.l2)
            transfers.append(Transfer(i,s.id,ordinal,event_time(x),donor,receiver,vals))
            owner,left = receiver,x
        integrate(1.)
        return self._packet(replace(s,r=end_r,p=end_p,owner=owner)),transfers,impulses

    def _header(self,state):
        if (type(state) is not Snapshot or state.identity != self.identity or
                type(state.index) is not int or state.index < 0 or
                type(state.ledger) is not tuple or len(state.ledger) != state.index or
                type(state.packets) is not tuple or
                type(state.t) is not float or
                state.t != self.t0 + state.index*self.dt or not isfinite(state.t)):
            raise StepRefused("checkpoint identity, time or index differs")
        for packet in state.packets:
            self._packet(packet)
        if tuple((p.id,p.weight,p.l2,p.species) for p in state.packets) != self.roster:
            raise StepRefused("packet roster differs")

    def _stage_check(self, stage, owners, t, t1):
        if (type(stage) is not Stage or type(stage.transfers) is not tuple or
                type(stage.impulses) is not tuple):
            raise StepRefused("invalid stage")
        expected = dict(owners)
        roster = {ident:(weight,l2) for ident,weight,l2,_ in self.roster}
        ordinal = dict.fromkeys(expected,0)
        i_by_face = dict(self.faces)
        previous_key = None
        timelines = {name: [] for name in roster}
        for leg in stage.transfers:
            if type(leg) is not Transfer:
                raise StepRefused("invalid transfer")
            key = leg.t,leg.packet,leg.ordinal
            if (leg.packet not in roster or
                    any(type(v) is not int for v in (leg.face,leg.ordinal,leg.donor,leg.receiver)) or
                    type(leg.t) is not float or type(leg.credit) is not tuple or
                    leg.ordinal != ordinal[leg.packet] or
                    leg.face not in i_by_face or expected[leg.packet] != leg.donor or
                    {leg.donor,leg.receiver} != {leg.face-1,leg.face} or
                    not t < leg.t <= t1 or
                    (previous_key is not None and key <= previous_key) or len(leg.credit) != 5):
                raise StepRefused("duplicate, unordered or invalid transfer")
            n,m,e,p,l = map(_finite,leg.credit)
            w,l2 = roster[leg.packet]
            if (n != w or m != w*sqrt(2) or l != w*l2 or
                    p*(leg.receiver-leg.donor) <= 0 or e <= 0):
                raise StepRefused("transfer stock differs")
            shell = w*_energy(i_by_face[leg.face],p/w,l2)
            if not isfinite(shell) or abs(e-shell) > 16*ulp(shell):
                raise StepRefused("transfer event is off its mass shell")
            expected[leg.packet] = leg.receiver
            ordinal[leg.packet] += 1
            previous_key = key
            timelines[leg.packet].append((leg.t,leg.receiver))
        panels = {name: [] for name in roster}
        for segment in stage.impulses:
            if (type(segment) is not Impulse or segment.packet not in roster or
                    type(segment.owner) is not int or segment.owner not in self.active or
                    type(segment.start) is not float or type(segment.stop) is not float or
                    not t <= segment.start < segment.stop <= t1 or
                    _finite(segment.value) < 0):
                raise StepRefused("invalid force segment")
            panels[segment.packet].append((segment.owner,segment.start,segment.stop))
        for name, crossings in timelines.items():
            want = []
            start, cell = t, owners[name]
            for stop, receiver in (*crossings,(t1,None)):
                if start < stop:
                    want.append((cell,start,stop))
                start,cell = stop,receiver
            if want != panels[name]:
                raise StepRefused("force panels do not match owner timeline")
        return expected

    def _history(self,state):
        self._header(state)
        owners = {p.id:p.owner for p in self.initial}
        for j,stage in enumerate(state.ledger):
            owners = self._stage_check(stage,owners,self.t0+j*self.dt,
                                       self.t0+(j+1)*self.dt)
        if owners != {p.id:p.owner for p in state.packets}:
            raise StepRefused("checkpoint owner history differs")
        if state.index == 0 and state.packets != self.initial:
            raise StepRefused("initial checkpoint differs")

    def step(self,state,*,veto=None):
        self._unchanged()
        self._history(state)
        t1 = self.t0 + (state.index+1)*self.dt
        if not isfinite(t1) or t1 <= state.t:
            raise StepRefused("step time no longer representable")
        packets,legs,force = [],[],[]
        for s in state.packets:
            end,transfer,impulse = self._trial_packet(s,state.t,t1)
            packets.append(end)
            legs.extend(transfer)
            force.extend(impulse)
        new = Stage(tuple(sorted(legs,key=lambda x:(x.t,x.packet,x.ordinal))),tuple(force))
        owners = self._stage_check(new,{p.id:p.owner for p in state.packets},state.t,t1)
        if owners != {p.id:p.owner for p in packets}:
            raise StepRefused("staged owner differs")
        trial = Snapshot(self.identity,state.index+1,t1,tuple(packets),state.ledger+(new,))
        if veto is not None and veto(trial) is not None:
            raise StepRefused("late veto")
        self._unchanged()
        return trial

    def encode(self,state):
        self._unchanged()
        self._history(state)
        data = asdict(state)
        return _canonical(dict(data=data,sha256=sha256(_canonical(data)).hexdigest()))

    def resume(self,raw,*,expected_step):
        self._unchanged()
        try:
            env = json.loads(raw)
            data = env["data"]
            if (type(expected_step) is not int or data["index"] != expected_step or
                    env["sha256"] != sha256(_canonical(data)).hexdigest()):
                raise StepRefused("checkpoint digest or requested index differs")
            steps = tuple(Stage(tuple(Transfer(**{**row,"credit":tuple(row["credit"])})
                                      for row in st["transfers"]),
                                tuple(Impulse(**row) for row in st["impulses"]))
                          for st in data["ledger"])
            state = Snapshot(data["identity"],data["index"],data["t"],
                             tuple(Packet(**p) for p in data["packets"]),steps)
            if self.encode(state) != raw:
                raise StepRefused("checkpoint is not canonical")
        except (AttributeError,KeyError,ValueError,TypeError,OverflowError,IndexError) as exc:
            raise StepRefused("invalid force checkpoint") from exc
        return state
