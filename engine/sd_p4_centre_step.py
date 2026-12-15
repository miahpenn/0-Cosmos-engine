"""Explicit flat radial D centre chart. No registration or outer boundary law.

Cartesian signed x and p_x evolve affinely on a frozen flat slice. Projection
to r=abs(x) changes the radial momentum chart at x=0, not material momentum.
All events are staged together, with (left, right] ownership. Nothing passes
through a spherical face at the origin. The caller owns the accepted snapshot.
"""
from bisect import bisect_right
from dataclasses import asdict, dataclass, replace
from fractions import Fraction
from hashlib import sha256
import json
from math import hypot, isfinite, sqrt
from pathlib import Path

import numpy as np

from .sd_p4_force_step import Transfer
from .sd_p4_step import FIELDS, METRIC, StepRefused, _array, _canonical, _finite, _source_pins


@dataclass(frozen=True)
class RadialPacket:
    id: str
    owner: int
    x: float
    p_x: float
    weight: float
    side: int
    l2: float = 0.
    species: str = "d"

    @property
    def r(self):
        return abs(self.x)

    @property
    def p_r(self):
        return self.side*self.p_x


@dataclass(frozen=True)
class CentreMap:
    packet: str
    ordinal: int
    t: float
    owner: int
    pre_side: int
    post_side: int
    chart_delta_p: float


@dataclass(frozen=True)
class CentreSnapshot:
    identity: str
    index: int
    t: float
    packets: tuple
    ledger: tuple


class FrozenCentreStepper:
    """Explicit affine chart for radial D only, refusing the outer guard."""

    def __setattr__(self,name,value):
        if getattr(self,"_sealed",False):
            raise AttributeError("centre binding is immutable")
        super().__setattr__(name,value)

    def __init__(self,grid,geometry,fields,matter,*,active,packets,dt,t0=0.,enabled=False):
        if enabled is not True:
            raise StepRefused("centre stepping requires explicit opt-in")
        self._slice = grid,geometry,fields,matter
        self.active = tuple(active)
        if (not self.active or any(type(i) is not int for i in self.active)
                or self.active != tuple(range(len(self.active)))):
            raise StepRefused("centre active cells must start at zero and be contiguous")
        self.dt,self.t0 = map(_finite,(dt,t0))
        if self.dt <= 0 or not isfinite(self.t0+self.dt) or self.t0+self.dt <= self.t0:
            raise StepRefused("invalid centre timestep")
        self.dr,self._frozen = self._background()
        self.outer = len(self.active)*self.dr
        self.faces = tuple(i*self.dr for i in self.active[1:])
        if not isfinite(self.outer):
            raise StepRefused("outer guard is not finite")
        self.initial = tuple(sorted((self._seed(p) for p in packets),key=lambda p:p.id))
        if not self.initial or len({p.id for p in self.initial}) != len(self.initial):
            raise StepRefused("empty or duplicate centre roster")
        pins = _source_pins()
        root = Path(__file__).resolve().parent
        for name in (Path(__file__).name,"sd_p4_force_step.py"):
            pins[name] = sha256((root/name).read_bytes()).hexdigest()
        self.identity = sha256(_canonical(dict(
            version=1, mode="flat-signed-radial-centre", sources=pins, numpy=np.__version__,
            background=self._frozen, active=self.active, faces=self.faces,
            dt=self.dt.hex(),t0=self.t0.hex(),initial=[asdict(p) for p in self.initial],
        ))).hexdigest()
        self._sealed = True

    def _background(self):
        grid,geometry,fields,matter = self._slice
        r = np.asarray(grid.centers,dtype=np.float64)
        if r.ndim != 1 or r.size <= len(self.active):
            raise StepRefused("requires a permanent outer guard")
        dr = 2*float(r[0])
        if not isfinite(dr) or dr <= 0 or not np.array_equal(r,dr*(np.arange(r.size)+.5)):
            raise StepRefused("requires uniform half-cell radii")
        arrays = [r]
        for obj,names,ones in ((geometry,METRIC,("a","b","X","alpha")),(fields,FIELDS,())):
            for key in names:
                a = _array(getattr(obj,key),r.size)
                if not np.all(a == (1. if key in ones else 0.)):
                    raise StepRefused("requires flat frozen geometry and zero fields")
                arrays.append(a)
        presence = []
        for key in ("dark_matter","baryons","radiation","charged_dust"):
            fluid = getattr(matter,key)
            presence.append(fluid is not None)
            if fluid is None:
                if key == "dark_matter":
                    raise StepRefused("requires explicit empty legacy dark matter")
                continue
            for field in ("rest","energy_t","momentum_r"):
                a = _array(getattr(fluid,field),r.size)
                if not np.all(a == 0.):
                    raise StepRefused("legacy matter is outside centre scope")
                arrays.append(a)
        wire = [a.astype("<f8",copy=False).tobytes().hex() for a in arrays]
        return dr,sha256(_canonical((presence,wire))).hexdigest()

    def _unchanged(self):
        if self._background() != (self.dr,self._frozen):
            raise StepRefused("frozen centre slice changed")

    @staticmethod
    def _energy(p):
        return hypot(sqrt(2.),p.p_x)

    def _guard(self,x):
        if not isfinite(x) or not abs(x)<self.outer:
            raise StepRefused("centre path reaches outer guard")

    def _owner(self,r,pr):
        cell = bisect_right(self.faces,r)
        if pr < 0 and cell and r == self.faces[cell-1]:
            cell -= 1
        return cell

    def _seed(self,p):
        if (type(p) is not RadialPacket or type(p.id) is not str or not p.id
                or type(p.owner) is not int or type(p.side) is not int
                or p.species != "d" or _finite(p.l2) != 0):
            raise StepRefused("centre chart requires radial resolved D (L²=0)")
        x,px,w = map(_finite,(p.x,p.p_x,p.weight))
        self._guard(x)
        if x == 0 or px == 0 or w <= 0:
            raise StepRefused("centre seed requires nonzero x, motion and positive weight")
        side = 1 if x>0 else -1
        p = replace(p,x=x,p_x=px,weight=w,l2=0.)
        if p.side != side or p.owner != self._owner(abs(x),side*px):
            raise StepRefused("centre seed side or owner differs")
        if not all(map(isfinite,(w*sqrt(2.),w*self._energy(p),2*w*abs(px)))):
            raise StepRefused("nonfinite centre ledger stock")
        return p

    def _time(self,index):
        if type(index) is not int or index<0:
            raise StepRefused("invalid centre step index")
        t=self.t0 + index*self.dt
        if not isfinite(t):
            raise StepRefused("nonfinite centre time")
        return t

    def _exact_x(self,p,t):
        # The same binary velocity is used for affine motion and event solve.
        # Exact rational comparisons prevent near-face roots being snapped onto
        # an endpoint. Only the published coordinates and times are rounded.
        return Fraction(p.x)+Fraction(p.p_x/self._energy(p))*(Fraction(t)-Fraction(self.t0))

    def _position(self,p,t):
        x=self._exact_x(p,t)
        if abs(x)>=Fraction(self.outer):
            raise StepRefused("centre path reaches outer guard")
        side=(1 if x>0 else -1) if x else (1 if p.p_x>0 else -1)
        r=abs(x)
        faces=tuple(map(Fraction,self.faces))
        owner=bisect_right(faces,r)
        if side*p.p_x<0 and owner and r==faces[owner-1]:
            owner-=1
        rendered=float(x)
        rounded_to_face=any(abs(rendered)==f for f in self.faces) and r not in faces
        if (rendered==0 and x!=0) or rounded_to_face:
            raise StepRefused("centre endpoint ownership not representable")
        self._guard(rendered)
        return replace(p,x=rendered,side=side,owner=owner)

    def _stage(self,index):
        left,right=self._time(index-1),self._time(index)
        if right<=left:
            raise StepRefused("centre partition no longer representable")
        rows=[]
        end=[]
        for p in self.initial:
            start=self._position(p,left)
            finish=self._position(p,right)
            vx=Fraction(p.p_x/self._energy(p))
            if vx==0:
                raise StepRefused("centre velocity not representable")
            root=lambda position: Fraction(self.t0)+(Fraction(position)-Fraction(p.x))/vx
            candidates=[(root(0),0,0)]
            candidates += [(root(side*r),i,side) for i,r in enumerate(self.faces,start=1)
                           for side in (-1,1)]
            hits=sorted((when,face,side) for when,face,side in candidates
                        if Fraction(left)<when<=Fraction(right))
            owner,side=start.owner,start.side
            for ordinal,(when,face,face_side) in enumerate(hits):
                t=float(when)
                if not (left<t<=right) or (t==right and when!=Fraction(right)):
                    raise StepRefused("centre event time not representable in its step")
                if face==0:
                    next_side=1 if p.p_x>0 else -1
                    if owner!=0 or side==next_side:
                        raise StepRefused("centre map not in cell zero or duplicate")
                    rows.append((when,CentreMap(p.id,ordinal,t,0,side,next_side,
                                                2*p.weight*abs(p.p_x))))
                    side=next_side
                else:
                    pr=face_side*p.p_x
                    donor,receiver=(face-1,face) if pr>0 else (face,face-1)
                    if owner!=donor or face_side!=side:
                        raise StepRefused("centre route face donor differs")
                    rows.append((when,Transfer(face,p.id,ordinal,t,donor,receiver,
                                               (p.weight,p.weight*sqrt(2.),
                                                p.weight*self._energy(p),p.weight*pr,0.))))
                    owner=receiver
            if (owner,side)!=(finish.owner,finish.side):
                raise StepRefused("centre stage endpoint ownership differs")
            end.append(finish)
        rows.sort(key=lambda pair:(pair[0],pair[1].packet,pair[1].ordinal))
        return tuple(end),tuple(event for _,event in rows)

    def initialize(self):
        self._unchanged()
        return CentreSnapshot(self.identity,0,self.t0,self.initial,())

    def _validate(self,state):
        if (type(state) is not CentreSnapshot or state.identity!=self.identity
                or type(state.t) is not float or state.t!=self._time(state.index)
                or type(state.ledger) is not tuple
                or len(state.ledger)!=state.index):
            raise StepRefused("centre checkpoint identity/time differs")
        expected=tuple(self._position(p,state.t) for p in self.initial)
        if (type(state.packets) is not tuple or any(type(p) is not RadialPacket for p in state.packets)
                or _canonical([asdict(p) for p in state.packets])!=_canonical([asdict(p) for p in expected])):
            raise StepRefused("centre state differs from bound affine chart")
        # An accepted snapshot is bound to the whole event history. Reconstruct only
        # affine geometry, never integrate a field or launch external work.
        for index,stage in enumerate(state.ledger,start=1):
            expected=self._stage(index)[1]
            if (type(stage) is not tuple or any(type(e) not in (Transfer,CentreMap) for e in stage)
                    or _canonical([asdict(e) for e in expected])!=_canonical([asdict(e) for e in stage])):
                raise StepRefused("centre ledger history differs")

    def step(self,state,*,veto=None):
        self._unchanged()
        self._validate(state)
        index=state.index+1
        next_packets,events=self._stage(index)
        trial=CentreSnapshot(self.identity,index,self._time(index),next_packets,state.ledger+(events,))
        if veto is not None and veto(trial) is not None:
            raise StepRefused("late centre veto")
        self._unchanged()
        return trial

    def encode(self,state):
        self._unchanged()
        self._validate(state)
        data=asdict(state)
        return _canonical(dict(data=data,sha256=sha256(_canonical(data)).hexdigest()))

    def resume(self,raw,*,expected_step):
        self._unchanged()
        try:
            env=json.loads(raw)
            data=env["data"]
            if (type(expected_step) is not int or data["index"]!=expected_step
                    or env["sha256"]!=sha256(_canonical(data)).hexdigest()):
                raise StepRefused("centre checkpoint digest or requested step differs")
            ledger=tuple(tuple(Transfer(**{**event,"credit":tuple(event["credit"])})
                               if "face" in event else CentreMap(**event)
                               for event in stage) for stage in data["ledger"])
            state=CentreSnapshot(data["identity"],data["index"],data["t"],
                                 tuple(RadialPacket(**p) for p in data["packets"]),ledger)
            if self.encode(state)!=raw:
                raise StepRefused("centre checkpoint is not canonical")
        except (AttributeError,KeyError,TypeError,ValueError,OverflowError) as exc:
            raise StepRefused("invalid centre checkpoint") from exc
        return state
