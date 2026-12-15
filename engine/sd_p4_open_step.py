"""Opt-in outflow of flat radial D. One exterior record, no exterior trajectory."""
from dataclasses import asdict, dataclass
from fractions import Fraction
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from .lattice_wall import is_lattice_wall
from .sd_p4_centre_step import CentreMap, FrozenCentreStepper, RadialPacket
from .sd_p4_force_step import Transfer
from .sd_p4_step import StepRefused, _canonical


@dataclass(frozen=True)
class ExteriorExit:
    packet: str
    ordinal: int
    t: float
    exact_t: tuple
    donor: int
    receiver: str
    radius: float
    side: int
    credit: tuple  # number, rest mass, energy, positive outward radial momentum, angular label

    @property
    def debit(self):
        return tuple(-value for value in self.credit)


@dataclass(frozen=True)
class OpenSnapshot:
    identity: str
    index: int
    t: float
    packets: tuple
    exterior: tuple
    ledger: tuple


class FrozenOpenStepper(FrozenCentreStepper):
    """Standalone explicit outflow; the first guard starts at the bound edge.

    The frozen centre helpers bind the slice, model, chart and initial roster.
    This route has its own checkpoint identity, event staging and validation.
    No legacy ghost is a receiver, and the existing centre route is unchanged.
    """

    def __init__(self,grid,geometry,fields,matter,*,active,packets,dt,t0=0.,enabled=False):
        super().__init__(grid,geometry,fields,matter,active=active,packets=packets,
                         dt=dt,t0=t0,enabled=enabled)
        wire=dict(mode="flat-radial-open-edge",version=1,centre=self.identity,
                  boundary=self.outer.hex(),
                  source=sha256(Path(__file__).read_bytes()).hexdigest())
        object.__setattr__(self,"identity",sha256(_canonical(wire)).hexdigest())

    def _background(self):
        if is_lattice_wall(self._slice[0]):
            raise StepRefused("open edge is incompatible with lattice wall")
        return super()._background()

    def _line(self,p):
        vx=Fraction(p.p_x/self._energy(p))
        if vx==0:
            raise StepRefused("open-edge velocity not representable")
        side=1 if vx>0 else -1
        return side, vx

    def _exit_time(self,p):
        side,vx=self._line(p)
        return Fraction(self.t0)+(Fraction(side*self.outer)-Fraction(p.x))/vx

    def initialize(self):
        self._unchanged()
        return OpenSnapshot(self.identity,0,self.t0,self.initial,(),())

    def _stage(self,index):
        left,right=self._time(index-1),self._time(index)
        if right<=left:
            raise StepRefused("open-edge partition no longer representable")
        lo,hi=map(Fraction,(left,right))
        events=[]
        end=[]
        for p in self.initial:
            outgoing,vx=self._line(p)
            exit_time=self._exit_time(p)
            if exit_time<=lo:
                continue  # no position, force or other update after exit
            start=self._position(p,left)
            owner,side=start.owner,start.side
            root=lambda x: Fraction(self.t0)+(Fraction(x)-Fraction(p.x))/vx
            # The discriminator separates the chart map, interior face and sink.
            # Only candidate times up through the outward edge are considered.
            chart=[(root(0),"chart",0,0)]
            interior=[(root(k*r),"face",i,k) for i,r in enumerate(self.faces,1) for k in (-1,1)]
            candidates=chart+interior+[(exit_time,"exit",len(self.active),outgoing)]
            hits=sorted(row for row in candidates if lo<row[0]<=min(hi,exit_time))
            eps=self._energy(p)
            for ordinal,(when,kind,face,face_side) in enumerate(hits):
                time=float(when)
                if not left<time<=right or (time==right and when!=hi):
                    raise StepRefused("open-edge event time not representable in its step")
                if kind=="chart":
                    if owner!=0 or side==outgoing:
                        raise StepRefused("wrong or repeated open-edge chart event")
                    row=CentreMap(p.id,ordinal,time,0,side,outgoing,2*p.weight*abs(p.p_x))
                    side=outgoing
                elif kind=="exit":
                    pr=side*p.p_x
                    if owner!=self.active[-1] or side!=outgoing or pr<=0:
                        raise StepRefused("not a true outward edge crossing")
                    row=ExteriorExit(p.id,ordinal,time,(when.numerator,when.denominator),
                                     owner,"EXTERNAL",self.outer,side,
                                     (p.weight,p.weight*sqrt(2.),p.weight*eps,p.weight*pr,0.))
                else:
                    pr=side*p.p_x
                    donor,receiver=(face-1,face) if pr>0 else (face,face-1)
                    if side!=face_side or owner!=donor:
                        raise StepRefused("open-edge interior face owner differs")
                    row=Transfer(face,p.id,ordinal,time,donor,receiver,
                                 (p.weight,p.weight*sqrt(2.),p.weight*eps,p.weight*pr,0.))
                    owner=receiver
                events.append((when,row))
            if exit_time>hi:
                finish=self._position(p,right)
                if (owner,side)!=(finish.owner,finish.side):
                    raise StepRefused("open-edge interior endpoint owner differs")
                end.append(finish)
        events.sort(key=lambda pair:(pair[0],pair[1].packet,pair[1].ordinal))
        stage=tuple(row for _,row in events)
        return tuple(end),stage

    @staticmethod
    def _same_rows(actual,expected):
        return (type(actual) is tuple and len(actual)==len(expected)
                and all(type(a) is type(b) and _canonical(asdict(a))==_canonical(asdict(b))
                        for a,b in zip(actual,expected)))

    def _validate(self,state):
        if (type(state) is not OpenSnapshot or state.identity!=self.identity
                or type(state.t) is not float or state.t!=self._time(state.index)
                or type(state.ledger) is not tuple or len(state.ledger)!=state.index):
            raise StepRefused("open-edge checkpoint identity/time differs")
        expected=self.initial
        archived=[]
        for index,record in enumerate(state.ledger,1):
            expected,stage=self._stage(index)
            if not self._same_rows(record,stage):
                raise StepRefused("open-edge event history differs")
            archived.extend(row for row in stage if type(row) is ExteriorExit)
        if not self._same_rows(state.packets,expected):
            raise StepRefused("open-edge active roster differs")
        if not self._same_rows(state.exterior,tuple(archived)):
            raise StepRefused("open-edge exterior history differs")

    def step(self,state,*,veto=None):
        self._unchanged()
        self._validate(state)
        index=state.index+1
        end,stage=self._stage(index)
        departures=tuple(row for row in stage if type(row) is ExteriorExit)
        next_state=OpenSnapshot(self.identity,index,self._time(index),end,
                                state.exterior+departures,state.ledger+(stage,))
        if veto is not None and veto(next_state) is not None:
            raise StepRefused("late open-edge veto")
        self._unchanged()
        return next_state

    def encode(self,state):
        self._unchanged()
        self._validate(state)
        data=asdict(state)
        return _canonical(dict(data=data,sha256=sha256(_canonical(data)).hexdigest()))

    @staticmethod
    def _exterior(row):
        return ExteriorExit(**{**row,"credit":tuple(row["credit"]),"exact_t":tuple(row["exact_t"])})

    @classmethod
    def _event(cls,row):
        if "exact_t" in row:
            return cls._exterior(row)
        if "face" in row:
            return Transfer(**{**row,"credit":tuple(row["credit"])})
        return CentreMap(**row)

    def resume(self,raw,*,expected_step):
        self._unchanged()
        try:
            env=json.loads(raw)
            data=env["data"]
            if (type(expected_step) is not int or data["index"]!=expected_step
                    or env["sha256"]!=sha256(_canonical(data)).hexdigest()):
                raise StepRefused("open-edge checkpoint digest or requested step differs")
            state=OpenSnapshot(data["identity"],data["index"],data["t"],
                               tuple(RadialPacket(**p) for p in data["packets"]),
                               tuple(self._exterior(r) for r in data["exterior"]),
                               tuple(tuple(self._event(r) for r in stage) for stage in data["ledger"]))
            if self.encode(state)!=raw:
                raise StepRefused("open-edge checkpoint is not canonical")
        except (AttributeError,KeyError,TypeError,ValueError,OverflowError) as exc:
            raise StepRefused("invalid open-edge checkpoint") from exc
        return state
