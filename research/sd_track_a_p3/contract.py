"""Research-only active checkpoint and guarded background step; no engine registration."""

from dataclasses import dataclass, replace
from hashlib import sha256
import json
from math import exp, isfinite
from pathlib import Path
import re

from research.sd_track_a.model import Cohort, Held, State
from research.sd_track_a_join1 import table

SCHEMA = "sd-track-a-p3/1"
MODE = "resolved-transitions-off"
_DIGEST = re.compile(r"[0-9a-f]{64}")


class ContractError(ValueError):
    """Invalid active record, configuration, or trial inputs."""


class CoverageStop(ContractError):
    def __init__(self, stage, accepted, J, u, reason):
        super().__init__(f"unsupported held lookup at {stage}: J={J!r}, u={u!r}: {reason}")
        self.stage, self.accepted, self.J, self.u, self.reason = stage, accepted, J, u, reason


def _need(ok, label):
    if not ok:
        raise ContractError(label)


def _number(x):
    _need(type(x) in (float,int), "not a real number")
    try:
        _need(isfinite(x), "nonfinite number")
    except OverflowError as e:
        raise ContractError("out-of-range number") from e
    return float(x)


def _digest(x):
    _need(isinstance(x,str) and _DIGEST.fullmatch(x), "invalid model digest")
    return x


def family_identity():
    # Bind the actual research evaluator as well as the pinned legacy evaluator
    # and all data. This is a code/data identity, not a clock selection.
    table._inputs()
    files=[(Path(table.__file__).name, sha256(Path(table.__file__).read_bytes()).hexdigest())]
    files.extend((p.name,sha256(table._verified_bytes(p,digest)).hexdigest())
                 for p,digest in table.PINS.items())
    return sha256(json.dumps(sorted(files),separators=(",",":")).encode()).hexdigest()


def _keys(obj,*keys):
    _need(type(obj) is dict and set(obj)==set(keys), "wrong record fields")
    return obj


def _unique_pairs(pairs):
    result={}
    for k,v in pairs:
        _need(k not in result,"duplicate record key")
        result[k]=v
    return result


@dataclass(frozen=True)
class Checkpoint:
    time: float
    completed_steps: int
    state: State


@dataclass(frozen=True)
class Context:
    # Supplied by caller from the actual cosmology configuration.
    params_sha256: str
    beta_D: float

    def binding(self):
        return dict(schema=SCHEMA,mode=MODE,params_sha256=_digest(self.params_sha256),
                    beta_D=_number(self.beta_D),family_sha256=family_identity())


def _cohorts(values,cold):
    _need(type(values) is tuple,"cohort sequence must be immutable")
    out=[]
    for c in values:
        _need(type(c) is Cohort,"invalid cohort")
        w,q=_number(c.weight),_number(c.q)
        _need(w>=0 and q>=0 and (not cold or q==0),"unsupported cohort")
        out.append([w,q])
    return out


def _state(s):
    _need(type(s) is State and type(s.background) is tuple and len(s.background)==7,
          "invalid resolved state")
    b=[_number(x) for x in s.background]
    _need(b[0]>0 and min(b[4:])>=0,"invalid background")
    held=None
    if s.held is not None:
        _need(type(s.held) is Held,"invalid held bin")
        j,w=_number(s.held.J),_number(s.held.weight)
        _need(j>0 and w>0,"invalid held action or weight")
        held=dict(J=j,weight=w)
    return dict(background=b,held=held,free_s=_cohorts(s.free_s,True),
                cold_d=_cohorts(s.cold_d,True),hot_d=_cohorts(s.hot_d,False))


def _u(ctx, state):
    try:
        return _number(exp(-2*_number(ctx.beta_D)*state.background[2]))
    except OverflowError as e:
        raise ContractError("medium coordinate overflow") from e


def _eligible(ctx, state, accepted, stage):
    _state(state)
    if state.held is None:
        return None
    u=_u(ctx,state)
    j=state.held.J
    try:
        return table.family(j,u)
    except ValueError as e:
        # The pinned research lookup has these precise domain refusals.
        # Do not disguise a corrupt pin or other evaluator error as coverage.
        if str(e) not in {"u outside table","action outside common branch",
                          "outside JOIN1 local cell (J,u)"}:
            raise
        raise CoverageStop(stage,accepted,j,u,str(e)) from e


def _clock(c):
    _need(type(c) is Checkpoint and type(c.completed_steps) is int and c.completed_steps>=0,
          "invalid checkpoint progress")
    t=_number(c.time)
    _need(t>=0,"negative checkpoint time")
    return t


def encode(ctx,c):
    """Canonical active-format payload. No legacy-family fallback."""
    t=_clock(c)
    binding=ctx.binding()
    _eligible(ctx,c.state,None,"checkpoint")
    return json.dumps(dict(binding=binding,time=t,completed_steps=c.completed_steps,
                           state=_state(c.state)),sort_keys=True,
                      separators=(",",":"),allow_nan=False).encode()+b"\n"


def decode(ctx,raw):
    d=_keys(json.loads(raw,object_pairs_hook=_unique_pairs),"binding","time","completed_steps","state")
    _need(d["binding"]==ctx.binding(),"active mode, family, or parameters mismatch")
    s=_keys(d["state"],"background","held","free_s","cold_d","hot_d")
    if s["held"] is not None:
        h=_keys(s["held"],"J","weight")
        held=Held(weight=_number(h["weight"]),J=_number(h["J"]))
    else:
        held=None

    def cohort(k):
        vals=s[k]
        _need(type(vals) is list and all(type(v) is list and len(v)==2 for v in vals),
              "invalid encoded cohort")
        return tuple(Cohort(*map(_number,v)) for v in vals)

    _need(type(s["background"]) is list,"invalid encoded background")
    c=Checkpoint(_number(d["time"]),d["completed_steps"],
                 State(tuple(map(_number,s["background"])),held,
                       cohort("free_s"),cohort("cold_d"),cohort("hot_d")))
    _clock(c)
    _eligible(ctx,c.state,None,"restore")
    return c


def advance(ctx, accepted, dt, rhs):
    """Guard an explicit midpoint background step, retaining identical populations.

    rhs(state, held_family_or_none) supplies seven background derivatives.
    The published contract supplies no X2 clock, birth, release, or other transition.
    A callback must be pure. No velocity or time-step inference is supplied here.
    """
    time=_clock(accepted)
    h=_number(dt)
    _need(h!=0 and _number(time+h)>=0 and time+h!=time,"invalid accepted step size")
    ctx.binding()

    def slopes(state, stage):
        family=_eligible(ctx,state,accepted,stage)
        values=tuple(_number(v) for v in rhs(state,family))
        _need(len(values)==7,"wrong background RHS width")
        return values

    def trial(k,inc):
        return replace(accepted.state,background=tuple(
            _number(x+inc*v) for x,v in zip(accepted.state.background,k,strict=True)))

    mid=trial(slopes(accepted.state,"start"),h/2)
    end=trial(slopes(mid,"midpoint"),h)
    _eligible(ctx,end,accepted,"endpoint")
    return Checkpoint(time+h,accepted.completed_steps+1,end)


def stop_receipt(ctx, stop):
    """Structured coverage failure; no synthetic accepted checkpoint at startup."""
    _need(type(stop) is CoverageStop,"not a coverage stop")
    return dict(kind="held_table_coverage",stage=stop.stage,J=stop.J,u=stop.u,
                reason=stop.reason,binding=ctx.binding(),
                last_accepted=(json.loads(encode(ctx,stop.accepted))
                               if stop.accepted is not None else None))
