"""Explicit homogeneous lane caller. No campaign registration or transitions."""

from dataclasses import dataclass, replace
from math import isfinite
from typing import Literal

from scipy.integrate import DOP853
from scipy.optimize import brentq

from . import cosmos
from . import sd_populations as sd


@dataclass(frozen=True)
class Snapshot:
    time: float
    steps: int
    background: tuple
    stage: sd.Stage | None
    checkpoint: bytes | None
    u: float | None


@dataclass(frozen=True)
class Refusal:
    phase: str
    attempted_time: float | None
    stage: str | None
    J: float
    u: float
    bounds: tuple
    bin_index: int | None


@dataclass(frozen=True)
class Result:
    reason: Literal["time", "node", "coverage", "solver_failure"]
    accepted: Snapshot | None
    samples: tuple[Snapshot, ...]
    refusal: Refusal | None = None
    detail: str | None = None


def _refusal(exc, phase, attempted):
    return Refusal(phase,exc.time if exc.time is not None else attempted,
                   exc.stage,exc.J,exc.u,exc.bounds,exc.bin_index)


def _snapshot(adapter, layout, time, steps, y, phase, encode=True):
    bg = tuple(sd._number(v) for v in y)
    if adapter is None:
        if bg[0] <= 0:
            raise sd.PopulationError("scale factor must be positive")
        return Snapshot(time,steps,bg,None,None,None)
    state = replace(layout,background=bg)
    stage = adapter.evaluate(state,stage=phase,time=time)
    raw = adapter.encode(adapter.checkpoint(time,steps,state,stage=phase)) if encode else None
    return Snapshot(time,steps,bg,stage,raw,sd._medium(bg[2],adapter.params.beta_D))


def initial_snapshot(params, y0, *, time=0., adapter=None, held_share=None, J=None, restart=None):
    """Validate/read a start or bound restart without constructing a solver."""
    if adapter is None:
        if any(x is not None for x in (held_share,J,restart)):
            raise sd.PopulationError("legacy lane does not accept active configuration or restart")
        bg = tuple(sd._number(x) for x in y0)
        cosmos.cosmos_rhs(bg,params)  # validate the exact legacy layout.
        return _snapshot(None,None,sd._number(time),0,bg,"initialize"),None
    if type(adapter) is not sd.Adapter or not adapter.enabled or adapter.params != params:
        raise sd.PopulationError("explicit active adapter with matching parameters required")
    if adapter.family_version != "node":
        raise sd.PopulationError("live candidate requires the bounded node family")
    if restart is not None:
        if any(x is not None for x in (y0,held_share,J)):
            raise sd.PopulationError("restart cannot reinitialize populations")
        c = adapter.decode(restart)
        return _snapshot(adapter,c.state,c.time,c.steps,c.state.background,"restore"),c.state
    state = adapter.initialize(y0,held_share=held_share,J=J)
    return _snapshot(adapter,state,sd._number(time),0,state.background,"initialize"),state


def run(params, y0, t_end, solver, *, t0=0., adapter=None, held_share=None, J=None,
        restart=None, sample_a=(), sample_t=(), stop_at_node=None, max_steps=100_000):
    """Integrate one explicit segment with all S/D transitions off.

    A refusal invalidates the current trial, including dense work and station
    readouts. Only the external immutable accepted snapshot may be resumed.
    Use time stations for legacy-reference parity, or scale-factor stations on
    the expanding branch. Stage coordinates in a refusal are diagnostics, not
    a measured release time. This caller never runs by import.
    """
    if type(solver) is not sd.SolverSpec or type(max_steps) is not int or max_steps < 1:
        raise sd.PopulationError("invalid segment solver or step budget")
    if adapter is not None and (type(adapter) is not sd.Adapter or adapter.solver != solver):
        raise sd.PopulationError("segment solver differs from adapter binding")
    if stop_at_node is None:
        stop_at_node = adapter is not None
    if type(stop_at_node) is not bool or (adapter is not None and not stop_at_node):
        raise sd.PopulationError("active segments must stop at the potential node")
    options = solver.options()
    sample_a,sample_t = tuple(sample_a),tuple(sample_t)
    t_end = sd._number(t_end)
    start_time = sd._number(t0)
    phase,attempted = ("restore",None) if restart is not None else ("initialize",start_time)
    accepted = None
    samples = ()
    try:
        accepted,layout = initial_snapshot(params,y0,time=start_time,adapter=adapter,
                                           held_share=held_share,J=J,restart=restart)
        if t_end < accepted.time:
            raise sd.PopulationError("segment end precedes accepted start")
        node = sd._number(cosmos.potential_node(params)) if stop_at_node else None
        if node is not None and accepted.background[2] > node:
            raise sd.PopulationError("start lies beyond the potential node")
        if sample_a and sample_t:
            raise sd.PopulationError("choose one station coordinate")
        axis = 0 if sample_a else None
        want = tuple(map(sd._number,sample_a or sample_t))
        begin = accepted.background[0] if axis == 0 else accepted.time
        if any(b <= a for a,b in zip(want,want[1:])) or (want and want[0] < begin):
            raise sd.PopulationError("stations must increase from the accepted start")
        if axis is None and want and want[-1] > t_end:
            raise sd.PopulationError("time station beyond requested interval")
        if axis == 0 and accepted.background[1] <= 0:
            raise sd.PopulationError("scale-factor stations require expansion")
        if want and want[0] == begin:
            samples = (accepted,)
        if node is not None and accepted.background[2] == node:
            return Result("node",accepted,samples)
        if t_end == accepted.time:
            return Result("time",accepted,samples)

        def rhs(time,values):
            if adapter is None:
                return cosmos.cosmos_rhs(tuple(values),params)
            trial = replace(layout,background=tuple(values))
            return adapter.evaluate(trial,stage=f"{phase}_rhs",time=float(time)).rhs

        phase,attempted = "startup",accepted.time
        if options["first_step"] is not None and options["first_step"] > t_end-accepted.time:
            raise sd.PopulationError("configured first step exceeds segment length")
        obj = DOP853(rhs,accepted.time,accepted.background,t_end,**options)
        for _ in range(max_steps):
            phase,attempted = "step",accepted.time
            error = obj.step()
            if obj.status == "failed":
                return Result("solver_failure",accepted,samples,detail=str(error))
            tried = sd._number(obj.t)
            bg = tuple(sd._number(v) for v in obj.y)
            if tried <= accepted.time or tried > t_end:
                raise sd.PopulationError("solver returned an invalid trial time")
            phase,attempted = "endpoint",tried
            candidate = _snapshot(adapter,layout,tried,accepted.steps+1,bg,phase)
            round_samples = []
            crossed = node is not None and bg[2] >= node
            if axis == 0 and (bg[0] <= accepted.background[0] or bg[1] <= 0):
                raise sd.PopulationError("scale-factor stations crossed a nonexpanding trial")
            latest = bg[0] if axis == 0 else tried
            index = len(samples)
            dense_needed = crossed or (index < len(want) and want[index] <= latest)
            if dense_needed:
                phase,attempted = "dense",tried
                dense = obj.dense_output()
                if crossed:
                    t_node = brentq(lambda t: float(dense(t)[2])-node,accepted.time,tried)
                    phase,attempted = "node_sample",t_node
                    candidate = _snapshot(adapter,layout,t_node,accepted.steps+1,dense(t_node),phase)
                    latest = candidate.background[0] if axis == 0 else t_node
                while index < len(want) and want[index] <= latest:
                    target = want[index]
                    t_report = (brentq(lambda t: float(dense(t)[0])-target,accepted.time,candidate.time)
                                if axis == 0 else target)
                    phase,attempted = "station",t_report
                    round_samples.append(_snapshot(adapter,layout,t_report,accepted.steps+1,
                                                   dense(t_report),phase,encode=False))
                    index += 1
            # Only here is the trial committed: no dense/report error can
            # mutate the state or partly publish stations.
            accepted = candidate
            samples += tuple(round_samples)
            if crossed:
                return Result("node",accepted,samples)
            if obj.status == "finished":
                return Result("time",accepted,samples)
        return Result("solver_failure",accepted,samples,detail="segment step budget exhausted")
    except sd.CoverageStop as exc:
        return Result("coverage",accepted,samples,_refusal(exc,phase,attempted))
