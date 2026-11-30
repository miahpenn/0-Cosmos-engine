"""I3: one opt-in guarded homogeneous V1 step. No run loop or restart."""
import json
from pathlib import Path
import traceback

import numpy as np

from .native_v1_adapter import evaluate_stage, stage_half_tick
from .native_v1_contract import V1AcceptedState


def _advance(x, rate, h):
    # Arithmetic and ordering from the pinned a12_v1_execution_draft advance.
    # In particular the legacy incoming geometry block is copied, not evolved.
    S, raw, sc = x
    G = rate["geometry_rates"]
    Mr = rate["matter_rates"]
    Sr = rate["weak"]["scalar_rates"]
    return (
        {k: v + h * np.asarray(G[k]) if k in G else np.copy(v) for k, v in S.items()},
        {k: tuple(a + h * np.asarray(b) for a, b in zip(v, Mr[k], strict=True))
         for k, v in raw.items()},
        [a + h * np.asarray(b) for a, b in zip(sc, Sr, strict=True)],
    )


def _record_failure(out, phase, exc):
    """Keep the original exception even if evidence storage also fails."""
    try:
        with (out / "failure.json").open("x", encoding="utf-8") as stream:
            json.dump({"status": "failed", "phase": phase,
                       "error": f"{type(exc).__name__}: {exc}"}, stream)
            stream.write("\n")
    except Exception as evidence_error:
        exc.add_note(f"Could not write failure.json: {evidence_error}")


def advance_one(accepted, reference_bytes, output_directory):
    """Return the next accepted state only after writing a valid work ledger.

    Each attempt keeps its I2b record and binding in a fresh stage directory.
    A guard, ledger, or evidence error raises without returning a successor.
    The caller retains the original accepted state; there is no retry or reset.
    """
    if type(accepted) is not V1AcceptedState:
        raise ValueError("I3 requires an accepted start state")
    spec = accepted.spec
    stage_half_tick(spec, accepted.tick, "endpoint_candidate")
    out = Path(output_directory)
    out.mkdir(exist_ok=False)
    x0, z0 = accepted.kernel_input()
    h = spec.dt
    phase = "start"
    try:
        _, r0, _ = evaluate_stage(accepted, "start", reference_bytes, out / phase)
        phase = "midpoint_predictor"
        xm = _advance(x0, r0, h / 2)
        _, rm, zm = evaluate_stage(accepted, phase, reference_bytes, out / phase,
                                   candidate=xm)
        phase = "endpoint_candidate"
        xp = _advance(x0, rm, h)
        _, rp, zp = evaluate_stage(accepted, phase, reference_bytes, out / phase,
                                   candidate=xp, endpoint_incoming_z=2 * zm - z0)

        phase = "work"
        from .native_v1 import guards as G, witness as D
        work = out / "work.json"
        G.write(work, dict(status="attempted", t=accepted.t, h=h))
        try:
            assembly = D.C.Integrated(spec.resolution)
            if ((assembly.n, assembly.R, assembly.Y, assembly.lapse.dim + 2)
                    != (spec.resolution, spec.radius, spec.radius**2, spec.gauge_shape[0])):
                raise ValueError("frozen assembly identity mismatch")
            ledger = G.step_ledger(D, assembly, x0, r0, xm, rm, xp, rp, h)
            G.require(G.finite(ledger), "nonfinite finite-step ledger")
            successor = V1AcceptedState(spec, accepted.tick + spec.stride, *xp, zp)
            G.write(work, dict(status="valid", **ledger))
        except Exception as exc:
            try:
                G.write(work, dict(status="failed", error=str(exc),
                                   traceback=traceback.format_exc()))
            except Exception as evidence_error:
                exc.add_note(f"Could not write failed work.json: {evidence_error}")
            raise
        return successor
    except Exception as exc:
        _record_failure(out, phase, exc)
        raise
