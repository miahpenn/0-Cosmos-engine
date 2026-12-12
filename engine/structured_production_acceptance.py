"""Opt-in first-cubic endpoint acceptance candidate. Never steps or solves a wall.

A caller must supply independently trusted receipt digests. No checkpoint or
campaign-resume semantics. The old step/diagnostics call paths stay available.
"""
from copy import deepcopy
from dataclasses import dataclass
from hashlib import sha256
import io
import json
import math

import numpy as np

from . import lattice_wall as law, structured_cubic_wall as cubic
from .cosmology_observables import append_efolds, effective_hubble, integrate_rate_trapezoid
from .handoff import CycleLedger, handoff_from_ledger
from .structured_stage_identity import (
    StructuredStageIdentity, physical_state_sha256, rebind_wall_record,
    structured_stage_sha256,
)
from .structured_production_predictor import _detached, _images, _input
from .production_kernel import ProductionState

_PINS = {
    "gate_sha256": "6a6b71d6b05120f57bea1c59567c7a2ad44c9aaaff7d7f237f156cbae134ecdf",
    "endpoint_candidate_sha256": "ea928e0bef9503c778612ecce328762777cbbcbe88185362c1dd012523109489",
    "endpoint_operator_sha256": "5c34f0e4a9f6a980d774527a90bcaa7ce72e1c64e1747bce0ec1325f9d318377",
    "mixed_completion_sha256": "32151091907d76c371b029e7448f970414a859739b2bf063c229cb4af739ed49",
    "launcher_sha256": "9bfb5bc42fa162435a70b723fc08f043bad4bc165ee041313ede033f7cef754e",
    "runtime_sha256": "4fb8b00201971e56cef5782cc11c28259ac8e7c8d0dd7ec30466d7ad88c67830",
    "source_sha256": "49c6e1c061a7185c57594dfee7dd1f95eede4b10a4db32b358abdfe06067f619",
}
_PRIMARY = "73bf0b8317d423a375f1dea6bc217cd47c8c8605cee26dd5cafa7cd03d04baad"
_PARENT_INPUT = "0559f019b8b54438eda859195243a5a11c67e0517d792ed85107a83e654ae8e4"
_START_WALL = "ce42e799086e7e2a44a4066852138a32eee0def7b895422569362cd8cb84ea3f"
_COUNTS = dict(shape=1, banded=5, geometry=0, rhs=0, diagnostics=0, accepted_steps=0, forbidden=0)
_DIAG = ("constraints", "explicit", "primary_l3", "primary_l2", "matter_l3")
_DROP = {"total_rho", "total_pr", "total_pt", "total_j", "areal_radius", "chi", "misner_sharp"}
_DT = 0.000125


def _need(ok, why):
    if not ok:
        raise ValueError(why)


def _digest(raw):
    return sha256(raw).hexdigest()


def _json(obj):
    return json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode()


def _read(raw, expected):
    _need(type(raw) is bytes and _digest(raw)==expected,"untrusted receipt or operand")
    return json.loads(raw)


def _arrays(raw, expected):
    _need(type(raw) is bytes and len(raw)<262144 and _digest(raw)==expected,"untrusted array operand")
    with np.load(io.BytesIO(raw),allow_pickle=False) as z:
        _need(len(set(z.files))==len(z.files),"duplicate array operand")
        return {k:z[k] for k in z.files}


def _from_state(state):
    _need(type(state) is ProductionState and state.electromagnetic is None and
          state.matter.charged_dust is None and law.is_lattice_wall(state.grid),
          "unsupported acceptance state")
    sg={"P_S":"PS","P_D":"PD"}
    return cubic.ProductionInput(state.grid,
        {k:getattr(state.geometry,k) for k in cubic._PRODUCTION_GEOMETRY},
        tuple(getattr(state.scalars,sg.get(k,k)) for k in cubic._SCALARS),
        {sp:tuple(getattr(getattr(state.matter,sp),k) for k in cubic._FLUID_ROWS)
         for sp in cubic._SPECIES})


@dataclass(frozen=True)
class EndpointEvidence:
    completion: bytes
    preflight: bytes
    attempt: bytes
    score: bytes
    wall_record: bytes
    wall_npz: bytes
    band_npz: bytes
    endpoint_npz: bytes


@dataclass(frozen=True)
class _EndpointDiagnosticToken:
    physical_sha256: str
    alpha_bytes: bytes
    kdot: float

    def check(self, state):
        _need(physical_state_sha256(_from_state(state),backend="production")==self.physical_sha256 and
              state.geometry.alpha.tobytes()==self.alpha_bytes,
              "endpoint diagnostics operands changed")


def _wall(e, trusted_completion, *, inert):
    d=_read(e.completion,trusted_completion)
    _need(d["status"]==("inert_only_not_a_wall_result" if inert else "scored_wall_only"),"not the requested wall receipt class")
    for k,v in _PINS.items():
        _need(d.get(k)==v,"endpoint pin differs: "+k)
    _need(d["counts"]==_COUNTS,"endpoint call counts differ")
    a=_read(e.attempt,d["attempt_sha256"])
    pre=_read(e.preflight,d["preflight_sha256"])
    s=_read(e.score,d["score_sha256"])
    keys=set(_PINS)|{"stage_sha256","physical_sha256"}
    _need(all(all(x.get(k)==d[k] for k in keys) for x in (a,pre,s)) and
          pre["status"]=="passed" and all(x["inert"] is inert for x in (a,pre,s)) and
          a["preflight_sha256"]==d["preflight_sha256"] and s["attempt_sha256"]==d["attempt_sha256"] and
          s["counts"]==_COUNTS and
          all(d[k]==s[k] for k in ("wall_record_sha256","wall_npz_sha256","bands_sha256")),
          "endpoint receipt chain differs")
    _need((a.get("grant_sha256") is None) if inert else
          (isinstance(a.get("grant_sha256"),str) and len(a["grant_sha256"])==64),
          "endpoint grant marker differs")
    _need(_digest(_json(pre["runtime"]))==d["runtime_sha256"],"endpoint runtime receipt differs")
    inputs=_input(_arrays(e.endpoint_npz,d["endpoint_candidate_sha256"]))
    id_=StructuredStageIdentity("production","accepted_endpoint",1,_DT,d["source_sha256"],d["runtime_sha256"])
    _need(physical_state_sha256(inputs,backend="production")==d["physical_sha256"] and
          structured_stage_sha256(inputs,id_)==d["stage_sha256"],"endpoint phase/state differs")
    w=rebind_wall_record(inputs,id_,e.wall_record,expected_sha256=d["wall_record_sha256"])
    z=_arrays(e.wall_npz,d["wall_npz_sha256"])
    bands=_arrays(e.band_npz,d["bands_sha256"])
    for key,payload in {"centres":w.centres,"X":w.X,"Q":w.Q,"weights":w.volume_weights,
                        "shape":w.shape,"alpha":w.alpha,"volume":w.volume,
                        "rate":w.target_rate,"actual_face_lapse":w.actual_face_lapse}.items():
        value=np.asarray(payload,dtype="<f8")
        _need(z[key].dtype==value.dtype and z[key].shape==value.shape and
              z[key].tobytes()==value.tobytes(),"scored wall payload differs: "+key)
    _need(set(bands)=={"band",*(f"{i:02d}_{k}" for i in range(5) for k in ("rhs","return"))}
          and bands["band"].shape==(3,8) and np.all(np.isfinite(bands["band"]))
          and all(v.dtype==np.dtype("<f8") and v.shape==(8,) and np.all(np.isfinite(v))
                  for k,v in bands.items() if k!="band"),"band count or layout differs")
    re=bands["00_return"].copy()
    for i in range(1,5):
        re-=bands[f"{i:02d}_return"]
    _need(re.tobytes()==w.shape.tobytes() and
          str(w.actual_face_shape)==str(z["actual_face_shape"]) and
          cubic._face(w.shape)==w.actual_face_shape and float(1/w.actual_face_shape)==w.target_rate and
          (w.target_rate*w.shape).tobytes()==w.alpha.tobytes() and
          float(cubic._face(w.alpha))==w.actual_face_lapse and np.all(w.alpha>0) and
          s["readback"]["rate"]==w.target_rate and s["readback"]["actual_face_lapse"]==w.actual_face_lapse,
          "endpoint wall shape/clock joins differ")
    return inputs,w,d


def _advance(previous, inputs, wall, receipt, *, diag, handoff, start_alpha_refreshed, primary_rates):
    """Pure acceptance transaction: returns a new candidate only after handoff."""
    _need(previous.t==0.0 and type(previous.cycle) is CycleLedger,"not the first pinned step")
    previous_alpha=float(previous.geometry.alpha[0])
    _need(all(math.isfinite(x) for x in (previous_alpha,start_alpha_refreshed,previous.tau,previous.e_folds))
          and min(previous_alpha,start_alpha_refreshed)>0.0,"invalid left clock/accumulators")
    # Clone old lists and mutable entries, not only the tracker shell.
    tracker,history,handoffs=deepcopy((previous.cycle,previous.history,previous.handoffs))
    start_h=effective_hubble(previous.geometry,previous.grid.volumes)
    candidate=_detached(inputs,wall.alpha)
    candidate.t=previous.t+_DT
    candidate.tau=previous.tau
    candidate.e_folds=previous.e_folds
    candidate.ln_proper_volume_initial=previous.ln_proper_volume_initial
    candidate.cycle,candidate.history,candidate.handoffs=tracker,history,handoffs
    token=_EndpointDiagnosticToken(receipt["physical_sha256"],wall.alpha.tobytes(),wall.target_rate)
    names=[]
    def count(name):
        _need(tuple(names)==_DIAG[:len(names)] and len(names)<len(_DIAG) and name==_DIAG[len(names)],
              "unexpected endpoint diagnostic geometry entry")
        names.append(name)
    token.check(candidate)
    obs=diag(candidate,token,count)
    token.check(candidate)
    _need(tuple(names)==_DIAG,"endpoint diagnostic geometry roster differs")
    end_h=obs["H_eff"]
    end_tau_rate=float(wall.alpha[0])
    _need(math.isfinite(start_h) and math.isfinite(end_h) and
          obs["tau_rate"]==end_tau_rate and obs["cmc_kdot"]==wall.target_rate,"diagnostic clock or rate differs")
    candidate.e_folds=append_efolds(previous.e_folds,end_h,_DT,H_eff_start=start_h)
    candidate.tau=integrate_rate_trapezoid(previous.tau,previous_alpha,end_tau_rate,_DT)
    event=tracker.observe(len(history),candidate.t,candidate.tau,start_h,end_h)
    hp=handoff(candidate.t,candidate.tau,obs,float(candidate.scalars.S[0]),primary_rates[0],
               float(candidate.scalars.D[0]),primary_rates[1])
    clean={k:deepcopy(v) for k,v in obs.items() if k not in _DROP}
    clean.update(t=candidate.t,tau=candidate.tau,e_folds=candidate.e_folds,
        tau_rate_start_accepted=previous_alpha,tau_rate_start_refreshed=start_alpha_refreshed,
        tau_rate_start_refresh_delta=start_alpha_refreshed-previous_alpha,
        cycle_event=None if event is None else event.kind)
    history.append(clean)
    handoffs.append(hp)
    return candidate,{"endpoint_wall_calls":0,"endpoint_diagnostic_geometry":tuple(names),
                      "t":candidate.t,"tau":candidate.tau,"e_folds":candidate.e_folds}


def accept_first_wall_endpoint(kernel, previous, evidence, *, trusted_completion, primary_result,
                               start_completion, start_wall, start_input, trusted_start_context,
                               runtime_attestation, source_attestation):
    """Prepared endpoint path only. The caller must pin trusted provenance separately."""
    inputs,wall,d=_wall(evidence,trusted_completion,inert=False)
    _need(runtime_attestation==d["runtime_sha256"] and source_attestation==d["source_sha256"],
          "endpoint acceptance runtime/source not attested")
    _need(type(previous) is ProductionState,"wrong start state")
    actual_start=physical_state_sha256(_from_state(previous),backend="production")
    recorded_start=_input(_arrays(start_input,_PARENT_INPUT))
    _need(actual_start==physical_state_sha256(recorded_start,backend="production"),
          "left endpoint physical state not the mixed parent")
    context={"physical_sha256":actual_start,"accepted_alpha_sha256":_digest(previous.geometry.alpha.tobytes()),
             "t":previous.t,"tau":previous.tau,"e_folds":previous.e_folds,
             "ln_proper_volume_initial":previous.ln_proper_volume_initial}
    _need(_digest(_json(context))==trusted_start_context and not previous.history and not previous.handoffs
          and not previous.cycle.events,"untrusted or noninitial left endpoint")
    old=_read(start_completion,_START_WALL)
    _need(old["status"]=="passed declared gates" and old["physical_input_sha256"]==_PARENT_INPUT,"wrong start RHS provenance")
    z=_arrays(start_wall,old["wall_result_sha256"])
    _need(z["alpha"].dtype==np.dtype("<f8") and z["alpha"].shape==(8,) and
          np.isfinite(z["alpha"]).all() and np.all(z["alpha"]>0) and
          z["centres"].tobytes()==recorded_start.grid.centers.tobytes() and
          z["X"].tobytes()==recorded_start.geometry_fields["X"].tobytes(),
          "refreshed start lapse or operand join differs")
    refreshed=float(z["alpha"][0])
    retained=_read(primary_result,_PRIMARY)
    rates=tuple(float(retained["scalars"][k][0]) for k in ("S","D"))
    _need(all(map(math.isfinite,rates)),"nonfinite handoff rate")

    def diagnose(state, token, count):
        return kernel._diagnostics_core(state,profiles=False,scored_endpoint=token,diagnostic_geometry=count)
    result, report = _advance(previous,inputs,wall,d,diag=diagnose,handoff=handoff_from_ledger,
                              start_alpha_refreshed=refreshed,primary_rates=rates)
    report.update(endpoint_completion_sha256=trusted_completion, trusted_start_context_sha256=trusted_start_context,
                  start_completion_sha256=_START_WALL, primary_result_sha256=_PRIMARY)
    return result,report
