"""Passive, fixture-only P4 wall midpoint candidate; no production or CLI entry."""
from copy import deepcopy
from dataclasses import replace
from hashlib import sha256
import json
from math import fsum, isfinite, ulp
from pathlib import Path

import numpy as np

import checks_one_step as r2
import one_step as core
import check_wall_gate0 as gate
import check_wall_direct_comparison as reference
import check_wall_bounded as bounded
from check_wall_bounded import (
    _binding, _coefficients, _diagnose, _rates, _check_stencils,
    face_alpha, METRIC, metric_read, metric_log_rate, dense_range,
    nodal_force, monotone_face, dense_value,
)
from check_wall_stage import _nodal_oracle, _verify_rates, RATE_MIN
from wall_stage import condition, raw_projection
from engine import lattice_wall as wall
from engine.model_constants import BETA_DM

BASE = "cc4ab0cdbaafd8a3370e7d42a6d6cea400896dfd"
RULER = 2
H = r2.DT / RULER
GUARDS = ((2.99975, 3.00943, .99, 1.01), (4.11912, 4.125, -.76, -.74))


def _guard(s, packets, stage, *, installed):
    if (not wall.is_lattice_wall(s.grid) or s.grid.clock != "i"
            or (s.grid.n, s.grid.dr, s.grid.r_max) != (24, .5, 12.)
            or s.electromagnetic is not None or s.matter.charged_dust is not None):
        raise core.Refused("unsupported midpoint fixture")
    bounded.require_zero_shift(s)
    for p, spec, limits in zip(packets, gate.PACKETS, GUARDS, strict=True):
        rlo,rhi,plo,phi = limits
        xcell = p.r/s.grid.dr
        if ((p.ident,p.species,p.w) != spec[:3] or
                not (rlo <= p.r <= rhi and plo <= p.p <= phi) or xcell.is_integer()):
            raise core.Refused(f"{stage}: invalid roster, guard envelope, or exact-face endpoint")
    _check_stencils(s, packets)
    for i in (5,6,7,8):
        if (not all(.99 <= getattr(s.geometry,key)[i] <= 1.01 for key in ("a","X"))
                or not abs(s.scalars.phi[i]) <= .02
                or (installed and not .99 <= s.geometry.alpha[i] <= 1.01)):
            raise core.Refused(f"{stage}: unsupported stage field at node {i}")
    if installed and not .99 <= face_alpha(s) <= 1.01:
        raise core.Refused(f"{stage}: unsupported physical-face lapse")


def _condition_trial(s, z, label):
    _guard(s,z,label,installed=False)
    s=replace(s,grid=wall.bind(s.grid,s.geometry))
    before=_binding(s,z)
    coef,total=_coefficients(s,z,before)
    raw=raw_projection(s,before,coef,total)
    a,k=reference.direct(coef)
    s.geometry.alpha[:]=a
    after=_binding(s,z)
    newcoef,newtotal=_coefficients(s,z,after)
    if raw_projection(s,after,newcoef,newtotal)!=raw:
        raise core.Refused("raw source changed at trial lapse installation")
    _guard(s,z,label,installed=True)
    _diagnose(s,z,after,k)
    return s,k,after


def _signed_node_rates(s, z, binding):
    # Extend the R2 independent algebra to guarded midpoint coordinates.
    q,f,g=s.geometry,s.scalars,s.grid
    area=q.b*g.centers**2/q.X**2
    expected={}
    for p in z:
        n,G,u,eps=_nodal_oracle(s,(p.ident,p.species,p.w,p.r,p.p))
        charge=-n*(-2*BETA_DM)*(2 if p.species=="d" else 3)*u/(2*eps)
        pair=[]
        for i in np.flatnonzero(n>0):
            dphi=(f.phi[i-2]-8*f.phi[i-1]+8*f.phi[i+1]-f.phi[i+2])/(12*g.dr)
            a=q.alpha[i]*np.sqrt(G[i])*area[i]
            e,j=-a*f.Pi[i]*charge[i],a*dphi*charge[i]
            pair.append((e,j))
            expected[int(i),p.ident]=(e,j,-e,-j)
        if len(pair)!=2 or any(np.max(np.abs(pair),axis=0)<=RATE_MIN):
            raise core.Refused("unresolved signed midpoint rate")
    _verify_rates(binding[3],expected)
    return [dict(node=x.cell,id=x.stream_id,target=expected[x.cell,x.stream_id],
                 actual=(x.matter_energy,x.matter_momentum,x.scalar_energy,x.scalar_momentum))
            for x in binding[3]]


def _candidate(k,accepted,z,kd,h,history,*,veto=None,omit_scalar_credit=False):
    # Deepcopy creates its own geometry; bind once and restore the token,
    # but do not re-solve the accepted lapse at entry.
    s=deepcopy(accepted)
    s=replace(s,grid=wall.bind(s.grid,s.geometry))
    _guard(s,z,"accepted",installed=True)
    b0=_binding(s,z)
    d0=_diagnose(s,z,b0,kd)
    tau0=len(history)*h
    a0=face_alpha(s)
    r0=_rates(s,z,b0)
    mid,zm=core._trial(k,s,z,h/(2*a0),r0)
    mid,kdm,bm=_condition_trial(mid,zm,"midpoint")
    rm=_rates(mid,zm,bm)
    if omit_scalar_credit:
        # Fault witness only: keep the actual bound material legs and all
        # other rates, but remove the resolved charge from midpoint Pi_t.
        no_resolved=core.scalar_rhs_arrays(mid.grid,mid.geometry,mid.scalars).Pi
        if not np.max(np.abs(rm[1].Pi-no_resolved))>core.NODE_LIMIT:
            raise core.Refused("scalar-credit injection is vacuous")
        rm=(rm[0],replace(rm[1],Pi=no_resolved),rm[2],rm[3])
    am=face_alpha(mid)
    dt=h/am
    end,z1=core._trial(k,s,z,dt,rm)
    end,kd1,b1=_condition_trial(end,z1,"endpoint")
    for a,b,(v,F) in zip(z,z1,rm[3],strict=True):
        if (b.r,b.p)!=(a.r+dt*v,a.p+dt*F):
            raise core.Refused("accepted wall step did not use live midpoint")
    record=core._ledger(s,z,mid,zm,end,z1,dt,bm,rm[1])
    record["node_rates"]=_signed_node_rates(mid,zm,bm)
    # R2 reports an open-face last-centre extrapolation. It is retained
    # for readback but is not the wall flux. At this W1 scalar wall,
    # the even ghost has zero normal derivative at the actual wall face.
    proxy=record["outward_scalar"]
    if abs(proxy)>1e-14:
        raise core.Refused("fixture no longer has negligible open-face proxy")
    record["open_face_proxy"]=proxy
    record["outward_scalar"]=0.
    record["residual"]["phi"]-=proxy
    record["scalar_stencil_defect"]-=proxy
    record["scalar_time_residual"]=record["residual"]["phi"]-record["scalar_stencil_defect"]
    if (any(abs(v)>core.ENERGY_LIMIT for v in record["residual"].values())
        or abs(fsum(record["residual"].values()))>core.ENERGY_LIMIT
        or record["number"]!={"d":1/128,"free_s":1/256} or record["outward_particles"]):
        raise core.Refused("wall energy/number/transfer ledger out of band")
    record["diagnostics"]=(d0,_diagnose(mid,zm,bm,kdm),_diagnose(end,z1,b1,kd1))
    record["clock"]=dict(tau0=tau0,tau1=tau0+h,t0=s.t,tm=mid.t,t1=end.t,
                          dt=dt,alpha_R_start=a0,alpha_R_mid=am,alpha_R_end=face_alpha(end))
    shell=s.grid.dr**3*(3*np.arange(s.grid.n)*(np.arange(s.grid.n)+1)+1)/3
    vals=lambda sl:tuple(np.asarray(getattr(sl.geometry,key)).tolist() for key in METRIC)
    y0,ym,y1=map(vals,(s,mid,end))
    metric=[metric_read(shell,y) for y in (y0,ym,y1)]
    log_rate,trace_rate=metric_log_rate(mid,rm[0],shell)
    record["metric_volume"]=dict(stages=metric,dlogV=float(np.log(metric[2]["V"]/metric[0]["V"])),
        metric_rhs_increment=dt*log_rate,trace_increment=dt*trace_rate,
        defect_midpoint_dt=dt*record["diagnostics"][1]["volume_defect"],
        native_residual=[q["max_native"] for q in record["diagnostics"]],
        dense=dict(shell=shell.tolist(),y0=y0,y1=y1,
            k0=[(np.asarray(r0[0][key])/a0).tolist() for key in METRIC],
            km=[(np.asarray(rm[0][key])/am).tolist() for key in METRIC]))
    packets=[]
    for old,half,new,(v0,F0),(v,F) in zip(z,zm,z1,r0[3],rm[3],strict=True):
        lo,hi=dense_range(old.r,h,v0/a0,v/am)
        if min(lo,half.r)<=0 or max(hi,half.r)>=s.grid.n*s.grid.dr:
            raise core.Refused("packet path touches physical boundary")
        if (old.ident,old.species,old.w)!=(new.ident,new.species,new.w):
            raise core.Refused("packet identity changed")
        nodes,terms=nodal_force(mid,half)
        expected=dt*fsum(terms)
        delta=new.p-old.p
        floor64=64*ulp(max(1.,abs(old.p),abs(new.p),abs(expected)))
        if abs(delta-expected)>floor64:
            raise core.Refused("independent signed momentum reconstruction failed")
        event=None
        ar,br=v0/a0,v/am
        direction=1 if old.p>0 else -1
        if min(direction*ar,direction*(2*br-ar))<=0:
            raise core.Refused("packet dense path not monotone on this fixture")
        if old.cell!=new.cell:
            edge=max(old.cell,new.cell)*s.grid.dr
            th,left=monotone_face(old.r,h,ar,br,edge,1 if new.cell>old.cell else -1)
            p_face=dense_value(old.p,h,F0/a0,F/am,th)
            event=dict(face=edge,from_cell=old.cell,to_cell=new.cell,
                debit=-old.w,credit=old.w,face_impulse=0.,
                dense_fraction=th,dense_left_fraction=left,
                wall_time=tau0+th*h,
                coordinate_time=dense_value(s.t,h,1/a0,1/am,th),
                canonical_p=p_face,
                momentum_debit=-old.w*p_face,momentum_credit=old.w*p_face,
                # Kinematic split of the interpolating polynomial, not
                # independent per-owner force quadrature.
                dense_kinematic_dp=(p_face-old.p,new.p-p_face))
        packets.append(dict(id=old.ident,species=old.species,
            p0=old.p,pm=half.p,p1=new.p,radial_range=(lo,hi),nodes=nodes,
            force_lapse=terms[0],force_energy=terms[1],native_force=F,
            impulse=expected,delta_p=delta,residual=delta-expected,floor=floor64,event=event))
    record["packet_momentum"]=packets
    record["held"]=r2.HELD.hex()
    expected_events=[("D1",5,6)] if not history else []
    events=[(p["id"],p["event"]["from_cell"],p["event"]["to_cell"])
            for p in packets if p["event"] is not None]
    if events!=expected_events:
        raise core.Refused("unexpected wall midpoint owner sequence")

    if veto is not None and veto(deepcopy(record)) is not None:
        raise core.Refused("bounded late veto")
    return end,z1,float(kd1),(*deepcopy(history),record)


def initial(ops, vacuum, *, enabled=False):
    if enabled is not True:
        raise ValueError("explicit wall midpoint opt-in required")
    s,z=bounded.fixture(ops,vacuum)
    out=condition(s,z,enabled=True)
    _guard(out.state,z,"initial",installed=True)
    return out.state,z,out.kdot,()


def _pins():
    folder=Path(__file__).resolve().parent
    paths=(*bounded.PINS,"check_wall_bounded.py","wall_stage.py","check_wall_stage.py",
           "wall_midpoint.py","check_wall_midpoint.py")
    return {name:sha256((folder/name).read_bytes()).hexdigest() for name in paths}


def checkpoint(accepted):
    s,z,kd,history=accepted
    if not isfinite(kd) or kd==0:
        raise ValueError("unsupported accepted gauge rate")
    _guard(s,z,"checkpoint",installed=True)
    tick=len(history)
    bounded.check_clock_history(json.loads(r2._json(history)),H,s.t,face_alpha(s))
    inner=bounded.packed(s,z,kd,history,RULER,tick)
    body=r2._json(dict(version="P4-wall-midpoint-1",base=BASE,pins=_pins(),
                       tick=tick,wall_time=tick*H,inner=inner.hex()))
    return sha256(body).hexdigest().encode()+b"\n"+body


def restore(data, *, tick, ops, vacuum):
    digest,body=data.split(b"\n",1)
    rec=json.loads(body)
    if (digest!=sha256(body).hexdigest().encode() or type(tick) is not int
            or type(rec.get("tick")) is not int or rec["tick"]!=tick
            or not 0<=tick<=RULER):
        raise ValueError("midpoint checkpoint digest or tick mismatch")
    _,s,z,kd,history=bounded.unpack(bytes.fromhex(rec["inner"]),n=RULER,
                                   tick=tick,ops=ops,vacuum=vacuum)
    accepted=s,z,kd,history
    if checkpoint(accepted)!=data:
        raise ValueError("midpoint checkpoint binding or exact bytes mismatch")
    return accepted


def advance(kernel, accepted, *, enabled=False, veto=None):
    if enabled is not True:
        raise ValueError("explicit wall midpoint opt-in required")
    return _transaction(kernel,accepted,veto=veto)


def _transaction(kernel,accepted,*,veto=None,omit_scalar_credit=False):
    s,z,kd,history=accepted
    if len(history)>=RULER:
        raise ValueError("midpoint comparison already complete")
    before=checkpoint(accepted)
    try:
        out=_candidate(kernel,s,z,kd,H,history,veto=veto,
                       omit_scalar_credit=omit_scalar_credit)
        checkpoint(out)
        return out
    finally:
        if checkpoint(accepted)!=before:
            raise RuntimeError("accepted wall midpoint bytes mutated")
