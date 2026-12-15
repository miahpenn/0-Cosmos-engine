"""Research fixture for a single frozen P4 interior transfer; not a production stepper."""
from dataclasses import dataclass, replace
from fractions import Fraction as F
from math import isfinite, log, ulp
from types import SimpleNamespace as NS
import json
from pathlib import Path

import numpy as np

from engine.sd_p4_zero_step import Stream, _prepare

DONOR, RECEIVER = 1, 2
VOLS = (F(19, 3), F(37, 3))
TARGET = (F(27, 20), F(27, 20), F(27, 16), F(81, 80))
STOCK = (VOLS[0], VOLS[0], VOLS[0]*F(5, 4), VOLS[0]*F(3, 4))

@dataclass(frozen=True)
class State:
    cells: tuple
    ledger: tuple = ()

    def bytes(self):
        return json.dumps((self.cells, self.ledger), allow_nan=False,
                          separators=(",", ":")).encode("ascii")

@dataclass
class Harness:
    accepted: State

    def step(self, face, dt, *, veto=None):
        if (face.donor, face.receiver, face.face, face.stream_id, face.species) != (
                DONOR, RECEIVER, RECEIVER, "D1", "d"):
            raise Refused("unexpected face or ownership")
        if not isfinite(dt) or dt <= 0 or self.accepted.ledger:
            raise Refused("only one finite positive step")
        if face.donor_delta != tuple(-x for x in face.receiver_delta):
            raise Refused("inconsistent face rates")
        moved = tuple(dt*x for x in face.receiver_delta)
        if len(moved) != 4 or not all(isfinite(x) for x in moved) or moved[0] <= 0:
            raise Refused("invalid transfer")
        left, right = self.accepted.cells
        if moved[0] > left[0]:
            raise Refused("overdraw")
        debit = tuple(-x for x in moved)
        candidate = State((tuple(a+b for a,b in zip(left,debit,strict=True)),
                           tuple(a+b for a,b in zip(right,moved,strict=True))),
                          ((debit,moved),))
        if veto is not None:
            veto(candidate)
        self.accepted = candidate
        return candidate

class Refused(ValueError):
    pass

def snapshot():
    return State((tuple(map(float, STOCK)), (0.,)*4))

def rate_fixture():
    # Two active interior cells. The outer slots supply only inert no-stream padding.
    z = np.zeros(4)
    o = np.ones(4)
    beta = -0.04
    phi = np.full(4, log(0.5)/(-2*beta))
    grid = NS(centers=np.array([1.5,2.5,3.5,4.5]), d1=lambda field,parity: z)
    geom = NS(a=o,b=o,X=o,alpha=o,beta=z,Aa=z,K=z,Lambda=z,B=z)
    fields = NS(S=z,PS=z,D=z,PD=z,phi=phi,Pi=z)
    matter = NS(dark_matter=NS(rest=z,energy_t=z,momentum_r=z),
                baryons=None,radiation=None,charged_dust=None)
    _, faces, exchanges, blocked = _prepare(
        grid,geom,fields,matter,(Stream(DONOR,"D1","d",1.,0.75,0.),),(RECEIVER,),beta)
    assert len(faces) == 1 and not blocked
    assert all(x.matter_energy == x.matter_momentum == 0 for x in exchanges)
    near(faces[0].coordinate_speed, F(3,5))
    return faces[0]

def near(got, exact):
    ref = float(exact)
    err = abs(got-ref)/ulp(ref)
    assert err <= 8, (got, str(exact), err)
    return err

def check_signed(candidate):
    debit, credit = candidate.ledger[0]
    measured = (debit[0]/float(VOLS[0]), credit[0]/float(VOLS[1]))
    errors = []
    for i, exact in enumerate(TARGET):
        errors.extend((near(debit[i], -exact), near(credit[i], exact)))
        assert debit[i]+credit[i] == 0
    errors += [near(measured[0], -F(81, 380)), near(measured[1], F(81, 740))]
    errors += [near(got, initial-delta)
               for got, initial, delta in zip(candidate.cells[0], STOCK, TARGET, strict=True)]
    errors += [near(got, exact) for got,exact in zip(candidate.cells[1], TARGET, strict=True)]
    return measured, max(errors)

def main():
    face = rate_fixture()
    h = Harness(snapshot())
    computed = h.step(face, 0.25)
    density, max_ulp = check_signed(computed)
    refused = {}
    for dt, reason in ((1.25, "overdraw"), (0.25, "late veto")):
        h = Harness(snapshot())
        before = h.accepted.bytes()
        def veto(staged):
            assert staged.bytes() != before and staged.ledger
            check_signed(staged)
            raise Refused("late veto")
        try:
            h.step(face, dt, veto=veto if reason == "late veto" else None)
        except Refused as exc:
            assert str(exc) == reason and h.accepted.bytes() == before
            refused[reason] = True
        else:
            raise AssertionError(f"{reason} did not refuse")
    doubled = replace(face, donor_delta=tuple(2*x for x in face.donor_delta),
                       receiver_delta=tuple(2*x for x in face.receiver_delta))
    wrong = Harness(snapshot()).step(doubled, 0.25)
    assert all(a+b == 0 for a,b in zip(*wrong.ledger[0],strict=True))
    try:
        check_signed(wrong)
    except AssertionError:
        caught_double = True
    else:
        raise AssertionError("balanced duplication escaped")
    report = dict(status="PASS", scope="one frozen interior face; no engine stepping",
                  dt=0.25, face_rate=face.receiver_delta, ledger=computed.ledger,
                  stored_cells=computed.cells, density_changes=density,
                  max_error_ulps=max_ulp, refused=refused,
                  balanced_double_rejected_by_magnitude=caught_double)
    Path("one-face-result.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))

if __name__ == "__main__":
    main()
