"""Detached manufactured wiring fixture. No input data loader or live entry point."""
from dataclasses import dataclass, asdict
import hashlib
import json
from pathlib import Path

import numpy as np

from engine import atomic_io, sd_p4_constrained_step as step

STAGES = ("k1", "k2", "k3", "k4", "end")
POLICY = {"schema": "f23-manufactured-caller-v1", "strip_start": 11.25,
          "strip_error_max": 1e-11, "dt": 1/128, "max_steps": 4, "rows": 32, "shells": 256}


def canonical(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def policy_id():
    return sha(canonical(POLICY) + Path(__file__).read_bytes())


def settings():
    return step.Settings(POLICY["rows"], POLICY["shells"], POLICY["dt"], 8 * np.pi * .001,
                         1., -.04, "made up F23 moving-pulse wiring; policy=" + policy_id())


@dataclass(frozen=True)
class Head:
    frontier: step.Frontier
    receipt_sha: str


def require(ok, message):
    if not ok:
        raise step.Refused(message)


def _strip(s, q, v):
    r = (np.arange(s.n) + .5) * 12 / s.n
    strip = r >= POLICY["strip_start"]
    eq = np.array([0., np.sqrt(2.)])
    qs, vs = q[strip], v[strip]
    if not (np.isfinite(qs).all() and np.isfinite(vs).all()):
        return None
    return float(max(np.abs(qs - eq).max(), np.abs(vs).max()))


def _decision(s, tag, tau, q, p, w, g):
    require(g.inputs_sha == step.inputs_sha(q, p, w), "wrong stage inputs")
    err = _strip(s, q, g.dq)
    return {"tag": tag, "tau": float(tau).hex(), "stage_sha": g.sha(),
            "inputs_sha": g.inputs_sha, "strip_error": err,
            "passed": err is not None and err + 2**-51 <= POLICY["strip_error_max"]}


def _record(path, data):
    raw = canonical(data)
    digest = sha(raw)
    # An immutable candidate receipt may precede its checkpoint. It is not
    # accepted on resume unless it matches the independently supplied Head.
    atomic_io.atomic_write_text(path / (digest + ".json"), raw.decode("ascii"))
    return digest


def _read_receipt(root, expected):
    require(type(expected) is Head and type(expected.receipt_sha) is str
            and len(expected.receipt_sha) == 64
            and all(x in "0123456789abcdef" for x in expected.receipt_sha),
            "trusted receipt digest required")
    path = root / "evidence" / (expected.receipt_sha + ".json")
    try:
        raw = path.read_bytes()
        require(sha(raw) == expected.receipt_sha, "stage receipt digest mismatch")
        r = json.loads(raw)
        tags = ("initial",) if expected.frontier.index == 0 else STAGES
        require(r["policy"] == policy_id() and r["after"] == asdict(expected.frontier)
                and tuple(x["tag"] for x in r["checks"]) == tags
                and all(x["passed"] is True for x in r["checks"]), "stage receipt mismatch")
    except (OSError, KeyError, TypeError, ValueError) as exc:
        if isinstance(exc, step.Refused):
            raise
        raise step.Refused("stage receipt missing or invalid") from exc


def initialize(root):
    root, s = Path(root), settings()
    root.mkdir(parents=True, exist_ok=True)
    r = (np.arange(s.n) + .5) * 12 / s.n
    b = np.maximum(0., 1 - ((r - 4.) / 2.)**2)**6
    q = np.column_stack([.03*b, np.sqrt(2.) + .02*b])
    v = np.column_stack([.02*b, -.01*b])
    x = step.initialize(s, q, v, enabled=True)
    g = step.solve_stage(s, x.q, x.p, x.x_w, x.warm, "initial")
    rec = _decision(s, "initial", x.tau, x.q, x.p, x.x_w, g)
    require(rec["passed"], "initial strip rejected")
    f = step.frontier(x)
    digest = _record(root/"evidence", {"policy": policy_id(), "before": None,
                                      "after": asdict(f), "checks": [rec]})
    step.seal_initial(s, root/"checkpoint.json", x, enabled=True)
    return Head(f, digest)


def advance(root, expected):
    root, s = Path(root), settings()
    _read_receipt(root, expected)
    path = root/"checkpoint.json"
    x = step.resume(s, path.read_bytes(), expected=expected.frontier)
    require(x.index < POLICY["max_steps"], "manufactured horizon reached")
    checks = []

    def check(tag, tau, q, p, w, g):
        checks.append(_decision(s, tag, tau, q, p, w, g))
        return checks[-1]["passed"]

    try:
        t = step.trial(s, x, check=check, enabled=True)
        require(tuple(a["tag"] for a in checks) == STAGES
                and all(a["passed"] is True for a in checks), "incomplete stage evidence")
        require([a["stage_sha"] for a in checks] == json.loads(t.row)["stages"],
                "checked stages do not match the trial")
        f = step.frontier(t.after)
        digest = _record(root/"evidence", {"policy": policy_id(),
                         "before": asdict(expected), "after": asdict(f), "checks": checks})
        step.accept(s, path, t, expected=expected.frontier, enabled=True)
    except (step.Refused, OSError) as exc:
        _record(root/"refusals", {"policy": policy_id(), "before": asdict(expected),
                                 "checks": checks, "reason": str(exc)})
        raise
    return Head(f, digest)
