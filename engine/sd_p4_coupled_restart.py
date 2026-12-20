"""Manufactured-only F22 checkpoint and transactional acceptance prototype.

F21 and the existing restart API are untouched. A snapshot contains state,
clock and full ledger in one atomically replaced file. Never resume without
the separately held expected frontier. No projection, CMC solve or numerical
stage runs at reload. No registered, installed or live entry route.
"""
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import platform
from types import MappingProxyType, SimpleNamespace

import numpy as np
import scipy

from . import atomic_io, lattice_wall as wall, sd_p4_coupled_step as f21

BASE = "2c005350b28332bf0bb60e12ef70aa2ea78eb9cf"
SCHEMA = "p4-f22-detached-checkpoint-1"
FIELDS = ("q", "p", "a", "b", "X", "alpha", "beta", "Aa", "K", "Lambda", "B")
STAGES = ("pirk0", "pirk1-metric", "pirk1-primary", "pirk1",
          "pirk2-metric", "pirk2-primary", "right-kick-metric", "post-kick-readback")
PREDICTORS = ("left-kick-predictor", "right-kick-predictor")
PINS = {
    "sd_p4_coupled_step.py": "bf36398da4d4d2fb6f09806b8990c9b3d5aa987aac3779d182968ea809e5a6bd",
    "sd_p4_field_source.py": "9caf40a2ee6c7a5d285798341351c4449173ecffd9f508b916933356e5083edc",
    "sd_p4_field_observer.py": "0b6b5f350b36fa2eb52c9d4e2758b98972602d8f88be1962353925811d3e2b1a",
    "lattice_wall.py": "338a36a8c47926e29a3edd0eaac02a8b22ed9c470232de221204b53cb8d09076",
    "atomic_io.py": "e393d1baa54ee96376197935823a90d4687be0259c95541712e9288eed22d03e",
    "native_geometry/evolution.py": "6d9145b728af3cefe8b3994905fbe55bfe19f33e66ea0c497799ce54f9557cae",
    "native_geometry/geometry.py": "53b5e1abb88215da723c6b5aff24c63fb3415c41c49120f74dd0858aab66985b",
    "native_geometry/operators.py": "56ceee13583983c4bcb0f86a727eb5841528cee20560035c41ddbe3e850d9eab",
    "native_geometry/constraints.py": "312b4fed561897b1095279a3e480f126ef1f14f7f620defef57f9828ca0155b3",
}


class Refused(ValueError):
    """The previous in-memory and disk snapshots remain authoritative."""


def _need(ok, why):
    if not ok:
        raise Refused(why)


def _sha(b):
    return hashlib.sha256(b).hexdigest()


def _canon(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def _unique(pairs):
    obj = dict(pairs)
    _need(len(pairs) == len(obj), "repeated JSON field")
    return obj


def _json(buf):
    return json.loads(buf, object_pairs_hook=_unique,
                      parse_constant=lambda _: (_ for _ in ()).throw(Refused("nonfinite JSON")))


def _hex_digest(x):
    return type(x) is str and len(x) == 64 and all(v in "0123456789abcdef" for v in x)


def _number(v):
    _need(type(v) in (float, int, np.float64) and math.isfinite(v), "finite binary64 scalar required")
    return float(v)


def _wire_number(v):
    _need(type(v) is str, "expected canonical float hex")
    f = _number(float.fromhex(v))
    _need(f.hex() == v, "noncanonical float hex")
    return f


@dataclass(frozen=True, slots=True)
class Fixed:
    n: int
    n_fine: int
    radius: float
    dt: float
    medium: float
    source_scale: float
    lambda_m: float
    seed_sha: str
    scope: str
    clock: str = "i-w1-face"
    arm: str = "C"

    def spec(self):
        def pins():
            r = Path(__file__).resolve().parent
            _need(Path(f21.__file__).resolve() == r/"sd_p4_coupled_step.py",
                  "F21 loaded outside the pinned source root")
            got = {k: _sha((r/k).read_bytes()) for k in PINS}
            _need(got == PINS, "F21/F6/F8/staging source mismatch")
            got[Path(__file__).name] = _sha(Path(__file__).read_bytes())
            return got

        _need(type(self.scope) is str and self.scope.startswith("manufactured:") and
              len(self.scope) > len("manufactured:"), "detached manufactured scope only")
        _need(type(self.n) is int and type(self.n_fine) is int and self.n >= 6 and
              self.n_fine % self.n == 0 and self.n_fine // self.n >= 4, "nested grid mismatch")
        _need(self.clock == "i-w1-face" and self.arm in ("C", "mirror"),
              "unreviewed arm or wall clock")
        _need(_hex_digest(self.seed_sha), "explicit independently bound seed required")
        nums = {k: _number(getattr(self, k)).hex() for k in
                ("radius", "dt", "medium", "source_scale", "lambda_m")}
        _need(min(float.fromhex(nums[k]) for k in ("radius", "dt", "medium", "source_scale")) > 0.,
              "nonpositive configuration")
        return {**nums, "n": self.n, "n_fine": self.n_fine, "clock": self.clock,
                "arm": self.arm, "seed_sha": self.seed_sha, "scope": self.scope,
                "base": BASE, "source_pins": pins(),
                "runtime": [platform.python_version(), np.__version__, scipy.__version__],
                "controller": "fixed dt; tau = index * dt; no hidden controller state"}

    def identity(self):
        return _sha(_canon(self.spec()))

    def time(self, index):
        _need(type(index) is int and index >= 0, "invalid step index")
        tau = self.dt*index
        _need(math.isfinite(tau) and (index == 0 or tau > self.dt*(index-1)),
              "nonrepresentable wall time")
        return tau


@dataclass(frozen=True, slots=True)
class Frontier:
    identity: str
    index: int
    state_sha: str
    head: str


@dataclass(frozen=True, slots=True)
class Snapshot:
    identity: str
    index: int
    tau: float
    state: MappingProxyType
    ledger: tuple[bytes, ...]
    head: str


@dataclass(frozen=True, slots=True)
class Leg:
    stage_id: str
    producer_sha: str
    event: str
    owner: str
    energy: float
    momentum: float


@dataclass(frozen=True, slots=True)
class ManufacturedTape:
    """Typed artificial legs for transaction design/readback only, not owner physics."""
    legs: tuple[Leg, ...]


@dataclass(frozen=True, slots=True)
class Pending:
    pre: Frontier
    post: Snapshot


def _freeze(state, n, n_fine):
    _need(set(state) == set(FIELDS), "state field roster")
    fixed = {}
    for k in FIELDS:
        v = np.asarray(state[k])
        sh = (n_fine, 2) if k in ("q", "p") else (n,)
        _need(v.dtype.str == "<f8" and v.shape == sh and np.isfinite(v).all(),
              f"invalid binary64 state array {k}")
        fixed[k] = np.frombuffer(v.tobytes(order="C"), dtype="<f8").reshape(sh)
    _need(all(np.all(fixed[k] > 0.) for k in ("a", "b", "X", "alpha")),
          "nonpositive metric/lapse")
    _need(abs(wall.w1_face_lapse(fixed["alpha"])-1.) <= 4*np.finfo(float).eps and
          not fixed["beta"].any() and not fixed["B"].any() and
          np.all(fixed["K"] == fixed["K"][0]), "not a W1 CMC zero-shift state")
    return MappingProxyType(fixed)


def _wire(arrays):
    return {k: arrays[k].tobytes(order="C").hex() for k in FIELDS}


def _seed(arrays):
    return _sha(_canon(_wire(arrays)))


def _state_sha(identity, index, tau, arrays):
    # The ledger head must not enter this digest: the ledger hashes this.
    return _state_anchor(identity, index, tau, _seed(arrays))


def _state_anchor(identity, index, tau, array_sha):
    return _sha(_canon([identity, index, tau.hex(), array_sha]))


def _initial_head(identity, first):
    return _sha(_canon([SCHEMA, identity, first, "seed"]))


def _chain(old, row):
    return _sha(bytes.fromhex(old)+row)


def frontier(state):
    return Frontier(state.identity, state.index,
                    _state_sha(state.identity, state.index, state.tau, state.state), state.head)


def seed_sha(geometry, q, p):
    state = {k: getattr(geometry, k) for k in FIELDS if k not in ("q", "p")}
    state.update(q=q, p=p)
    return _seed(_freeze(state, len(geometry.K), len(q)))


def initialize(config, geometry, q, p):
    """Freeze an explicitly supplied already-prepared manufactured state."""
    identity = config.identity()
    state = {k: getattr(geometry, k) for k in FIELDS if k not in ("q", "p")}
    state.update(q=q, p=p)
    arrays = _freeze(state, config.n, config.n_fine)
    _need(_seed(arrays) == config.seed_sha, "manufactured seed does not match pin")
    first = _state_sha(identity, 0, 0., arrays)
    return Snapshot(identity, 0, 0., arrays, (), _initial_head(identity, first))


def _receipt_map(rows, expected, trial_id):
    _need(type(rows) is list and len(rows) == len(expected), "stage receipt count")
    result, shas, ps = {}, set(), set()
    for row, name in zip(rows, expected, strict=True):
        _need(type(row) is dict and set(row) == {"id", "stage_sha", "producer_sha"}
              and row["id"] == trial_id+":"+name and _hex_digest(row["stage_sha"])
              and _hex_digest(row["producer_sha"])
              and row["stage_sha"] not in shas and row["producer_sha"] not in ps,
              "wrong or repeated receipt")
        result[row["id"]] = row
        shas.add(row["stage_sha"])
        ps.add(row["producer_sha"])
    return result, shas, ps


def _owner_rows(ledger, receipts):
    _need(type(ledger) is dict and set(ledger) == {"status", "legs"}, "owner-tape envelope")
    status, rows = ledger["status"], ledger["legs"]
    _need(type(rows) is list, "owner leg roster")
    if status == "unavailable":
        _need(not rows, "unavailable owner tape cannot post")
        return
    _need(status == "manufactured-transaction-fixture" and rows, "unreviewed owner tape status")
    groups = {}
    identities = []
    for row in rows:
        _need(type(row) is dict and set(row) ==
              {"stage_id", "producer_sha", "event", "owner", "energy", "momentum"},
              "invalid owner leg")
        stage, event, owner = (row[x] for x in ("stage_id", "event", "owner"))
        _need(type(stage) is str and stage in receipts and
              receipts[stage]["producer_sha"] == row["producer_sha"] and
              type(event) is str and event.strip() and owner in ("field", "geometry"),
              "owner leg does not bind the actual non-predictor stage")
        k = (stage, event)
        identities.append((*k, owner))
        group = groups.setdefault(k, {})
        _need(owner not in group, "duplicate owner leg")
        group[owner] = tuple(_wire_number(row[x]) for x in ("energy", "momentum"))
    _need(identities == sorted(identities), "noncanonical posting order")
    for group in groups.values():
        _need(group.keys() == {"field", "geometry"}, "unpaired posting")
        values = group["field"]
        _need(any(values) and all(x == -y for x, y in zip(values, group["geometry"], strict=True)),
              "owner pair must cancel separately in energy and momentum")


def _validate(config, snapshot, spec=None):
    spec = config.spec() if spec is None else spec
    identity = _sha(_canon(spec))
    _need(type(snapshot) is Snapshot and snapshot.identity == identity and
          type(snapshot.tau) is float and snapshot.tau.hex() == config.time(snapshot.index).hex()
          and type(snapshot.ledger) is tuple and len(snapshot.ledger) == snapshot.index,
          "snapshot identity, clock or ledger length mismatch")
    state = _freeze(snapshot.state, config.n, config.n_fine)
    first = _state_anchor(identity, 0, 0., config.seed_sha)
    if snapshot.index == 0:
        _need(_seed(state) == config.seed_sha and snapshot.head == _initial_head(identity, first),
              "seed/frontier mismatch")
        return
    # Each chain continuation links two state digests. Trusted expected
    # frontier (not this envelope) anchors the chain against replacements.
    prior, head = first, _initial_head(identity, first)
    for tick, raw in enumerate(snapshot.ledger, start=1):
        r = _json(raw)
        _need(_canon(r) == raw and set(r) ==
              {"tick", "tau", "prev_state", "post_state", "prev_head", "stages",
               "predictors", "owner_exchange", "wall", "medium"},
              "noncanonical ledger entry")
        _need(type(r["tick"]) is int and r["tick"] == tick and
              r["tau"] == config.time(tick).hex() and all(_hex_digest(r[k]) for k in
              ("prev_state", "post_state", "prev_head")), "ledger row identity")
        _need(r["prev_head"] == head and r["prev_state"] == prior, "ledger splice")
        trial_id = f"{identity}:{tick}"
        actual, digests, pdigests = _receipt_map(r["stages"], STAGES, trial_id)
        _, clocks, cp = _receipt_map(r["predictors"], PREDICTORS, trial_id)
        _need(not digests & clocks and not pdigests & cp, "predictor reused as actual stage")
        _owner_rows(r["owner_exchange"], actual)
        w = r["wall"]
        _need(type(w) is dict and set(w) == {"status", "work", "traction", "stages"}
              and w["status"] == "fixed-wall-no-displacement" and _wire_number(w["work"]) == 0.
              and w["stages"] == [trial_id+":"+STAGES[i] for i in (0,-1)]
              and type(w["traction"]) is list and len(w["traction"]) == 2,
              "fixed-wall work/traction misattributed")
        tuple(map(_wire_number, w["traction"]))
        _need(r["medium"] == {"status": "prescribed-frozen", "work": 0.0.hex()},
              "F21 medium is independently prescribed frozen")
        head, prior = _chain(head, raw), r["post_state"]
    _need(head == snapshot.head and prior == _state_sha(identity, snapshot.index, snapshot.tau, state),
          "ledger frontier does not bind checkpoint payload")


def _rows(values):
    return [{"id": x.stage_id, "stage_sha": x.digest, "producer_sha": x.producer.digest}
            for x in values]


def prepare(config, state, *, artificial_tape=None, enabled=False):
    """Run one detached manufactured trial; return an uncommitted candidate."""
    _need(enabled is True and config.arm == "C", "explicit manufactured C trial required")
    _validate(config, state)
    pre = frontier(state)
    i = state.index+1
    tau = config.time(i)
    s = state.state
    g = SimpleNamespace(**{k: s[k] for k in FIELDS[2:]})
    grid = wall.LatticeNativeWallGrid(config.n, config.radius, clock=config.clock)
    trial_id = f"{state.identity}:{i}"
    trial = f21.coupled_trial(grid, g, s["q"], s["p"], config.dt,
                             trial_id=trial_id, medium=config.medium,
                             source_scale=config.source_scale, lambda_m=config.lambda_m,
                             enabled=True)
    _need(type(trial) is f21.SplitTrial and not trial.qualified and not trial.accepted
          and trial.wall_proper_dt == config.dt and trial.wall_work == 0.,
          "unexpected F21 trial scope")
    for stage in (*trial.stages, *trial.field_clock_predictors):
        _need(stage.stage_id == stage.producer.stage_id and not stage.qualification
              and not stage.evolution and stage.clock == config.clock, "invalid F21 producer identity")
    stages, predictors = _rows(trial.stages), _rows(trial.field_clock_predictors)
    receipt_map, _, _ = _receipt_map(stages, STAGES, trial_id)
    # F21 actually returns endpoint field bytes and the final rebound lapse;
    # never build a surrogate stage or re-read/reproject the checkpoint here.
    arrays = _freeze({**trial.geometry, "q": trial.q, "p": trial.p}, config.n, config.n_fine)
    _need(np.array_equal(arrays["alpha"], trial.stages[-1].coarse_lapse) and
          arrays["alpha"].tobytes() == trial.stages[-1].coarse_lapse.tobytes(),
          "endpoint lapse not rebound")
    owners = {"status": "unavailable", "legs": []}
    if artificial_tape is not None:
        tape = artificial_tape(tuple(trial.stages))
        _need(type(tape) is ManufacturedTape and type(tape.legs) is tuple and
              all(type(l) is Leg for l in tape.legs), "manufactured tape type")
        # Explicit artificial input only. F21 does not emit physical owner
        # postings; absence is neither established empty nor a zero amount.
        owners = {"status": "manufactured-transaction-fixture",
                  "legs": [dict(stage_id=l.stage_id, producer_sha=l.producer_sha, event=l.event,
                                owner=l.owner, energy=_number(l.energy).hex(),
                                momentum=_number(l.momentum).hex())
                           for l in sorted(tape.legs, key=lambda x: (x.stage_id,x.event,x.owner))]}
    _owner_rows(owners, receipt_map)
    post = _state_sha(state.identity, i, tau, arrays)
    raw = _canon(dict(tick=i, tau=tau.hex(), prev_state=pre.state_sha, post_state=post,
                      prev_head=pre.head, stages=stages, predictors=predictors, owner_exchange=owners,
                      wall=dict(status="fixed-wall-no-displacement", work=0.0.hex(),
                                traction=[_number(v).hex() for v in trial.wall_traction_readback],
                                stages=[stages[j]["id"] for j in (0, -1)]),
                      medium=dict(status="prescribed-frozen", work=0.0.hex())))
    next_state = Snapshot(state.identity, i, tau, arrays, state.ledger+(raw,), _chain(state.head, raw))
    _validate(config, next_state)
    return Pending(pre, next_state)


def encode(config, state):
    spec = config.spec()
    _validate(config, state, spec)
    data = dict(schema=SCHEMA, configuration=spec, identity=state.identity, index=state.index,
                tau=state.tau.hex(), arrays=_wire(state.state), ledger=[_json(r) for r in state.ledger],
                head=state.head, state_sha=frontier(state).state_sha)
    return _canon(dict(data=data, sha256=_sha(_canon(data))))


def resume(config, raw, *, expected):
    """Validate a canonical readback against an independently known frontier."""
    _need(type(expected) is Frontier and type(raw) is bytes, "expected trusted Frontier and bytes")
    spec = config.spec()
    try:
        env = _json(raw)
        d = env["data"]
        _need(env["sha256"] == _sha(_canon(d)) and d["schema"] == SCHEMA,
              "checkpoint envelope digest/schema")
        _need(d["configuration"] == spec and d["identity"] == _sha(_canon(spec)) and
              d["identity"] == expected.identity and type(d["index"]) is int and
              d["index"] == expected.index, "checkpoint identity, arm or index mismatch")
        _need(set(d["arrays"]) == set(FIELDS), "checkpoint array roster")
        arrays = {}
        for k in FIELDS:
            sh = (config.n_fine, 2) if k in ("q", "p") else (config.n,)
            encoded = d["arrays"][k]
            _need(type(encoded) is str and len(encoded) == 16*math.prod(sh), "array payload length")
            arrays[k] = np.frombuffer(bytes.fromhex(encoded), dtype="<f8").reshape(sh)
        state = Snapshot(d["identity"], d["index"], _wire_number(d["tau"]),
                         _freeze(arrays, config.n, config.n_fine),
                         tuple(map(_canon, d["ledger"])), d["head"])
        _need(encode(config, state) == raw, "checkpoint payload or representation differs")
        _need(frontier(state) == expected, "checkpoint differs from independently trusted frontier")
        return state
    except (AttributeError, KeyError, OverflowError, TypeError, ValueError) as exc:
        if isinstance(exc, Refused):
            raise
        raise Refused("invalid checkpoint bytes") from exc


@contextmanager
def _writer_lock(parent):
    """Cooperating, detached Linux writers; no second ledger/lock file."""
    import fcntl
    fd = os.open(parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)


def seal_initial(config, path, state, *, enabled=False):
    _need(enabled is True and state.index == 0, "detached genesis only")
    path = Path(path)
    raw = encode(config, state)
    with _writer_lock(path.parent):
        if os.path.lexists(path):
            raise Refused("refusing to replace existing checkpoint with genesis")
        atomic_io.atomic_write_text(path, raw.decode("ascii"))
    return frontier(state)


def accept(config, path, pending, *, expected, veto=None, enabled=False):
    """Publish state and postings together, only after the late guard clears."""
    _need(enabled is True and type(pending) is Pending and type(expected) is Frontier
          and expected == pending.pre, "detached accept requires trusted pre-frontier")
    path = Path(path)
    raw = encode(config, pending.post)
    _need(pending.post.index == expected.index+1, "pending index mismatch")
    final = _json(pending.post.ledger[-1])
    _need(final["prev_state"] == expected.state_sha and final["prev_head"] == expected.head,
          "pending pre-state/head mismatch")
    # Neither staging nor any veto touches the visible checkpoint or ledger.
    if veto is not None and veto(pending.post) is not True:
        raise Refused("late veto after both posting legs staged")
    with _writer_lock(path.parent):
        current = resume(config, path.read_bytes(), expected=expected)
        _need(pending.post.ledger[:-1] == current.ledger, "pending ledger history differs")
        atomic_io.atomic_write_text(path, raw.decode("ascii"))
    return frontier(pending.post)
