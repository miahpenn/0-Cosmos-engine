"""Isolated two-owner P4 transport in one flat common normal frame.

This is not a spherical geometry or a periodic lattice. The face at x=0
changes material owner, not momentum; the outer faces at |x|=1 are refused.
Only resolved radial D with fixed mass sqrt(2) and L²=0 is represented.
No EXTERNAL records, wall, caller or physical boundary admission.
"""
from dataclasses import dataclass, fields, is_dataclass
from fractions import Fraction
from hashlib import sha256
import json
from math import fsum, hypot, isfinite, sqrt
from pathlib import Path

FRAME = "flat-common-normal-v1"
MASS = sqrt(2.0)
EXTENT = Fraction(1)
MODEL = "p4-resolved-radial-d-matched-v1"


class StepRefused(ValueError):
    """Isolated route refusal; no dependency on an existing P4 stepper."""


@dataclass(frozen=True, slots=True)
class Seed:
    packet_id: str
    x: Fraction | float
    p_x: float
    weight: float


@dataclass(frozen=True, slots=True)
class Packet:
    packet_id: str
    x: Fraction
    p_x: float
    weight: float
    owner: str

    @property
    def p_r(self):
        """Local outward momentum; the A and B outward axes are opposite."""
        return self.p_x if self.owner == "A" else -self.p_x


@dataclass(frozen=True, slots=True)
class Posting:
    number: float
    rest_mass: float
    energy: float
    common_p: float

    def __neg__(self):
        return Posting(-self.number, -self.rest_mass, -self.energy, -self.common_p)


@dataclass(frozen=True, slots=True)
class LocalStock:
    number: float
    rest_mass: float
    energy: float
    radial_p: float


def _credit(weight, p_x):
    return Posting(weight, weight * MASS, weight * hypot(MASS, p_x), weight * p_x)


@dataclass(frozen=True, slots=True)
class Crossing:
    time: Fraction
    packet_id: str
    donor: str
    receiver: str
    credit: Posting  # Received values in the common frame; p may be negative.

    @property
    def debit(self):
        return -self.credit

    @property
    def oriented(self):
        """Shared-face flux in the A→B orientation, not owner-local momentum."""
        return self.credit if self.donor == "A" else self.debit


@dataclass(frozen=True, slots=True)
class Snapshot:
    identity: str
    step: int
    time: Fraction
    packets: tuple[Packet, ...]
    history: tuple[tuple[Crossing, ...], ...]


def _wire(value):
    if type(value) is Fraction:
        return [value.numerator, value.denominator]
    if type(value) is tuple:
        return [_wire(v) for v in value]
    if is_dataclass(value):
        return {f.name: _wire(getattr(value, f.name)) for f in fields(value)}
    if type(value) in (str, int, float):
        return value
    raise StepRefused("invalid snapshot representation")


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _fraction(value):
    if type(value) not in (Fraction, int, float):
        raise StepRefused("expected a finite position or time step")
    if type(value) is float and not isfinite(value):
        raise StepRefused("expected a finite position or time step")
    return Fraction(value)


def _float(value):
    if type(value) not in (int, float):
        raise StepRefused("expected finite momentum and weight")
    try:
        value = float(value)
    except OverflowError as exc:
        raise StepRefused("expected finite momentum and weight") from exc
    if not isfinite(value):
        raise StepRefused("expected finite momentum and weight")
    return value


def _source():
    return sha256(Path(__file__).read_bytes()).hexdigest()


def _validate_snapshot_types(s):
    if (type(s) is not Snapshot or type(s.identity) is not str
            or type(s.step) is not int or s.step < 0 or type(s.time) is not Fraction
            or type(s.packets) is not tuple or type(s.history) is not tuple
            or len(s.history) != s.step):
        raise StepRefused("invalid snapshot header")
    for p in s.packets:
        if (type(p) is not Packet or type(p.x) is not Fraction
                or type(p.packet_id) is not str or type(p.owner) is not str
                or type(p.p_x) is not float or type(p.weight) is not float):
            raise StepRefused("invalid packet representation")
    for stage in s.history:
        if type(stage) is not tuple:
            raise StepRefused("invalid history representation")
        for e in stage:
            if (type(e) is not Crossing or type(e.time) is not Fraction
                    or any(type(v) is not str for v in (e.packet_id, e.donor, e.receiver))
                    or type(e.credit) is not Posting
                    or any(type(getattr(e.credit, f.name)) is not float for f in fields(Posting))):
                raise StepRefused("invalid crossing representation")


@dataclass(frozen=True, slots=True, init=False)
class FrozenMatchedStepper:
    """Explicit opt-in. Both owners use the same inertial frame by construction.

    All historical crossings are recovered from immutable launch data at every
    admission. Checkpoint hashes check integrity, not authorship.
    """

    _dt: Fraction
    _roster: tuple[Seed, ...]
    _velocities: tuple[Fraction, ...]
    _source_sha: str
    identity: str

    def __init__(self, seeds, *, dt, enabled=False, frame=FRAME):
        if enabled is not True:
            raise StepRefused("matched transport requires explicit opt-in")
        if type(frame) is not str or frame != FRAME:
            raise StepRefused("only the one common flat frame is supported")
        dt = _fraction(dt)
        if dt <= 0:
            raise StepRefused("time step must be positive")
        roster, ids = [], set()
        for s in seeds:
            if type(s) is not Seed or type(s.packet_id) is not str or not s.packet_id:
                raise StepRefused("expected a resolved D seed with a nonempty ID")
            if s.packet_id in ids:
                raise StepRefused("duplicate packet ID")
            ids.add(s.packet_id)
            x, p_x, w = _fraction(s.x), _float(s.p_x), _float(s.weight)
            if not -EXTENT < x < EXTENT or x == 0:
                raise StepRefused("seed on shared face or outside the open extent")
            q = _credit(w, p_x)
            if w <= 0 or not all(isfinite(getattr(q, f.name)) for f in fields(Posting)):
                raise StepRefused("expected positive weight and finite posting")
            roster.append(Seed(s.packet_id, x, p_x, w))
        roster = tuple(sorted(roster, key=lambda s: s.packet_id))
        # Use the exact rational of the one computed binary velocity for every
        # endpoint and root, with no event snapping or intermediate x rounding.
        vs = tuple(Fraction(s.p_x / hypot(MASS, s.p_x)) for s in roster)
        source = _source()
        binding = dict(model=MODEL, source=source, extent=_wire(EXTENT), frame=frame,
                       mass=MASS, angular_momentum_squared=0, dt=_wire(dt),
                       roster=_wire(roster), velocities=_wire(vs))
        object.__setattr__(self, "_dt", dt)
        object.__setattr__(self, "_roster", roster)
        object.__setattr__(self, "_velocities", vs)
        object.__setattr__(self, "_source_sha", source)
        object.__setattr__(self, "identity", sha256(_json(binding)).hexdigest())

    def _reconstruct(self, step):
        end = step * self._dt
        packets, events = [], {}
        for s, v in zip(self._roster, self._velocities, strict=True):
            x = s.x + v * end
            # An affine path with both endpoints strictly inside cannot have
            # touched an outer face in between, including previous steps.
            if not -EXTENT < x < EXTENT:
                raise StepRefused("unsupported exterior face reached")
            donor = "A" if s.x < 0 else "B"
            owner = donor
            root = -s.x / v if v else None
            if root is not None and 0 < root <= end:
                owner = "B" if donor == "A" else "A"
                # Assign exact boundary roots to the left step: (left, right].
                ratio = root / self._dt
                stage = (ratio.numerator - 1) // ratio.denominator
                events.setdefault(stage, []).append(
                    Crossing(root, s.packet_id, donor, owner, _credit(s.weight, s.p_x))
                )
            packets.append(Packet(s.packet_id, x, s.p_x, s.weight, owner))
        return Snapshot(
            self.identity, step, end, tuple(packets),
            tuple(tuple(sorted(events.get(i, ()), key=lambda e: (e.time, e.packet_id)))
                  for i in range(step)),
        )

    def initial(self):
        return self._reconstruct(0)

    def _require_source(self):
        try:
            same = _source() == self._source_sha
        except OSError as exc:
            raise StepRefused("bound source unavailable") from exc
        if not same:
            raise StepRefused("bound source changed")

    def _validate(self, state):
        _validate_snapshot_types(state)
        if state.identity != self.identity:
            raise StepRefused("checkpoint identity changed")
        self._require_source()
        expected = self._reconstruct(state.step)
        try:
            same = _json(_wire(state)) == _json(_wire(expected))
        except (ValueError, OverflowError) as exc:
            raise StepRefused("invalid accepted state") from exc
        if not same:
            raise StepRefused("state or full crossing history differs from launch")
        return expected

    def step(self, state, *, veto=None):
        before = self._validate(state)
        staged = self._reconstruct(before.step + 1)
        if veto is not None:
            result = veto(staged)
            self._require_source()
            if result is not None:
                raise StepRefused("late veto; no owner or ledger changed")
        return staged

    def stock(self, state, owner=None, *, local=False):
        """Return stocks in the common frame, or one explicitly named local chart."""
        state = self._validate(state)
        if owner not in (None, "A", "B") or (local and owner is None):
            raise StepRefused("local outward momentum requires one named owner")
        qs = [_credit(p.weight, p.p_r if local else p.p_x) for p in state.packets
              if owner is None or p.owner == owner]
        totals = (fsum(getattr(q, f.name) for q in qs) for f in fields(Posting))
        return LocalStock(*totals) if local else Posting(*totals)

    def encode(self, state):
        state = self._validate(state)
        record = _wire(state)
        return _json(dict(sha256=sha256(_json(record)).hexdigest(), record=record))

    def restore(self, data, *, expected_step):
        if type(expected_step) is not int or expected_step < 0:
            raise StepRefused("expected_step must be a nonnegative integer")
        if type(data) is not bytes:
            raise StepRefused("checkpoint must be canonical bytes")
        try:
            envelope = json.loads(data)
            record = envelope["record"]
            step = record["step"]
            if (type(step) is not int or step < 0 or type(record["history"]) is not list
                    or len(record["history"]) != step or record["identity"] != self.identity):
                raise StepRefused("invalid checkpoint header or identity")
            if step != expected_step:
                raise StepRefused("checkpoint step differs from expected_step")
            expected = self._reconstruct(step)
            if self.encode(expected) != data:
                raise StepRefused("checkpoint bytes or full history differ from launch")
            return expected
        except StepRefused:
            raise
        except (ValueError, TypeError, KeyError, OverflowError, RecursionError) as exc:
            raise StepRefused("malformed checkpoint") from exc
