"""Opt-in characteristics on a static piecewise-affine flat u profile.

Exact affine-segment evolution up to binary square-root roundoff. Resolved
radial D and already-free S only. No material boundary, release, or live
feedback; the prescribed background supplies momentum but not energy.
Each seed is a unit characteristic; extensive weights belong to a later
roster/consumer. Force impulses are per characteristic.
"""
from bisect import bisect_left
from dataclasses import dataclass, fields, is_dataclass
from fractions import Fraction
from hashlib import sha256
import json
from math import isfinite, sqrt
from pathlib import Path

_MODEL = "p4-flat-affine-gradient-v1"
_MAX_EVENTS = 4096
_MAX_STEPS = 100_000


class StepRefused(ValueError):
    """This isolated route refused; accepted state is immutable."""


def _q(v):
    if type(v) not in (int, float, Fraction) or (type(v) is float and not isfinite(v)):
        raise StepRefused("expected a finite numeric operand")
    return Fraction(v)


def _f(v):
    try:
        f = float(v)
    except OverflowError as exc:
        raise StepRefused("unsupported floating range") from exc
    if not isfinite(f) or (v and not f):
        raise StepRefused("unsupported floating range")
    return f


def _wire(v):
    if type(v) is Fraction:
        return [v.numerator, v.denominator]
    if type(v) is tuple:
        return [_wire(x) for x in v]
    if is_dataclass(v):
        return {f.name: _wire(getattr(v, f.name)) for f in fields(v)}
    if type(v) in (str, int, float):
        return v
    raise StepRefused("invalid record type")


def _json(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _source():
    try:
        return sha256(Path(__file__).read_bytes()).hexdigest()
    except OSError as exc:
        raise StepRefused("bound source unavailable") from exc


def _same_types(a, b):
    if type(a) is not type(b):
        return False
    if type(b) is tuple:
        return len(a) == len(b) and all(_same_types(x, y) for x, y in zip(a, b, strict=True))
    if is_dataclass(b):
        return all(_same_types(getattr(a, f.name), getattr(b, f.name)) for f in fields(b))
    return True


@dataclass(frozen=True, slots=True)
class Seed:
    packet_id: str
    species: str
    x: Fraction | float
    p: Fraction | float


@dataclass(frozen=True, slots=True)
class GradientEvent:
    time: Fraction
    packet_id: str
    kind: str
    x: Fraction
    p: float
    segment: int
    force_impulse: float  # Cumulative integral through arrival.


@dataclass(frozen=True, slots=True)
class Packet:
    packet_id: str
    species: str
    x: Fraction
    p: float
    energy: float
    force_impulse: float
    segment: int


@dataclass(frozen=True, slots=True)
class GradientState:
    identity: str
    step: int
    time: Fraction
    packets: tuple[Packet, ...]
    history: tuple[tuple[GradientEvent, ...], ...]


@dataclass(frozen=True, slots=True, init=False)
class FrozenGradientStepper:
    """Bind a profile, roster and dt, with exact-step deterministic restart."""

    _xs: tuple[Fraction, ...]
    _us: tuple[Fraction, ...]
    _slopes: tuple[Fraction, ...]
    _seeds: tuple[Seed, ...]
    _dt: Fraction
    _source_sha: str
    identity: str

    def __init__(self, profile, seeds, *, dt, enabled=False):
        if enabled is not True:
            raise StepRefused("gradient route requires explicit opt-in")
        dt = _q(dt)
        if dt <= 0:
            raise StepRefused("step duration must be positive")
        try:
            knots = tuple((_q(x), _q(u)) for x, u in profile)
            xs, us = zip(*knots, strict=True)
        except (TypeError, ValueError) as exc:
            raise StepRefused("expected ordered (x,u) knots") from exc
        if len(xs) < 2 or any(b <= a for a, b in zip(xs, xs[1:])) or any(u <= 0 for u in us):
            raise StepRefused("expected strictly increasing knots and positive u")
        for z in (*xs, *us):
            _f(z)
        slopes = tuple((us[i + 1] - us[i]) / (xs[i + 1] - xs[i]) for i in range(len(xs) - 1))
        roster, ids = [], set()
        for s in seeds:
            if (type(s) is not Seed or type(s.packet_id) is not str or not s.packet_id
                    or type(s.species) is not str or s.species not in ("D", "free_S")
                    or s.packet_id in ids):
                raise StepRefused("invalid species or duplicate/invalid packet ID")
            x, p = _q(s.x), _q(s.p)
            if not xs[0] < x < xs[-1]:
                raise StepRefused("seed outside the supported open profile")
            if p == 0 and x in xs:
                raise StepRefused("ambiguous zero-speed profile knot")
            _f(p)
            ids.add(s.packet_id)
            roster.append(Seed(s.packet_id, s.species, x, p))
        roster = tuple(sorted(roster, key=lambda s: s.packet_id))
        source = _source()
        ident = sha256(_json(dict(model=_MODEL, source=source, knots=_wire(knots),
                                  roster=_wire(roster), dt=_wire(dt),
                                  limits=[_MAX_EVENTS, _MAX_STEPS]))).hexdigest()
        for attr, value in (("_xs", xs), ("_us", us), ("_slopes", slopes), ("_seeds", roster),
                            ("_dt", dt), ("_source_sha", source), ("identity", ident)):
            object.__setattr__(self, attr, value)

    def _trace(self, seed, end):
        xs, us = self._xs, self._us
        x, p = seed.x, _f(seed.p)
        j = bisect_left(xs, x)
        i = j if xs[j] == x and p > 0 else j - 1
        a, b = (0, 2) if seed.species == "D" else (1, 3)
        e2 = seed.p**2 + a + b * (us[i] + self._slopes[i] * (x - xs[i]))
        energy = sqrt(_f(e2))
        e = Fraction(energy)
        t, impulse = Fraction(0), Fraction(0)
        events = []
        while t < end:
            g = b * self._slopes[i]
            force = -g / (2 * e)
            # At an interior turn p stays zero; subsequent motion follows force.
            direction = (p > 0) - (p < 0) if p else (force > 0) - (force < 0)
            if direction == 0:
                break
            face = i + (direction > 0)
            cut = xs[face]
            p2 = e2 - (a + b * us[face])
            if p2 < 0:
                if g == 0:
                    raise StepRefused("inconsistent affine turn")
                cut = xs[i] + (e2 - a - b * us[i]) / g
                if not min(x, xs[face]) < cut < max(x, xs[face]):
                    raise StepRefused("unresolved affine turn")
                p_cut, kind = 0.0, "turn"
            elif p2 == 0:
                p_cut, kind = 0.0, "zero-knot"
            else:
                p_cut = direction * sqrt(_f(p2))
                kind = "outer" if face in (0, len(xs) - 1) else "knot"
            # Per-segment motion is monotone through the chosen event. The
            # endpoint root uses exact rationals of the two binary momenta.
            denom = Fraction(abs(p)) + Fraction(abs(p_cut))
            if denom <= 0 or x == cut:
                raise StepRefused("non-progressing affine event")
            duration = 2 * e * abs(cut - x) / denom
            if end - t < duration:
                h = end - t
                x += (Fraction(p) + force * h / 2) * h / e
                if not xs[i] < x < xs[i + 1]:
                    raise StepRefused("unresolved near-knot arithmetic")
                p = _f(Fraction(p) + force * h)
                impulse += force * h
                break
            t += duration
            impulse += force * duration
            if kind == "zero-knot":
                raise StepRefused("ambiguous zero-speed profile knot")
            if kind == "outer":
                raise StepRefused("unsupported outer profile endpoint")
            x, p = cut, p_cut
            if kind == "knot":
                i += direction
            if len(events) == _MAX_EVENTS:
                raise StepRefused("diagnostic event budget exceeded")
            events.append(GradientEvent(t, seed.packet_id, kind, x, p, i, _f(impulse)))
        return Packet(seed.packet_id, seed.species, x, p, energy, _f(impulse), i), events

    def _state(self, step):
        if type(step) is not int or not 0 <= step <= _MAX_STEPS:
            raise StepRefused("unsupported step index")
        end = step * self._dt
        packets, events = [], {}
        for s in self._seeds:
            p, path = self._trace(s, end)
            packets.append(p)
            for e in path:
                q = e.time / self._dt
                events.setdefault((q.numerator - 1) // q.denominator, []).append(e)
        history = tuple(tuple(sorted(events.get(k, ()), key=lambda e: (e.time, e.packet_id)))
                        for k in range(step))
        return GradientState(self.identity, step, end, tuple(packets), history)

    def _require_source(self):
        if _source() != self._source_sha:
            raise StepRefused("bound source changed")

    def _validate(self, state):
        if (type(state) is not GradientState or state.identity != self.identity
                or type(state.step) is not int or type(state.history) is not tuple
                or len(state.history) != state.step):
            raise StepRefused("state header or identity mismatch")
        self._require_source()
        wanted = self._state(state.step)
        if not _same_types(state, wanted) or _json(_wire(state)) != _json(_wire(wanted)):
            raise StepRefused("state or full event history differs from launch")
        return wanted

    def initial(self):
        self._require_source()
        return self._state(0)

    def step(self, state, *, veto=None):
        before = self._validate(state)
        staged = self._state(before.step + 1)
        if veto is not None:
            result = veto(staged)
            self._require_source()
            if result is not None:
                raise StepRefused("late veto; no packet or event changed")
        return staged

    def encode(self, state):
        record = _wire(self._validate(state))
        return _json(dict(record=record, sha256=sha256(_json(record)).hexdigest()))

    def restore(self, data, *, expected_step):
        if type(expected_step) is not int or not 0 <= expected_step <= _MAX_STEPS:
            raise StepRefused("expected_step must be a supported nonnegative integer")
        if type(data) is not bytes:
            raise StepRefused("expected canonical checkpoint bytes")
        q = self._state(expected_step)
        if self.encode(q) != data:
            raise StepRefused("checkpoint identity, requested step or history mismatch")
        return q
