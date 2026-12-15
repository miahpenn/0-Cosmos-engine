"""Research-only positive-weight characteristics on a frozen flat background.

Units are per unit solid angle. No engine imports, remap or boundary model.
Explicit midpoint advances the accepted state; cubic Hermite interpolants
using endpoint RHS values locate events. Step ownership is (t_left, t_right].
"""
from dataclasses import dataclass, replace
from math import copysign, fsum, isfinite, sqrt


@dataclass(frozen=True)
class Packet:
    id: int
    weight: float
    mass2: float
    l2: float
    r: float
    p: float

    def __post_init__(self):
        values = (self.weight, self.mass2, self.l2, self.r, self.p)
        if (not all(map(isfinite, values)) or
                min(self.weight, self.mass2, self.r) <= 0 or self.l2 < 0):
            raise ValueError("invalid packet")


@dataclass(frozen=True)
class Crossing:
    face: float
    t: float
    direction: int
    packet_id: int
    number: float
    rest: float
    energy: float
    momentum: float
    angular: float


@dataclass(frozen=True)
class Step:
    packet: Packet
    turn: tuple[float, float] | None
    crossings: tuple[Crossing, ...]
    impulse: tuple[float, ...]


def bisect(f, lo, hi):
    a, b = f(lo), f(hi)
    if a == 0:
        return lo
    if b == 0:
        return hi
    if (a < 0) == (b < 0):
        raise ValueError("unbracketed event")
    for _ in range(60):
        mid = (lo + hi) / 2
        if mid in (lo, hi):
            break
        c = f(mid)
        if c == 0:
            return mid
        if (c < 0) == (a < 0):
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


@dataclass(frozen=True)
class Cubic:
    y0: float
    y1: float
    d0: float
    d1: float

    def coefficients(self):
        delta = self.y1 - self.y0
        return self.d0, 3 * delta - 2 * self.d0 - self.d1, -2 * delta + self.d0 + self.d1

    def __call__(self, x):
        if x == 0:
            return self.y0
        if x == 1:
            return self.y1
        b, c, d = self.coefficients()
        return self.y0 + x * (b + x * (c + x * d))

    def extrema(self):
        c, b, a = self.coefficients()
        b, a = 2 * b, 3 * a
        if a == 0:
            roots = () if b == 0 else (-c / b,)
        else:
            disc = b * b - 4 * a * c
            if disc <= 0:  # stationary inflection does not split monotonicity
                return ()
            q = -(b + copysign(sqrt(disc), b)) / 2
            roots = (q / a, c / q)
        return tuple(sorted({x for x in roots if 0 < x < 1}))


def oriented_roots(radius, face):
    """Transverse crossings only, including double crossings within one step."""
    cuts = (0.0, *radius.extrema(), 1.0)
    result = []
    for lo, hi in zip(cuts, cuts[1:]):
        left, right = radius(lo) - face, radius(hi) - face
        if left * right < 0:
            x = bisect(lambda s: radius(s) - face, lo, hi)
            result.append((x, 1 if right > 0 else -1))
        elif hi == 1 and right == 0 and left != 0 and radius.d1 != 0:
            result.append((1.0, 1 if radius.d1 > 0 else -1))
    return tuple(result)


def hamiltonian(packet, r, p):
    if not isfinite(r) or r <= 0:
        raise ValueError("origin outside research domain")
    e = sqrt(packet.mass2 + p * p + packet.l2 / r**2)
    if not isfinite(e):
        raise ValueError("nonfinite Hamiltonian")
    return e


def rhs(packet, r, p):
    e = hamiltonian(packet, r, p)
    return p / e, packet.l2 / (e * r**3)


def advance(packet, t, dt, faces=()):
    """Advance one immutable packet and return its events and inside impulses.

    Face momentum is signed velocity direction times signed canonical p.
    The impulse is independent Simpson quadrature of physical force over
    inside segments, not a difference of momenta or a sum of crossing legs.
    """
    faces = tuple(faces)
    if (not isfinite(t) or not isfinite(dt) or dt <= 0 or
            any(not isfinite(f) or f <= 0 for f in faces) or
            tuple(sorted(set(faces))) != faces):
        raise ValueError("invalid time or faces")
    r, p = packet.r, packet.p
    a, b = rhs(packet, r, p)
    am, bm = rhs(packet, r + dt * a / 2, p + dt * b / 2)
    new = replace(packet, r=r + dt * am, p=p + dt * bm)
    ar, br = rhs(packet, new.r, new.p)
    rr = Cubic(r, new.r, dt * a, dt * ar)
    pp = Cubic(p, new.p, dt * b, dt * br)
    if any(rr(x) <= 0 for x in rr.extrema()):
        raise ValueError("interpolant reaches origin")
    # Physical p grows for L²>0. Refuse a nonmonotone event interpolant rather
    # than assume that a bracket contains only one turn.
    if packet.l2 > 0 and pp.extrema():
        raise ValueError("unresolved turn interpolant")
    turn = None
    if p < 0 <= new.p:
        x = bisect(pp, 0.0, 1.0)
        turn = (t + x * dt, rr(x))
    rows, impulses = [], []
    for face in faces:
        roots = oriented_roots(rr, face)
        for x, direction in roots:
            momentum = pp(x)
            if direction * momentum <= 0:
                raise ValueError("unresolved transverse crossing")
            signed = direction * packet.weight
            rows.append(Crossing(face, t + x * dt, direction, packet.id,
                                 signed, signed * sqrt(packet.mass2),
                                 signed * hamiltonian(packet, face, momentum),
                                 signed * momentum, signed * packet.l2))
        points = sorted({0.0, 1.0, *rr.extrema(), *(x for x, _ in roots)})
        pieces = []
        for lo, hi in zip(points, points[1:]):
            mid = (lo + hi) / 2
            if rr(mid) < face:
                f0, fm, f1 = (rhs(packet, rr(x), pp(x))[1] for x in (lo, mid, hi))
                pieces.append((hi - lo) * fsum((f0, 4 * fm, f1)) / 6)
        impulses.append(packet.weight * dt * fsum(pieces))
    return Step(new, turn, tuple(sorted(rows, key=lambda x: (x.t, x.face))),
                tuple(impulses))
