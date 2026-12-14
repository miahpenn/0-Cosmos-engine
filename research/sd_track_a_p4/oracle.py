"""Off-centre instantaneous S/D projections. No engine imports or stepping."""
from dataclasses import dataclass, fields, replace
from math import sqrt, fsum, isfinite, pi
from typing import Optional

KINDS = ('held', 'free_s', 'cold_d', 'hot_d')
BETA = -0.04


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def finite(*xs):
    require(all(type(x) in (float, int) and isfinite(x) for x in xs), 'finite real required')


@dataclass(frozen=True)
class Point:
    # G=gamma_rr, H=gamma_theta_theta. Primes below are d/dr.
    G: float = 1.
    H: float = 1.
    lapse: float = 1.
    shift: float = 0.
    Pi: float = 0.
    phi_r: float = 0.
    u: float = 1.
    G_r: float = 0.
    H_r: float = 0.
    lapse_r: float = 0.
    shift_r: float = 0.
    K: float = 0.
    Aa: float = 0.

    def __post_init__(self):
        finite(*(getattr(self, f.name) for f in fields(self)))
        require(min(self.G, self.H, self.lapse, self.u) > 0, 'invalid off-centre metric or medium')
        finite(self.volume)
        require(self.volume > 0, 'zero shell measure')

    @property
    def volume(self):
        return sqrt(self.G)*self.H


@dataclass(frozen=True)
class Bin:
    kind: str
    N: float  # Eulerian number density, not a shell count
    p: float  # signed canonical p_r
    L2: float
    J: Optional[float] = None

    def __post_init__(self):
        require(self.kind in KINDS, 'unknown species')
        finite(self.N, self.p, self.L2)
        require(self.N > 0 and self.L2 >= 0, 'omit empty bins; nonnegative L squared')
        if self.kind == 'held':
            finite(self.J)
            require(self.J > 0, 'positive held action required')
        else:
            require(self.J is None, 'unexpected action')


def mass_charge(x, z, family=None):
    if z.kind == 'held':
        require(callable(family), 'missing qualified family')
        # Provider must enforce original support through the seam.
        require(.98 <= x.u <= 1.03 and (x.u <= 1.02 or 90.38 <= z.J <= 90.43),
                'unsupported held coordinates')
        m, _, eu, _ = family(z.J, x.u)
        finite(m, eu)
        require(m > 0, 'nonpositive held energy')
        return m, 2*BETA*x.u*eu/m
    if z.kind == 'free_s':
        return sqrt(1+3*x.u), BETA*(3*x.u/(1+3*x.u))
    return sqrt(2*x.u), BETA


def kinematics(x, z, family=None):
    m, b = mass_charge(x, z, family)
    er2, et2 = z.p**2/x.G, z.L2/x.H
    e = sqrt(m*m+er2+et2)
    speed = x.lapse*z.p/(x.G*e) - x.shift
    force = (-e*x.lapse_r + z.p*x.shift_r
             + x.lapse*(er2*x.G_r/x.G + et2*x.H_r/x.H)/(2*e)
             + x.lapse*b*m*m*x.phi_r/e)
    finite(m, b, e, speed, force)
    return m, b, e, speed, force


@dataclass(frozen=True)
class Moments:
    rest: float
    E: float
    Sr: float
    Pr: float
    Pt: float
    charge: float
    Fr: float  # orthonormal flux of radial pressure
    Ft: float  # orthonormal flux of each transverse pressure

    def __post_init__(self):
        finite(*(getattr(self, f.name) for f in fields(self)))

    @property
    def trace(self):
        return self.E-self.Pr-2*self.Pt

    def geometry(self):
        return dict(rho=self.E/(8*pi), j=self.Sr/(8*pi),
                    pr=self.Pr/(8*pi), pt=self.Pt/(8*pi))


def add(rows):
    rows = tuple(rows)
    return Moments(*(fsum(getattr(row, f.name) for row in rows) for f in fields(Moments)))


def project(x, bins, family=None, *, occupied=()):
    """Return per-species and total. occupied names the same material already owned elsewhere."""
    require(isinstance(x, Point), 'point required')
    owners = set(occupied)
    require(owners.issubset(KINDS), 'unknown owner')
    groups = {k: [] for k in KINDS}
    for z in bins:
        require(isinstance(z, Bin) and z.kind not in owners, 'bad bin or duplicate owner')
        m, b, e, _, _ = kinematics(x, z, family)
        vr = z.p/(sqrt(x.G)*e)
        pr = z.N*z.p*z.p/(x.G*e)
        pt = z.N*z.L2/(2*x.H*e)
        groups[z.kind].append(Moments(z.N*m, z.N*e, z.N*z.p, pr, pt,
                                      z.N*b*m*m/e, vr*pr, vr*pt))
    sectors = {k: add(v) for k, v in groups.items()}
    return sectors, add(sectors.values())


def sources(x, m):
    """Raw conservative terms. Geometry rates are isolated dark-sector contributions."""
    V, a, B = x.volume, x.lapse, x.shift
    Q = m.charge
    g = m.geometry()
    out = dict(
        energy_flux=V*(a*m.Sr/x.G-B*m.E),
        momentum_flux=V*(a*m.Pr-B*m.Sr),
        energy_geometry=V*(a*((x.K/3+x.Aa)*m.Pr+2*(x.K/3-x.Aa/2)*m.Pt)
                           -m.Sr*x.lapse_r/x.G),
        momentum_geometry=V*(-m.E*x.lapse_r+m.Sr*x.shift_r+
                             a*(m.Pr*x.G_r/x.G+2*m.Pt*x.H_r/x.H)/2),
        matter_energy=-V*a*Q*x.Pi, matter_momentum=V*a*Q*x.phi_r,
        Pi_forcing=a*Q, scalar_energy=V*x.Pi*(a*Q), scalar_momentum=-V*x.phi_r*(a*Q),
        K_rate=4*pi*a*(g['rho']+g['pr']+2*g['pt']),
        Aa_rate=-16*pi*a*(g['pr']-g['pt'])/3)
    finite(*out.values())
    return out


def face(x, left, right, family=None):
    """Manufactured face traces at one common metric. Return signed rates per bin.
    This does not reconstruct cell averages or integrate a conservation law.
    """
    result = []
    for side, bins in ((1, left), (-1, right)):
        for z in bins:
            m, _, e, speed, _ = kinematics(x, z, family)
            if side*speed <= 0:
                continue
            count = x.volume*z.N*speed
            row = (count, m*count, e*count, z.p*count)
            finite(*row)
            result.append((z, row))
    return tuple(result)


def shared_face_updates(transfers):
    """Same face and signed rate tuple on each side. No cell-volume division."""
    return tuple((z, tuple(-v for v in rates), rates) for z, rates in transfers)


def centre_partner(z):
    """Regular radial ghost partner. The zero-area origin has zero integrated flux."""
    require(z.L2 == 0, 'nonradial bins cannot cross the origin')
    return replace(z, p=-z.p)


def flat_shell(r0, r1, pressure):
    finite(r0, r1, pressure)
    require(0 <= r0 < r1 and pressure >= 0, 'invalid shell')
    return (r0*r0*pressure, r1*r1*pressure, 2*pressure*(r1-r0)*(r1+r0)/2)


def directions(n):
    """Gauss-Legendre weights normalized to one for a prescribed isotropic distribution."""
    if n == 2:
        pairs = [(1/sqrt(3), .5)]
    elif n == 3:
        return ((-sqrt(3/5), 5/18), (0., 4/9), (sqrt(3/5), 5/18))
    elif n == 4:
        pairs = [(sqrt((3+s*2*sqrt(6/5))/7), (18-s*sqrt(30))/72) for s in (-1, 1)]
    else:
        raise ValueError('unsupported angular rule')
    return tuple(sorted((sign*mu, w) for mu, w in pairs for sign in (-1, 1)))


def isotropic_hot(a, r, w, q, n):
    """One homogeneous, isotropic lift. Not a physical emission prescription."""
    finite(a, r, w, q)
    require(min(a, r, w) > 0 and q >= 0, 'invalid lift')
    return tuple(Bin('hot_d', w*weight/a**3, q*mu, r*r*q*q*(1-mu*mu))
                 for mu, weight in directions(n))
