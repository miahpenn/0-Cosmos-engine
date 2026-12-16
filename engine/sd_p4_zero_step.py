"""Explicit P4 frozen-slice adapter; no stepper, transitions, or registration.

Bins are Eulerian number densities with canonical radial and angular momenta.
Only free S and resolved D are admitted. The manufactured witness must have no
legacy S/D fields or dark-matter fluid; arbitrary mixed ownership, held-body
locality, reflecting-wall transport and actual time evolution are refused.
"""
from dataclasses import dataclass, replace
from math import fsum, isfinite, sqrt
import numpy as np

from .model_constants import KAPPA


@dataclass(frozen=True)
class Stream:
    cell: int
    stream_id: str
    species: str
    number: float
    p_r: float
    L2: float


@dataclass(frozen=True)
class FaceLeg:
    face: int
    donor: int
    receiver: int | None  # None is the explicit exterior sink.
    stream_id: str
    species: str
    coordinate_speed: float
    donor_delta: tuple
    receiver_delta: tuple


@dataclass(frozen=True)
class OpenInflowRefusal:
    face: int
    cell: int
    stream_id: str
    species: str
    coordinate_speed: float


@dataclass(frozen=True)
class ExchangeLeg:
    cell: int
    stream_id: str
    matter_energy: float
    matter_momentum: float
    scalar_energy: float
    scalar_momentum: float


def _require_wall_aliases(grid, geometry):
    from .lattice_wall import is_lattice_wall

    if not is_lattice_wall(grid) or grid.tensor_fields is None:
        raise ValueError("P4 bound wall source requires bound lattice-wall tensors")
    for name in ("a", "b", "Aa", "Lambda"):
        if getattr(grid.tensor_fields, name) is not getattr(geometry, name):
            raise ValueError(f"P4 bound wall source has a stale tensor reference: {name}")


@dataclass(frozen=True)
class _FrozenSource:
    grid: object
    geometry: object
    fields: object
    matter: object
    state_signature: tuple
    projection: tuple
    charge: tuple
    guarded_wall: bool = False

    def _check(self, grid, geometry, fields, matter=None):
        if (self.grid is not grid or self.geometry is not geometry or
                self.fields is not fields or
                (matter is not None and self.matter is not matter) or
                self.state_signature != _signature(grid, geometry, fields, self.matter)):
            raise ValueError("P4 source belongs to a different frozen slice")
        if self.guarded_wall:
            _require_wall_aliases(grid, geometry)

    def stress(self, grid, geometry, fields, matter):
        self._check(grid, geometry, fields, matter)
        return {k: np.asarray(v) for k, v in self.projection}

    def scalar_charge(self, grid, geometry, fields, rho_dm):
        self._check(grid, geometry, fields)
        if rho_dm is not None and np.any(np.asarray(rho_dm) != 0):
            raise ValueError("P4 and legacy scalar charge overlap")
        return np.asarray(self.charge)


def _signature(grid, geometry, fields, matter):
    slices = [grid.centers]
    slices += [getattr(geometry, k) for k in ("a","b","X","alpha","beta","Aa","K","Lambda","B")]
    slices += [getattr(fields, k) for k in ("S","PS","D","PD","phi","Pi")]
    for species in (matter.dark_matter, matter.baryons, matter.radiation, matter.charged_dust):
        slices += [None] if species is None else [
            getattr(species, k) for k in ("rest","energy_t","momentum_r")]
    return tuple(None if x is None else (np.shape(x), np.asarray(x).dtype.str,
                 np.asarray(x).tobytes()) for x in slices)


def _values(grid, geometry, fields, matter):
    r = np.asarray(grid.centers, dtype=float)
    if r.ndim != 1 or r.size < 3 or not np.all(np.isfinite(r)) or r[0] <= 0 or np.any(np.diff(r) <= 0):
        raise ValueError("P4 requires an ordered positive radial cell grid")
    def array(x):
        a = np.asarray(x, dtype=float)
        if a.shape != r.shape or not np.all(np.isfinite(a)):
            raise ValueError("P4 invalid slice values or shape")
        return a
    a,b,X,lapse,shift = map(array,(geometry.a,geometry.b,geometry.X,geometry.alpha,geometry.beta))
    if any(np.any(x <= 0) for x in (a,b,X,lapse)):
        raise ValueError("P4 nonpositive metric or lapse")
    legacy = matter.dark_matter
    if any(np.any(array(x) != 0) for x in
           (legacy.rest,legacy.energy_t,legacy.momentum_r,fields.S,fields.PS,fields.D,fields.PD)):
        raise ValueError("P4 refuses overlapping legacy S/D owners")
    G,H = a/X**2, b*r**2/X**2
    return r,G,H,lapse,shift,array(fields.phi),array(fields.Pi)


def _mass(species, u, beta):
    if not isfinite(u) or u <= 0:
        raise ValueError("P4 u out of domain")
    if species == "free_s":
        return sqrt(1+3*u), beta*(3*u/(1+3*u))
    if species == "d":
        return sqrt(2*u), beta
    raise ValueError("P4 unsupported species")


def _stream_kinematics(s, G, H, u, beta):
    m,b = _mass(s.species, u, beta)
    eps = sqrt(m*m+s.p_r*s.p_r/G+s.L2/H)
    return m,b,eps



@dataclass(frozen=True)
class RadialForce:
    """Signed coordinate-time terms in dp_r/dt, before density weighting."""
    lapse: float
    shift: float
    radial_metric: float
    angular_metric: float
    scalar: float

    @property
    def total(self):
        return fsum((self.lapse,self.shift,self.radial_metric,self.angular_metric,self.scalar))


def radial_force(stream, *, G, H, alpha, u, beta, dr_alpha, dr_shift, dr_G, dr_H, dr_phi):
    """Hamiltonian force probe at a frozen point, not a state update."""
    values = (G,H,alpha,u,beta,dr_alpha,dr_shift,dr_G,dr_H,dr_phi)
    if (type(stream) is not Stream or any(isinstance(x, bool) or not isfinite(x) for x in values)
            or min(G,H,alpha,u) <= 0 or not isfinite(stream.p_r)
            or not isfinite(stream.L2) or stream.L2 < 0):
        raise ValueError("P4 invalid radial force point or stream")
    m,b,eps = _stream_kinematics(stream,G,H,u,beta)
    p = stream.p_r
    result = RadialForce(-eps*dr_alpha,p*dr_shift,
                         alpha*p*p*dr_G/(2*eps*G*G),
                         alpha*stream.L2*dr_H/(2*eps*H*H),
                         alpha*b*m*m*dr_phi/eps)
    if not all(isfinite(x) for x in vars(result).values()) or not isfinite(result.total):
        raise ValueError("P4 nonfinite radial force")
    return result


def _interior_face(grid, geometry, phi, face):
    """Use the legacy fluid face radius and primary metric interpolation."""
    from .valencia import spherical_metric_from_bssn

    left, right = face-1, face
    def mean(values):
        return 0.5*(float(values[left])+float(values[right]))
    metric = spherical_metric_from_bssn(
        mean(grid.centers),*(mean(getattr(geometry,k)) for k in ("a","b","X","alpha","beta"))
    )
    return metric,mean(phi)


def _face_trace(by_cell, stream, direction, *, centre_ghost=False):
    """Limit N and p_r on the same stream; carry L² unchanged."""
    from .matter_system import _minmod

    i = stream.cell
    left,right = (by_cell.get(cell,{}).get(stream.stream_id) for cell in (i-1,i+1))
    if i == 0 and centre_ghost:
        # Slope ghost only. It is not a particle crossing, reservoir or owner.
        left = replace(stream,cell=-1,p_r=-stream.p_r)
    for other in (left,right):
        if other is not None and other.species != stream.species:
            raise ValueError("P4 face stencil changes species for the same stream")
    if left is None or right is None:
        return stream

    def limited(name):
        lo,mid,hi = (getattr(s,name) for s in (left,stream,right))
        return mid+0.5*direction*_minmod(mid-lo,hi-mid)

    return replace(stream,number=limited("number"),p_r=limited("p_r"))


def _prepare(grid, geometry, fields, matter, streams, faces, beta, *,
             centre_open=False, guarded_wall=False):
    from .lattice_wall import is_lattice_wall
    from .valencia import spherical_metric_from_bssn

    if type(centre_open) is not bool:
        raise ValueError("P4 centre_open must be boolean")
    if centre_open and is_lattice_wall(grid):
        raise ValueError("P4 open edge is incompatible with the reflecting lattice wall")
    if guarded_wall:
        _require_wall_aliases(grid, geometry)
        if matter.charged_dust is not None:
            raise ValueError("P4 bound wall source does not accept charged dust")
        if faces:
            raise ValueError("P4 bound wall source does not post faces")
    r,G,H,a,B,phi,Pi = _values(grid, geometry, fields, matter)
    ncell = len(r)
    if centre_open and not np.allclose(r,(np.arange(ncell)+0.5)*(r[1]-r[0]),rtol=1e-12,atol=0.0):
        raise ValueError("P4 centre/open edge requires a uniform grid centred on r=0")
    if isinstance(beta, bool) or not isfinite(beta):
        raise ValueError("P4 beta must be finite")
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        u = np.exp(-2*beta*phi)
        grad = np.asarray(grid.cell_derivative_fourth(phi, parity=1) if
                          hasattr(grid,"cell_derivative_fourth") else grid.d1(phi,1))
        if grad.shape != r.shape or not np.all(np.isfinite(grad)):
            raise ValueError("P4 invalid scalar gradient")
        moments = np.zeros((5,r.size))
        by_cell = {}
        seen = set()
        exchanges = []
        for s in streams:
            if (type(s) is not Stream or type(s.cell) is not int or not
                    ((0 <= s.cell < ncell) if centre_open else (0 < s.cell < ncell-1)) or
                    not isinstance(s.stream_id,str) or not s.stream_id or
                    not all(not isinstance(x,bool) and isfinite(x) for x in (s.number,s.p_r,s.L2)) or
                    s.number <= 0 or s.L2 < 0):
                raise ValueError("P4 invalid bin or unsupported centre/edge cell")
            i = s.cell
            key = (i,s.stream_id)
            if key in seen:
                raise ValueError("P4 duplicate stream/exchange owner")
            seen.add(key)
            by_cell.setdefault(i,{})[s.stream_id] = s
            m,b,eps = _stream_kinematics(s,G[i],H[i],u[i],beta)
            c = b*s.number*m*m/eps
            moments[:,i] += (s.number*eps,s.number*s.p_r,s.number*s.p_r**2/(G[i]*eps),
                            s.number*s.L2/(2*H[i]*eps), c)
            lapse_volume = a[i]*sqrt(G[i])*H[i]
            e,pr = -lapse_volume*c*Pi[i], lapse_volume*c*grad[i]
            exchanges.append(ExchangeLeg(i,s.stream_id,e,pr,-e,-pr))

        submitted = set()
        transfers = []
        blocked = []
        for face in faces:
            if type(face) is not int or not (
                    (0 <= face <= ncell) if centre_open else (1 < face < ncell-1)):
                raise ValueError("P4 unsupported centre or boundary face")
            if face in submitted:
                raise ValueError("P4 duplicate face")
            submitted.add(face)
            if face == 0:
                # Origin has zero area. Never evaluate a metric at H=0 or move
                # a radial/angular bin through the origin in this zero-step probe.
                continue
            l,h = face-1,face
            is_open = face == ncell
            if is_open:
                metric = spherical_metric_from_bssn(
                    float(r[-1]+0.5*(r[1]-r[0])),
                    *(float(getattr(geometry,k)[-1]) for k in ("a","b","X","alpha","beta")),
                )
                phif = float(phi[-1])
            else:
                metric,phif = _interior_face(grid,geometry,phi,face)
            gf,hf,af,bf = metric.gamma_rr,metric.gamma_thth,metric.alpha,metric.beta
            volume = metric.sqrt_gamma
            uf = np.exp(-2*beta*phif)
            directions = ((l,None,1),) if is_open else ((l,h,1),(h,l,-1))
            for donor,receiver,direction in directions:
                for s in by_cell.get(donor,{}).values():
                    trace = _face_trace(by_cell,s,direction,centre_ghost=centre_open)
                    m,_,eps = _stream_kinematics(trace,gf,hf,uf,beta)
                    speed = af*trace.p_r/(gf*eps)-bf
                    if direction*speed <= 0:
                        if is_open and speed < 0:
                            blocked.append(OpenInflowRefusal(face,donor,s.stream_id,s.species,speed))
                        continue
                    n = direction*volume*speed*trace.number
                    delta = (n,m*n,eps*n,trace.p_r*n)
                    if not all(isfinite(x) for x in delta):
                        raise ValueError("P4 nonfinite face rate")
                    transfers.append(FaceLeg(face,donor,receiver,s.stream_id,s.species,speed,
                                             tuple(-x for x in delta),delta))
        if not np.all(np.isfinite(moments)) or not all(
                isfinite(x) for row in exchanges for x in (row.matter_energy,row.matter_momentum)):
            raise ValueError("P4 nonfinite projected source")
        source = _FrozenSource(grid,geometry,fields,matter,_signature(grid,geometry,fields,matter),
                               tuple((k,tuple(row/KAPPA)) for k,row in
                                     zip(("rho","j","pr","pt"),moments[:4],strict=True)),
                               tuple(moments[4]), guarded_wall=guarded_wall)
        return source,tuple(transfers),tuple(exchanges),tuple(blocked)


def prepare_bound_wall_source(grid, geometry, fields, matter, streams, *,
                              beta=-0.04, enabled=False):
    """Read-only wall source and signed exchange legs; never install or evolve.

    The caller must supply a concrete tuple of streams and bind the grid to
    this exact geometry before minting the token. Equal-valued tensor
    replacements require an explicit rebind and fresh token. No material
    faces are evaluated.
    """
    if enabled is not True:
        raise ValueError("explicit P4 bound wall source opt-in required")
    if type(streams) is not tuple:
        raise TypeError("P4 bound wall source requires a concrete tuple of streams")
    source, _, exchanges, _ = _prepare(
        grid, geometry, fields, matter, streams, (), beta, guarded_wall=True
    )
    _require_wall_aliases(grid, geometry)
    return source, exchanges


def evaluate(grid, geometry, fields, matter, streams, *, faces=(), beta=-0.04, lambda_m=2.0, centre_open=False):
    """Return a complete observation or raise. No state or ledger is published in place."""
    from . import v55_matter
    from .scalar_system import scalar_rhs_arrays
    from .v55_pirk_adapter import geometry_stage_terms

    source,fluxes,exchanges,blocked = _prepare(
        grid,geometry,fields,matter,streams,faces,beta,centre_open=centre_open)
    projection = v55_matter.total_matter_projection(
        grid,geometry,fields,matter,p4_zero_step=source)
    scalar = scalar_rhs_arrays(grid,geometry,fields,p4_zero_step=source)
    geometry_terms = geometry_stage_terms(
        grid,geometry,fields,matter,lambda_m=lambda_m,p4_zero_step=source)
    return dict(projection=projection,scalar=scalar,geometry=geometry_terms,
                faces=fluxes,exchanges=exchanges,blocked_open=blocked)
