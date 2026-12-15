"""Unqualified #670 follow-on: opt-in, independent midpoint harness, not PIRK."""
from copy import deepcopy
from dataclasses import dataclass, replace
from math import exp, floor, fsum, isfinite, sqrt, ulp

import numpy as np

from engine import production_kernel as native
from engine import v55_pirk_adapter as adapter
from engine.lattice_wall import is_lattice_wall
from engine.model_constants import BETA_DM, KAPPA
from engine.scalar_system import cosmos_potential, scalar_rhs_arrays
from engine.sd_p4_zero_step import Stream, _mass, _prepare
from engine.stress_energy import assemble_total_stress_energy
from engine.v55_matter import V55MatterState, metric_slice_from_q
from engine.matter_system import validate_species_admissibility


@dataclass(frozen=True)
class Packet:
    ident: str
    species: str                        # d or free_s, never a held population
    w: float                            # extensive count / solid angle
    r: float
    p: float                            # canonical radial momentum
    cell: int                           # transport owner; not a deposit multiplier


class Refused(ValueError):
    pass


GEOM = ("a", "b", "X", "Aa", "K", "Lambda")
SCALAR = ("S", "PS", "D", "PD", "phi", "Pi")
ENERGY_LIMIT = 2e-8                     # absolute per solid angle; frozen before any run
EXCHANGE_LIMIT = 2e-14                  # absolute per solid angle, per species
NODE_LIMIT = 1e-12                      # absolute native Pi-rate units
FEEDBACK_MIN = 1e-11                    # absolute rate and source discriminators
CONTROLS = ("X2", "release", "return", "cooling")


def _volume(grid, q):
    i = np.arange(grid.n, dtype=float)
    return grid.dr**3 * (3*i*(i+1)+1)/3 * np.sqrt(q.a)*q.b/q.X**3


def _support(grid, z):
    k = floor(z.r / grid.dr - 0.5)
    if not 1 <= k < grid.n-3:
        raise Refused("particle stencil touches a reserved shell")
    a = (z.r-grid.centers[k])/grid.dr
    if not 0 <= a < 1:
        raise Refused("unsupported particle fraction")
    return ((k, 1-a, -1/grid.dr), (k+1, a, 1/grid.dr))


def _source(s, packets):
    g, q, f, m = s.grid, s.geometry, s.scalars, s.matter
    volumes = _volume(g, q)
    rows = [Stream(i, z.ident, z.species, z.w*a/volumes[i], z.p, 0.)
            for z in packets for i, a, _ in _support(g, z) if a > 0.]
    src, faces, legs, refused = _prepare(g, q, f, m, rows, (), BETA_DM, centre_open=True)
    if faces or refused or len(legs) != len(rows):
        raise Refused("source/transport ownership mismatch")
    return src, volumes, tuple(rows), legs


def _particle(s, z):
    # Interpolate nodal Hamiltonians, not independently interpolated forces.
    # This makes the phi derivative adjoint to the very same source weights.
    H, v, force, charge = [], [], [], []
    q, f = s.geometry, s.scalars
    for i, a, d in _support(s.grid, z):
        G = q.a[i]/q.X[i]**2
        m, b = _mass(z.species, exp(-2*BETA_DM*f.phi[i]), BETA_DM)
        eps = sqrt(m*m+z.p*z.p/G)
        h = q.alpha[i]*eps             # beta=0 in this harness
        H.append(a*h)
        v.append(a*q.alpha[i]*z.p/(G*eps))
        force.append(-d*h)
        charge.append((i, z.w*a*b*m*m/eps))
    return fsum(H), fsum(v), fsum(force), tuple(charge)


def _diagnose(s, src, kdot):
    g,q,f,m = s.grid,s.geometry,s.scalars,s.matter
    stress = assemble_total_stress_energy(g,q,f,m,p4_zero_step=src)
    raw = adapter.geometry_constraints(g,q)
    G = q.a/q.X**2
    d = g.cell_derivative_fourth
    c = -.5*d(q.a,parity=1)/q.a + d(q.b,parity=1)/q.b - d(q.X,parity=1)/q.X + 2/g.centers
    Q = 1.5*q.Aa**2+q.K**2/3+4*np.pi*(stress.rho+stress.pr+2*stress.pt)
    # Native CMC rows with an even centre ghost and last-centre normalization.
    alpha = q.alpha
    left = np.concatenate((alpha[:1],alpha[:-2]))
    mdr = (alpha[1:]-left)/(2*g.dr)
    mdrr = (alpha[1:]-2*alpha[:-1]+left)/g.dr**2
    lap_error = (mdrr+c[:-1]*mdr)/G[:-1]-Q[:-1]*alpha[:-1]+kdot
    out = dict(lapse=max(float(np.max(np.abs(lap_error))),abs(float(alpha[-1])-1)),
               hamiltonian=float(np.max(np.abs(raw["hamiltonian"]-16*np.pi*stress.rho))),
               momentum=float(np.max(np.abs(raw["momentum"]-8*np.pi*stress.j))))
    if not all(isfinite(v) for v in out.values()) or out["lapse"]>2e-12:
        raise Refused(f"invalid CMC solve or constraints: {out}")
    return out


def _gravity_binding(s, src):
    return src


def _condition(k, s, packets, *, compare_gravity=False):
    # Boundary and CMC writers get new source bindings to exact stage bytes.
    # Mutate only this trial; never reuse a pre-write token.
    g, q, r, m = s.grid, s.geometry, s.scalars, s.matter
    src = _source(s, packets)[0]
    k._apply_outer_light_boundary(g, q, r, m, p4_zero_step=src)
    ablated = None
    if compare_gravity:
        # Only the comparison copy omits packet stress. The boundary Aa and
        # incoming lapse/fields/matter are identical before either CMC solve.
        ablated = replace(s, geometry=q.copy())
        aq = ablated.geometry
        empty = _source(ablated, ())[0]
        aq.alpha[:] = k._solve_lapse_for_state(g, aq, r, m, None, p4_zero_step=empty)[0]
    src = _source(s, packets)[0]
    alpha, kd = k._solve_lapse_for_state(g, q, r, m, None, p4_zero_step=_gravity_binding(s,src))
    q.alpha[:] = alpha
    q.assert_finite_positive()
    validate_species_admissibility(metric_slice_from_q(g, q), m.radiation,
                                   native.Species.RADIATION, stage="P4-trial")
    binding = _source(s, packets)
    return kd, binding, ablated


def _rates(k, s, z, src):
    q, g = s.geometry, s.grid
    f, matter, _ = k._rhs(s, p4_zero_step=src)
    r = k._geometry_stage_terms(g, q, s.scalars, s.matter, None, p4_zero_step=_gravity_binding(s,src))
    geom = dict(r["explicit"])
    for key in ("Aa", "K"):
        geom[key] = r["primary_l2"][key] + r["primary_l3"][key]
    geom["Lambda"] = r["lambda_l2"] + r["lambda_l3"]
    p = tuple(_particle(s, row)[1:3] for row in z)
    return geom, f, matter, p


def _trial(k, s, packets, h, rates):
    d, f, ordinary, pq = rates
    q = s.geometry.copy()
    for name in GEOM:
        getattr(q, name)[:] += h*d[name]
    fields = native.ScalarFields(*(getattr(s.scalars, name)+h*getattr(f, name)
                                   for name in SCALAR))
    matter = V55MatterState(deepcopy(s.matter.dark_matter), *(
        k._add_matter(getattr(s.matter, name), ordinary[name], h)
        for name in ("baryons", "radiation")))
    moved = []
    for z, (v, a) in zip(packets, pq, strict=True):
        x = z.r+h*v
        cell = floor(x/s.grid.dr)
        if abs(cell-z.cell) > 1 or not 1 <= cell <= s.grid.n-3:
            raise Refused("nonlocal or guard crossing")
        moved.append(replace(z, r=x, p=z.p+h*a, cell=cell))
    return replace(s, geometry=q, scalars=fields, matter=matter, t=s.t+h), tuple(moved)


def _energies(s, z):
    q, f, g = s.geometry, s.scalars, s.grid
    G = q.a/q.X**2
    d = g.cell_derivative_fourth(f.phi, parity=1)
    energies = {key: fsum(row.w*_particle(s, row)[0] for row in z if row.species == key)/KAPPA
                for key in ("d", "free_s")}
    energies["phi"] = fsum(q.alpha*_volume(g,q) * (
        (f.Pi**2+d**2/G)/2 + cosmos_potential(f.phi))/KAPPA)
    return energies


def _exchange_oracle(s, packets, h):
    """Independent node weights and d(m²)/dphi, no _support/_mass/_particle."""
    q,f,g = s.geometry,s.scalars,s.grid
    expected = {}
    owned = {}
    for z in packets:
        for i,r in enumerate(g.centers):
            w = z.w*max(0.,1-abs(z.r-float(r))/g.dr)
            if not w:
                continue
            if i in owned and owned[i]!=z.species:
                raise Refused("cannot independently attribute overlapping scalar species")
            owned[i] = z.species
            u = exp(-2*BETA_DM*f.phi[i])
            # Physical lookup stated separately from the production mass helper.
            m2, dm2 = ((2*u,-4*BETA_DM*u) if z.species=="d" else
                       (1+3*u,-6*BETA_DM*u))
            eps = sqrt(m2+z.p*z.p*q.X[i]**2/q.a[i])
            charge = -w*dm2/(2*eps)
            target = -h*q.alpha[i]**2*f.Pi[i]*charge/KAPPA
            expected[i,z.ident] = (z.species,w,charge,target)
    return expected,owned


def _ledger(s0, z0, sm, zm, s1, z1, h, binding, midpoint_rhs):
    q, f, g = sm.geometry, sm.scalars, sm.grid
    token, V, rows, legs = binding   # actual immutable data carried out of conditioning
    delta_pi = midpoint_rhs.Pi - scalar_rhs_arrays(g,q,f).Pi
    expected,owned = _exchange_oracle(sm,zm,h)
    E = {"d": [], "free_s": []}
    M = {"d": [], "free_s": []}
    projected = np.zeros(g.n)
    if len(legs)!=len(rows) or len(rows)!=len(expected):
        raise Refused("material leg missing or duplicated")
    for row, leg in zip(rows,legs,strict=True):
        key = row.cell,row.stream_id
        if key!=(leg.cell,leg.stream_id) or key not in expected:
            raise Refused("material leg identity")
        species,w,charge,target = expected.pop(key)
        i = row.cell
        if row.species!=species or abs(row.number*V[i]-w)>16*ulp(w):
            raise Refused("independent deposited weight mismatch")
        centre_measure = sqrt(q.a[i])*q.b[i]*g.centers[i]**2/q.X[i]**3
        actual = h*q.alpha[i]*leg.matter_energy*V[i]/(centre_measure*KAPPA)
        if not isfinite(actual) or abs(actual-target)>EXCHANGE_LIMIT:
            raise Refused("independent material energy leg mismatch")
        M[species].append(actual)
        E[species].append(target)
        projected[i] += q.alpha[i]*charge/V[i]
    if expected or not np.all(np.isfinite(delta_pi)) or np.max(np.abs(delta_pi-projected))>NODE_LIMIT:
        raise Refused("independent scalar energy leg mismatch")
    integral = h*q.alpha*V*f.Pi*delta_pi/KAPPA
    credits = {species:fsum(integral[i] for i,owner in owned.items() if owner==species) for species in M}
    M = {species:fsum(vals) for species,vals in M.items()}
    E = {species:fsum(vals) for species,vals in E.items()}
    for k,target in E.items():
        if (abs(target)<=16*EXCHANGE_LIMIT or abs(credits[k]+target)>EXCHANGE_LIMIT
            or abs(M[k]+credits[k])>EXCHANGE_LIMIT):
            raise Refused("per-species energy exchange unresolved")
    credit = fsum(integral)
    if abs(fsum((*M.values(),credit)))>EXCHANGE_LIMIT:
        raise Refused("total exchange legs do not close")
    # Compute metric/lapse work with fixed midpoint matter/fields. This is a
    # partial change, not the residual of the endpoint energy balance.
    w0 = _energies(replace(sm, geometry=s0.geometry),zm)
    w1 = _energies(replace(sm, geometry=s1.geometry),zm)
    work = {key: w1[key]-w0[key] for key in w0}
    work["phi"] += h*fsum(q.alpha**2*V*q.K*f.Pi**2/KAPPA)
    # Scalar energy convention: H_phi is measured in the same units as H_p.
    e0,e1 = _energies(s0,z0),_energies(s1,z1)
    grad = g.cell_derivative_fourth(f.phi, parity=1)
    # Same last-centre boundary extrapolation declared in REVIEW; admitted
    # fixture holds Pi=phi'=0 at t0 and phi'=0 at midpoint there.
    area_over_radial_length = q.b[-1]*g.r_max**2/(q.X[-1]*sqrt(q.a[-1]))
    boundary = -h*q.alpha[-1]**2*area_over_radial_length*f.Pi[-1]*grad[-1]/KAPPA
    G = q.a/q.X**2
    d1 = g.cell_derivative_fourth
    d2 = g.cell_second_derivative_fourth(f.phi,parity=1)
    drift = -.5*d1(q.a,parity=1)/q.a+d1(q.b,parity=1)/q.b-d1(q.X,parity=1)/q.X+2/g.centers
    spatial_pi = (q.alpha*(d2+drift*grad)+d1(q.alpha,parity=1)*grad)/G
    spatial_increment = h*fsum(q.alpha*V*(f.Pi*spatial_pi +
        grad*d1(q.alpha*f.Pi,parity=1)/G)/KAPPA)
    stencil_defect = spatial_increment + boundary
    exchange = {**M, "phi": credit}
    residual = {key: (e1[key]-e0[key])-work[key]-exchange[key]
                + (boundary if key == "phi" else 0.) for key in e0}
    if (not all(isfinite(x) and abs(x) <= ENERGY_LIMIT for x in residual.values())
            or abs(fsum(residual.values())) > ENERGY_LIMIT):
        raise Refused(f"energy ledger residual: {residual}")
    token._check(g, q, f, sm.matter)
    crossings = []
    for a,b in zip(z0,z1,strict=True):
        if (a.ident,a.species,a.w)!=(b.ident,b.species,b.w):
            raise Refused("material identity changed")
        if a.cell != b.cell:
            crossings.append((a.ident,a.species,a.cell,b.cell,-a.w,a.w))
    return dict(number={key: fsum(z.w for z in z1 if z.species==key)
                        for key in ("d","free_s")}, crossings=tuple(crossings),
                energy0=e0, energy1=e1, exchange=exchange, work=work,
                outward_scalar=boundary, outward_particles=0, residual=residual,
                exchange_oracle=E, scalar_credit_by_species=credits,
                scalar_spatial_increment=spatial_increment, scalar_stencil_defect=stencil_defect,
                scalar_time_residual=residual["phi"]-stencil_defect)


def advance(kernel, state, dt, *, enabled=False, packets=(), held=b"", veto=None):
    if enabled is False:
        if packets or held or veto is not None:
            raise Refused("P4 inputs with flag off")
        return kernel.step(state, dt)
    if enabled is not True or type(held) is not bytes or not 0 < dt <= 2**-10:
        raise Refused("unsupported review mode or dt")
    packets = tuple(packets)
    if (not packets or len({z.ident for z in packets}) != len(packets) or any(
        type(z) is not Packet or not z.ident or z.species not in ("d","free_s") or
        not all(isfinite(x) for x in (z.r,z.p,z.w)) or z.w<=0 or
        z.cell != floor(z.r/state.grid.dr) for z in packets)):
        raise Refused("invalid roster")
    s0 = deepcopy(state)
    g, q = s0.grid, s0.geometry
    if (g.n != 24 or g.dr != .5 or is_lattice_wall(g) or s0.electromagnetic is not None
        or s0.matter.charged_dust is not None or np.any(q.beta != 0) or np.any(q.B != 0)):
        raise Refused("outside the first one-step grid, boundary or gauge")
    kd0,b0,_ = _condition(kernel,s0,packets)
    r0 = _rates(kernel,s0,packets,b0[0])
    sm, zm = _trial(kernel,s0,packets,dt/2,r0)
    kdm,bm,ablated = _condition(kernel,sm,zm,compare_gravity=True)
    rm = _rates(kernel,sm,zm,bm[0])
    # Independent empty-stress comparison with scalar/ordinary fields unchanged.
    ka = ablated.geometry
    empty = _source(ablated, ())[0]
    ablated_geom = kernel._geometry_stage_terms(g,ka,sm.scalars,sm.matter,None,p4_zero_step=empty)
    alpha_feedback = float(np.max(np.abs(sm.geometry.alpha-ka.alpha)))
    K_feedback = float(np.max(np.abs(rm[0]["K"] -
                  ablated_geom["primary_l2"]["K"]-ablated_geom["primary_l3"]["K"])))
    if not (alpha_feedback>FEEDBACK_MIN and K_feedback>FEEDBACK_MIN):
        raise Refused("packet stress feedback missing from CMC or geometry")
    s1,z1 = _trial(kernel,s0,packets,dt,rm)
    kd1,b1,_ = _condition(kernel,s1,z1)
    live = rm[3]     # actual midpoint rates passed into the accepted update
    frozen = tuple(_particle(s0,z)[1:3] for z in zm)
    motion = []
    for a,b,l,fr in zip(packets,z1,live,frozen,strict=True):
        component_gaps = []
        for before,after,lr,frate in zip((a.r,a.p),(b.r,b.p),l,fr,strict=True):
            predicted = before+dt*lr
            counterfactual = before+dt*frate
            slack = 8*ulp(max(abs(before),abs(after),1.))
            if abs(after-predicted)>slack:
                raise Refused("accepted motion did not use live midpoint")
            component_gaps.append(abs(after-counterfactual)/slack)
        if max(component_gaps)<=4 or max(abs(x-y) for x,y in zip(l,fr))<=FEEDBACK_MIN:
            raise Refused("accepted live motion not distinguished from frozen")
        motion.append(tuple(component_gaps))
    ledger = _ledger(s0,packets,sm,zm,s1,z1,dt,bm,rm[1])
    ledger.update(held=held.hex(), disabled=CONTROLS, kdot=(kd0,kdm,kd1),
        feedback=(live,frozen), accepted_vs_frozen_in_roundoff_units=motion,
        alpha_feedback=alpha_feedback,K_feedback=K_feedback,
        constraints=tuple(_diagnose(s,b[0],kd) for s,b,kd in
            ((s0,b0,kd0),(sm,bm,kdm),(s1,b1,kd1))))
    # The veto sees an isolated copy; no callback-owned object is published.
    if veto is not None and veto(deepcopy(ledger)) is not None:
        raise Refused("late veto")
    return s1,z1,ledger
