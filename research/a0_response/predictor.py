"""Offline Taylor response for the RingKit v9 toy. No nonlinear host evolution."""
import hashlib
import io
import json
from pathlib import Path

import numpy as np

DR, H, N, W = .05, .025, 2400, 1.8995
V9 = "08937f542c97372ace9e6f6de61879bdbd310d74d65c334589bcaacac9e59b11"
EVO = "96bf3bbf104f34a4739820f30a01c7330944f008654256577930b60f4934824c"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


class Grid:
    def __init__(self, onset, boundary, size=N):
        require(boundary in ("outgoing_d", "fixed"), "unknown boundary")
        self.r = (np.arange(size) + .5) * DR
        self.sigma = .3 * np.clip((self.r - onset) / 30, 0, 1)**2
        k = 2/DR * np.arcsin(DR/2 * np.sqrt((2/H*np.sin(W*H))**2 - 2))
        self.ghost = (np.cos(k*DR), np.sin(k*DR), np.sin(2*W*H)/H)
        self.outgoing = boundary == "outgoing_d"

    def linear(self, base, q, velocity):
        # q and velocity are Taylor coefficients, so constant ghosts vanish.
        r = self.r
        u = r*q
        ext = np.pad(u, ((0, 0), (1, 1)))
        ext[:, 0] = -u[:, 0]
        if self.outgoing:
            c, s, omega = self.ghost
            ext[1, -1] = c*r[-1]*q[1, -1] - s*r[-1]*velocity[1, -1]/omega
        lap = (ext[:, 2:] - 2*u + ext[:, :-2])/DR**2/r
        S, D = base
        diag = 1.5*(S*S + D*D)
        return (lap - np.stack((diag+1, diag-1))*q
                - 3*S*D*q[::-1] - self.sigma*velocity)

    def force(self, base, q, velocity):
        # Order two is the coefficient of a^2, i.e. half the second derivative.
        x, y = q[0]
        forcing = -1.5*(base*(x*x+y*y) + 2*base[::-1]*x*y)
        return np.stack((self.linear(base, q[0], velocity[0]),
                         self.linear(base, q[1], velocity[1]) + forcing))

    def step(self, next_base, q, p, cached):
        half = p + (.5*H)*cached
        end = q + H*half
        new = self.force(next_base, end, half)
        return end, half + (.5*H)*new, new


def _coeff(left, right):
    # Each endpoint contains (position, full-step momentum).
    x, v = left
    y, w = right
    return np.stack((x, H*v, 3*(y-x)-H*(2*v+w), 2*(x-y)+H*(v+w)))


def _eval(c, t):
    a, b, d, e = c
    return np.array([a+t*(b+t*(d+t*e)), (b+t*(2*d+3*t*e))/H,
                     (2*d+6*t*e)/H**2, 6*e/H**3])


def matched(left, right, orientation):
    # Endpoint arrays [order, clock/profile, position/momentum].
    c = _coeff(left.transpose(2, 0, 1), right.transpose(2, 0, 1))
    clock = c[:, 0, 0]*orientation
    require(clock[0] < 0 < right[0, 0, 0]*orientation, "open crossing bracket required")
    _, b, d, e = clock
    probes = [0., 1.]
    if e and 0 < -d/(3*e) < 1:
        probes.append(-d/(3*e))
    require(min(_eval(clock, t)[1] for t in probes) > 0, "nonmonotone clock")
    lo, hi = 0., 1.
    for _ in range(56):
        mid = (lo+hi)/2
        if _eval(clock, mid)[0] < 0:
            lo = mid
        else:
            hi = mid
    t = (lo+hi)/2
    jet = _eval(c, t)
    z, v, acc, _ = jet[:, :, 0]
    t1 = -z[1]/v[0]
    t2 = -(z[2]+t1*v[1]+.5*t1**2*acc[0])/v[0]
    y = jet[:, :, 1]
    state = np.stack((y[:2, 0], y[:2, 1]+t1*y[1:3, 0],
                      y[:2, 2]+t1*y[1:3, 1]+t2*y[1:3, 0]+.5*t1**2*y[2:4, 0]))
    return t, t1, t2, state


def score(state, metric, amplitude):
    # Frozen mode energy E = 1/2 z^T M z.
    host, first, second = state
    odd_energy = .5*amplitude**2*(first @ metric @ first)
    response = amplitude**2*(host @ metric @ second)
    return dict(odd_energy=odd_energy, host_cross=response, even_gain=odd_energy+response)


def planning(gain, incident):
    """Conditional comparison only. Denominator uncertainty is already allocated."""
    require(np.isfinite(incident) and incident > 0 and np.isfinite(gain),
            "invalid planning scale")
    split = dict(phase_profile=.0007, readout=.0004, work=.001, denominator=.0004)
    costs = {k: v*incident for k, v in split.items()}
    return dict(incident_reference=incident, allocations=costs,
                total=.0025*incident, target=.01*incident,
                gain_percent=100*gain/incident, gain_over_budget=gain/(.0025*incident),
                work_after_illustrative_closure=costs["work"]-1.4e-5)


def _read(path, digest):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == digest, "digest mismatch: "+path.name)
    return data


def _array(data, shape):
    x = np.load(io.BytesIO(data), allow_pickle=False)
    require(isinstance(x, np.ndarray) and x.dtype == np.dtype("<f8") and
            x.shape == shape and np.isfinite(x).all(), "bad array")
    return x


def powers(base, ps, q, p, volume):
    """Spatial integrals of P0, P1 and five distinct P2 contributions."""
    S, D = base
    (s, d), (u, v) = q
    b = S*ps
    c = s*ps + S*p[0, 0]
    terms = [b*D**2, c*D**2+2*b*D*d, b*d*d, 2*b*D*v,
             2*D*d*c, (u*ps+S*p[1, 0])*D**2, s*p[0, 0]*D**2]
    return -1.5*(np.stack(terms) @ volume)


def work(total, left, right, t, t1, t2, a):
    # Primitive of piecewise linear power in seconds from the left tick.
    at = left+t*(right-left)
    integral = total + H*t*(left+at)/2
    parts = a*a*integral[2:]
    motion = a*a*(t1*at[1]+t2*at[0]+.5*t1*t1*(right[0]-left[0])/H)
    names = ("direct", "host_D2", "interference", "host_S2", "induced_S")
    return dict(components=dict(zip(names, parts)), common=parts.sum(),
                endpoint=motion, matched=parts.sum()+motion)


def idler(samples, a, floor):
    # Columns: unit-response mode projection, pump phase, packet phase.
    x, pump, incident = np.asarray(samples).T
    w = np.sin(np.pi*np.arange(len(x))/len(x))**2
    phase = pump-incident
    design = np.column_stack((np.cos(phase), np.sin(phase), np.ones(len(x))))
    mat = np.sqrt(w)[:, None]*design
    coef, _, rank, sv = np.linalg.lstsq(mat, np.sqrt(w)*x, rcond=None)
    if rank < 3:
        return dict(status="UNRESOLVED")
    z = a*complex(*coef[:2])
    residual = a*np.sqrt(np.average((x-design@coef)**2, weights=w))
    return dict(status="DIAGNOSTIC", real=z.real, imag=z.imag, magnitude=abs(z),
                phase_rad=float(np.angle(z)) if abs(z)>floor else None,
                condition=sv[0]/sv[-1], residual_rms=residual)


def windows(spec, launch, stop):
    a, b = spec["driven"]
    c, d = spec["free"]
    require(all(type(i) is int for i in (a, b, c, d)) and
            launch <= a < b <= c < d <= stop and min(b-a, d-c) >= 5,
            "invalid or overlapping K6 windows")
    return (a, b), (c, d)


def split_idler(samples, launch, spec, amplitude):
    """Rows are projected d1, unwrapped pump, incident component and free phase."""
    rows = np.asarray(samples)
    require(rows.ndim == 2 and rows.shape[1] == 4 and np.isfinite(rows).all(),
            "invalid projection or phase tracks")
    intervals = windows(spec, launch, launch+len(rows))
    out = {}
    for label, (a, b) in zip(("driven", "free"), intervals):
        x, pump, incident, mode = rows[a-launch:b-launch].T
        phase = pump-incident if label == "driven" else mode
        fit = idler(np.column_stack((x, phase, np.zeros_like(x))),
                    amplitude, spec["phase_floor"])
        mid = len(x)//2
        fit.update(ticks=[a, b], reference_tick=a+mid,
                   track_mean_omega=(phase[-1]-phase[0])/((len(x)-1)*H))
        angle = fit.get("phase_rad")
        # Re[z exp(-i phase)] has cosine phase phase-arg(z).
        fit["pump_relative_rad"] = (None if angle is None else
            float(np.angle(np.exp(1j*(phase[mid]-angle-pump[mid])))))
        if label == "driven":
            fit["incident_mean_omega"] = (incident[-1]-incident[0])/((len(x)-1)*H)
        out[label] = fit
    return out


def coverage(start, count, launch, late):
    require(type(launch) is int and start < launch and start <= 9999 and
            len(late) == 2 and all(type(t) is int for t in late) and
            launch < late[0] < late[1] and
            start+count > max(14001, launch+3080, late[1]),
            "missing prelaunch, qualification guards, incidence or late reads")


def predict(directory, manifest_sha256):
    """Caller supplies the independently approved digest. Never advances A0."""
    root = Path(directory)
    m = json.loads(_read(root/"manifest.json", manifest_sha256))
    require(m["schema"] == "a0-response-3" and m["v9"] == V9 and m["evo"] == EVO and
            m["dr"] == DR and m["dt"] == H, "incorrect model")
    proof = json.loads(_read(root/"qualification.json", m["qualification_sha256"]))
    for key in ("trajectory_sha256", "v9", "evo", "onset", "boundary", "start_tick",
                "ticks", "dr", "dt", "clock_sha256", "orientation", "cache_sha256",
                "effective_sha256", "profile_sha256", "metric_sha256", "brackets",
                "speed_floor", "margin", "scorer", "launch", "seed_sha256",
                "launch_tick", "late_ticks", "k6"):
        require(proof[key] == m[key], "qualification mismatch: "+key)
    require(proof["status"] == "QUALIFIED" and
            proof["regulator_free"] is True and
            all(proof["Q"+str(i)] == "PASS" for i in range(7)), "unqualified A0")
    require(m["scorer"] == "hermite_derivative_open_v2" and m["speed_floor"] > 0
            and 0 < m["margin"] < H/2, "invalid clock policy")
    require(_read(root/"effective.py", m["effective_sha256"]), "empty effective source")
    start, count = m["start_tick"], m["ticks"]
    require(type(start) is int and start >= 0 and type(count) is int and count >= 2,
            "bad time range")
    launch = m["launch_tick"]
    coverage(start, count, launch, m["late_ticks"])
    brackets = m["brackets"]
    require(brackets and all(type(i) is int and launch <= i < start+count-1 for i in brackets)
            and brackets == sorted(set(brackets)), "bad return list")
    require(m["orientation"] in (-1, 1) and 40.125 < m["onset"] < 120, "bad ruler")
    grid = Grid(m["onset"], m["boundary"])
    def read(key, shape):
        return _array(_read(root/(key+".npy"), m[key+"_sha256"]), shape)
    seed = read("seed", (2, N))
    launch_cache = read("cache", (2, N))
    face = m["face"]
    require(face in (300, 800), "invalid tube")
    volume = 4*np.pi*grid.r**2*DR
    volume[face:] = 0
    spec = m["k6"]
    if spec is not None:
        windows(spec, launch, start+count)
        mode = _array(_read(root/"mode.npy", spec["mode_sha256"]), (N,))
        phases = _array(_read(root/"phases.npy", spec["phases_sha256"]), (count, 3))
        require(np.any(mode) and np.isfinite(spec["phase_floor"]) and
                spec["phase_floor"] >= 0, "invalid K6 inputs")
    samples = []
    total = np.zeros(7)
    require(np.any(seed), "empty incident D seed")
    projections = np.stack([read(key, (N,)) for key in ("clock", "profile")])
    require(np.any(projections[1]), "empty profile")
    metric = read("metric", (2, 2))
    require(np.array_equal(metric, metric.T) and np.linalg.eigvalsh(metric)[0] > 0,
            "metric must be symmetric positive definite")
    amplitude = m["amplitude"]
    require(np.isfinite(amplitude) and amplitude > 0, "bad amplitude")
    q = np.zeros((2, 2, N))
    p = np.zeros_like(q)
    q[0, 1], p[0, 1] = seed
    results = []
    with (root/"trajectory.npy").open("rb") as stream, np.errstate(all="raise", under="ignore"):
        require(hashlib.file_digest(stream, "sha256").hexdigest() == m["trajectory_sha256"],
                "trajectory digest mismatch")
        stream.seek(0)
        require(np.lib.format.read_magic(stream) == (1, 0), "need NPY v1")
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(stream)
        require(shape == (count, 4, N) and not fortran and dtype == np.dtype("<f8"),
                "bad trajectory layout")
        digest = hashlib.sha256()
        header = stream.tell()
        stream.seek(0)
        digest.update(stream.read(header))
        for tick in range(start, start+count):
            raw = stream.read(32*N)
            digest.update(raw)
            S, D, PS, PD = np.frombuffer(raw, dtype="<f8").reshape(4, N)
            base = np.stack((S, D))
            require(np.isfinite(base).all() and np.isfinite([PS, PD]).all(), "bad host")
            if tick < launch:
                continue
            if tick == launch:
                # Preserve the base cache and add the force difference at full p.
                require(m["launch"] == "add_full_velocity_force_difference",
                        "unsupported launch cache convention")
                cached = grid.force(base, q, p)
                # Retain the launch cache and both signed increments through a².
                increments = [sign*amplitude*cached[0]+amplitude**2*cached[1]
                              for sign in (1, -1)]
                handoff = dict(base=launch_cache.tolist(),
                               increments=[x.tolist() for x in increments],
                               arm_cache=[(launch_cache+x).tolist() for x in increments])
            else:
                q, p, cached = grid.step(base, q, p, cached)
            require(all(np.isfinite(x).all() for x in (q, p, cached)), "response overflow")
            current = np.stack((projections @ np.stack((S, *q[:, 0])).T,
                                projections @ np.stack((PS, *p[:, 0])).T), axis=-1).transpose(1, 0, 2)
            power = powers(base, PS, q, p, volume)
            if spec is not None:
                samples.append((mode @ q[0, 1], *phases[tick-start]))
            if tick-1 in brackets:
                t, t1, t2, state = matched(previous, current, m["orientation"])
                offsets = [t*H + sign*amplitude*t1 + amplitude**2*t2 for sign in (1, -1)]
                local = all(m["margin"] < offset < H-m["margin"] for offset in offsets)
                for sign in (0, 1, -1):
                    weights = np.array([1., sign*amplitude, (sign*amplitude)**2])
                    l, r = weights @ previous[:, 0], weights @ current[:, 0]
                    poly = m["orientation"]*_coeff(l, r)
                    _, b, d, e = poly
                    points = [0., 1.]
                    if e and 0 < -d/(3*e) < 1:
                        points.append(-d/(3*e))
                    local = bool(local and _eval(poly, m["margin"]/H)[0] < 0
                                 < _eval(poly, 1-m["margin"]/H)[0]
                                 and min(_eval(poly, x)[1] for x in points) >= m["speed_floor"])
                gain = score(state, metric, amplitude)
                results.append(dict(tick=tick-1, time=(tick-1+t)*H, dt1=t1, dt2=t2,
                                    local_bracket=local, offsets_plus_minus=offsets,
                                    matched=gain if local else None,
                                    work=work(total, last_power, power, t, t1, t2, amplitude)
                                    if local else None,
                                    planning=planning(gain["even_gain"], m["incident_reference"])
                                    if local and "incident_reference" in m else None,
                                    common=score(_eval(_coeff(previous[:, 1].T, current[:, 1].T),
                                                       t)[:2].T, metric, amplitude)))
            if tick > launch:
                total += H*(last_power+power)/2
            last_power = power
            previous = current
        require(not stream.read(1) and digest.hexdigest() == m["trajectory_sha256"],
                "trajectory changed")
    report = dict(manifest=manifest_sha256, returns=results, order=2, launch=handoff,
                  face=face, k6=(split_idler(samples, launch, spec, amplitude)
                                 if spec is not None else {"status": "NOT_REQUESTED"}),
                  common_end=work(total, power, power, 0, 0, 0, amplitude),
                  donor_attribution="OPEN", g3="UNSCORED")
    json.dumps(report, allow_nan=False)
    return report
