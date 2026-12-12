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


def predict(directory, manifest_sha256):
    """Caller supplies the independently approved digest. Never advances A0."""
    root = Path(directory)
    m = json.loads(_read(root/"manifest.json", manifest_sha256))
    require(m["schema"] == "a0-response-1" and m["v9"] == V9 and m["evo"] == EVO and
            m["dr"] == DR and m["dt"] == H, "incorrect model")
    proof = json.loads(_read(root/"qualification.json", m["qualification_sha256"]))
    for key in ("trajectory_sha256", "v9", "evo", "onset", "boundary", "start_tick",
                "ticks", "dr", "dt", "clock_sha256", "orientation"):
        require(proof[key] == m[key], "qualification mismatch: "+key)
    require(proof["status"] == "QUALIFIED" and
            all(proof["Q"+str(i)] == "PASS" for i in range(1, 7)), "unqualified A0")
    start, count = m["start_tick"], m["ticks"]
    require(type(start) is int and start >= 0 and type(count) is int and count >= 2,
            "bad time range")
    brackets = m["brackets"]
    require(brackets and all(type(i) is int and start <= i < start+count-1 for i in brackets)
            and brackets == sorted(set(brackets)), "bad return list")
    require(m["orientation"] in (-1, 1) and 40.125 < m["onset"] < 120, "bad ruler")
    grid = Grid(m["onset"], m["boundary"])
    def read(key, shape):
        return _array(_read(root/(key+".npy"), m[key+"_sha256"]), shape)
    seed = read("seed", (2, N))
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
            if tick == start:
                # Preserve the base cache and add the force difference at full p.
                require(m["launch"] == "add_full_velocity_force_difference",
                        "unsupported launch cache convention")
                cached = grid.force(base, q, p)
            else:
                q, p, cached = grid.step(base, q, p, cached)
            require(all(np.isfinite(x).all() for x in (q, p, cached)), "response overflow")
            current = np.stack((projections @ np.stack((S, *q[:, 0])).T,
                                projections @ np.stack((PS, *p[:, 0])).T), axis=-1).transpose(1, 0, 2)
            if tick-1 in brackets:
                t, t1, t2, state = matched(previous, current, m["orientation"])
                offsets = [t*H + sign*amplitude*t1 + amplitude**2*t2 for sign in (1, -1)]
                local = all(0 < offset < H for offset in offsets)
                gain = score(state, metric, amplitude)
                results.append(dict(tick=tick-1, time=(tick-1+t)*H, dt1=t1, dt2=t2,
                                    local_bracket=local, offsets_plus_minus=offsets,
                                    matched=gain,
                                    planning=planning(gain["even_gain"], m["incident_reference"])
                                    if local and "incident_reference" in m else None,
                                    common=score(_eval(_coeff(previous[:, 1].T, current[:, 1].T),
                                                       t)[:2].T, metric, amplitude)))
            previous = current
        require(not stream.read(1) and digest.hexdigest() == m["trajectory_sha256"],
                "trajectory changed")
    report = dict(manifest=manifest_sha256, returns=results, order=2,
                  donor_attribution="OPEN", g3="UNSCORED")
    json.dumps(report, allow_nan=False)
    return report
