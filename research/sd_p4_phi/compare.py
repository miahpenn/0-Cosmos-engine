"""The step with phi moving (engine/sd_p4_scalar_step.py) against a second code (reference.py), on made-up starts. A diagnostic: no recipe, N1, archived or live state is stepped.

  compare.py step <rows> <shells a row> <steps a unit> <tau> <case> <out>        one run of the step
  compare.py second <points> <steps a unit> <tau> <case> <every> <out>           the same start in the second code
  compare.py first <case>                                                        the start's own slice on three grids: H, M and their rates by both readers
  compare.py table <folder>                                                      every step_<case>_*.npz there against the finest second_<case>_*.npz, and that against the others

Cases: fields (S, D and phi pulses, no packet), packets (two packets and a phi pulse in the quiet sea), all, strong (all, with ten times the coupling, and the second packet goes round
as well: L^2 = 2). Every start is solved, X = 1 at the wall. Counts: the engine's are 8 pi G x particles per unit solid angle, the second code's are totals with G = 1, so half of
them."""
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
UNIT = 8 * np.pi * .001
PACKETS = ((2.9, .9, 1 / 64, "d"), (4.1, -.6, 1 / 128, "free_s"))                 # r, p, count, species
SCALARS = ("X at the wall", "wall mass", "K", "S centre", "D centre", "phi centre", "N centre")
EACH = ("r", "p", "clock", "areal", "u")


def bump(r, centre, half):
    return np.maximum(0, 1 - ((r - centre) / half)**2)**4


def pulses(case):
    """S, D and phi, and X^-3 x their flows."""
    a = case != "packets"
    b, c = lambda r: a * bump(r, 3.6, 2.4), lambda r: .02 * bump(r, 4.5, 2.2)
    return lambda r: np.array([-.045 * b(r), np.sqrt(2) + .035 * b(r), c(r)]), lambda r: np.array([.025 * b(r), -.02 * b(r), c(r)])


beta = lambda case: -.4 if case == "strong" else -.04
round_ = lambda case, i: 2. if case == "strong" and i == 1 else 0.              # L^2


def modules():
    from engine import sd_p4_constrained_step as F, sd_p4_scalar_step as U
    from engine.sd_p4_weak_shift import action
    build, kept = action.basis, {}

    def basis(n, R, r):                                     # the same matrices for the same grid, built once: same bits, less time. Only in this script
        if len(r) < 200 and len(r) != 1:                    # the packets' own points move all the time
            return build(n, R, r)
        k = (n, R, r.tobytes())
        if k not in kept:
            kept[k] = build(n, R, r)
        return kept[k]
    action.basis = basis
    return F, U, action.Action, basis


def begin(m, per, inv, case):
    F, U, Action, basis = modules()
    n = m * per
    packets = () if case == "fields" else PACKETS
    s = U.Settings(F.Settings(m, n, 1 / inv, UNIT, 1., beta(case), "made up"), tuple(U.Packet(f"packet {i + 1}", c, *U.SPECIES[k], round_(case, i)) for i, (_, _, c, k) in enumerate(packets)))
    r, one = (np.arange(n) + .5) * 12 / n, np.ones(n)
    (S, D, phi), P = (f(r) for f in pulses(case))
    q = np.column_stack([S, D])
    momentum = np.asarray(Action(12., one, one, one, one, np.zeros(m), beta(case), order=16).M @ P[:2].T)
    return F, U, basis, s, start(U, s, q, momentum, phi, P[2], tuple(k[:2] for k in packets))


def start(U, s, q, momentum, phi, flow, packets):
    """U.initialize's own start, with the canonical momentum of S and D given and not a velocity: there is no geometry in it, so both codes can be given the same."""
    lift = U._lift
    try:
        U._lift = lambda *_: momentum
        return U.initialize(s, q, 0 * q, phi, flow, packets, enabled=True)
    finally:
        U._lift = lift


def tops(c):
    top = lambda k, w: float(np.abs(c[k][w]).max())
    a, w = c["clear"], ~c["passed"]
    return [top("H", a), top("M", a), top("Hdot", a), top("Mdot", a), top("rows_H", w), top("rows_M", w), top("rows_Hdot", w), top("rows_Mdot", w)]


def first(case):
    for m in (32, 64, 128):
        _, U, _, s, x = begin(m, 12, 2 * m, case)
        g = U.solve_stage(s, x.q, x.p, x.phi, x.pi, x.x_w, x.y, x.order, x.warm, "first")
        c = U.readback(s, g, x.q, x.p, x.phi, x.pi, x.x_w, x.y)
        t = tops(c)
        print(f"first slice, {case}, {m} rows, {s.field.n} shells: engine's reader on {int(c['clear'].sum())} clear rows H {t[0]:.1e}, M {t[1]:.1e}, H' {t[2]:.1e}, M' {t[3]:.1e} | "
              f"the solve's rows, {int((~c['passed']).sum())} of them H {t[4]:.1e}, M {t[5]:.1e}, H' {t[6]:.1e}, M' {t[7]:.1e}", flush=True)


def step(m, per, inv, tau, case, out):
    _, U, basis, s, x = begin(m, per, inv, case)
    zero, rows, read, meet, worst, began = basis(s.field.n, 12., np.array([0.]))[0], [], [], [], {}, time.time()

    def note(x, g):
        f, k = g.base.field, g.base.packets
        rows.append(np.r_[x.tau, 1 + x.x_w, f.wall["mass"], f.K, (zero @ x.q)[0] - [0, np.sqrt(2)], (zero @ x.phi)[0], (9 * f.N1[0] - f.N1[1]) / 8,
                          np.column_stack([x.y, x.y[:, 0] / k["X"], g.scalar["u"]]).ravel() if len(x.y) else []])
        if len(rows) % (inv // 8) == 1:
            read.append([x.tau, *tops(U.readback(s, g, x.q, x.p, x.phi, x.pi, x.x_w, x.y))])
    for _ in range(round(tau * inv)):
        t = U.trial(s, x, enabled=True)
        note(x, t.stages[0])
        x = t.after
        meet += [[e["t"], e["areal"], max(v for k, v in e.items() if k.startswith("miss"))] for e in t.meetings]
        for g in t.stages:
            gives, takes = g.scalar["gives"], g.scalar["to_fields"] + g.scalar["to_packets"].sum()
            for k, v in (*g.base.field.residual.items(), ("exchange", abs(gives - takes) / max(abs(g.scalar["to_fields"]) + np.abs(g.scalar["to_packets"]).sum(), 1e-300))):
                worst[k] = max(worst.get(k, 0.), float(v))
    note(x, t.stages[-1])
    code = [m, per, inv, U._sha((HERE.parents[1] / "engine/sd_p4_scalar_step.py").read_bytes())]
    np.savez(out, rows=np.array(rows), read=np.array(read), meet=np.array(meet).reshape(-1, 3), worst=json.dumps(worst), code=json.dumps(code))
    print(out, f"{time.time() - began:.0f} s", meet[0][0] if meet else "no meeting", flush=True)


def second(M, per, tau, case, every, out):
    import reference as W
    began, (ph, P) = time.time(), pulses(case)
    packets = [[r, p, 0. if case == "fields" else c / 2, *((0., 2.) if k == "d" else (1., 3.)), round_(case, i)] for i, (r, p, c, k) in enumerate(PACKETS)]    # none: two that weigh nothing
    T, met, _ = W.run(M, per, UNIT, beta(case), tau, ph, P, packets, every)
    np.savez(out, rows=T[:, :8] if case == "fields" else T, meet=met[:0] if case == "fields" else met, code=json.dumps([M, per]))
    print(out, f"{time.time() - began:.0f} s", met.tolist(), flush=True)


def miss(a, b):
    """Largest difference over the run, by name."""
    u, v = np.load(a), np.load(b)
    x, y = u["rows"], v["rows"]
    t = np.intersect1d(np.round(x[:, 0], 9), np.round(y[:, 0], 9))
    pick = lambda z: z[np.isin(np.round(z[:, 0], 9), t)][:, 1:]
    names = [*SCALARS, *(f"{k} {i + 1}" for i in range((x.shape[1] - 8) // 5) for k in EACH)]
    d = dict(zip(names, np.abs(pick(x) - pick(y)).max(0)))
    if len(u["meet"]):
        d.update({"meeting t": abs(u["meet"][0, 0] - v["meet"][0, 0]), "meeting areal": abs(u["meet"][0, 1] - v["meet"][0, 1])})
    return d, len(t)


def table(folder):
    size = lambda f: json.loads(str(np.load(f)["code"]))[0]
    for case in ("fields", "packets", "all", "strong"):
        steps, seconds = (sorted(Path(folder).glob(f"{k}_{case}_*.npz"), key=lambda f: json.loads(str(np.load(f)["code"]))[:3]) for k in ("step", "second"))
        if not steps or len(seconds) < 2:
            continue
        z = np.load(seconds[-1])["rows"]
        say = lambda d: ", ".join(f"{k} {v:.1e}" for k, v in d.items())
        print(f"\n{case}, beta {beta(case)}: over the run they move by " + say(dict(zip(miss(steps[0], seconds[-1])[0], np.abs(z[:, 1:] - z[0, 1:]).max(0)))))
        for f in steps:
            d, u = miss(f, seconds[-1]), np.load(f)
            m, per, inv, sha = json.loads(str(u["code"]))
            r, w = u["read"].max(0), json.loads(str(u["worst"]))
            print(f"  {m} rows, {m * per} shells, step 1/{inv}, code {sha[:8]}, {d[1]} common times\n     off the second code: " + say(d[0]))
            print("     solves: " + say(w) + (f" | the meeting off its law {u['meet'][0, 2]:.0e}" if len(u["meet"]) else ""))
            print(f"     read back at {len(u['read'])} times: engine's reader on clear rows H' {r[3]:.1e}, M' {r[4]:.1e}; the solve's rows H {r[5]:.0e}, M {r[6]:.0e}, H' {r[7]:.1e}, M' {r[8]:.1e}")
        for f in seconds[:-1]:
            print(f"  the second code, {size(f)} points against {size(seconds[-1])}: " + say(miss(f, seconds[-1])[0]))


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(step=lambda: step(int(a[1]), int(a[2]), int(a[3]), float(a[4]), a[5], a[6]), second=lambda: second(int(a[1]), int(a[2]), float(a[3]), a[4], int(a[5]), a[6]), first=lambda: first(a[1]),
         table=lambda: table(a[1]))[a[0]]()
