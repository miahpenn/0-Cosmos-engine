"""Made-up packets on the engine's packet step against a second code (packet.py). A diagnostic: no recipe, N1, archived or live state is stepped.

  compare.py step <rows> <shells a row> <steps a unit> <tau> <case> <out>        one run of engine/sd_p4_packet_step.py
  compare.py second <points> <steps a unit> <tau> <case> <every> <out>           the same start in packet.py
  compare.py slices <rows> <how many>                                            random single slices: 1 to 4 packets, angular momentum, a random field
  compare.py first <case>                                                        the start's own slice on three grids: H, M and their rates by both readers
  compare.py table <folder>                                                      every step_*.npz there against second_<case>_fine.npz, and that against second_<case>.npz

Cases: "none" two packets and no field, "pulse" the same two with a made-up field pulse given as canonical momentum. X = 1 at the wall and own clocks 0 at the start.
Counts: the engine's are 8 pi G x particles per unit solid angle, the second code's are totals with G = 1, so half of them."""
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
UNIT = 8 * np.pi * .001
Q, P = (-.045, .035), (.025, -.02)                          # S and D - sqrt 2, and their canonical momenta, times the bump
PACKETS = ((2.9, .9, 1 / 64, 2**.5), (4.1, -.6, 1 / 128, 2.))         # r, p, count, mass


def modules():
    from engine import sd_p4_constrained_step as F, sd_p4_packet_step as T
    from engine.sd_p4_weak_shift import action
    build, kept = action.basis, {}

    def basis(n, R, r):                                     # the same matrices for the same grid, built once: same bits, half the time. Only in this script
        if len(r) < 24 and len(r) != 1:                     # the packets' own radii change all the time
            return build(n, R, r)
        k = (n, R, r.tobytes())
        if k not in kept:
            kept[k] = build(n, R, r)
        return kept[k]
    action.basis = basis
    return F, T, action.Action, basis


def canonical(Action, m, n, q, P):
    one = np.ones(n)                                        # flat space, no shift: a canonical momentum has no geometry in it
    return np.asarray(Action(12., one, one, one, one, np.zeros(m), -.04, order=16).lift(q, P))


def slices(m, many):
    """The solved slice against the second code's, at every packet: no motion, but all that moves it."""
    import packet as K
    import second as Q2
    F, T, Action, _ = modules()
    rng, n, g2, worst = np.random.default_rng(20261223), 12 * m, Q2.Grid(1200), {}
    r, done = (np.arange(n) + .5) * 12 / n, 0
    while done < many:
        k = int(rng.integers(1, 5))
        a, p, c, mass = rng.uniform(1.5, 9.5, k), rng.uniform(-1.5, 1.5, k), 10**rng.uniform(-3.5, -1.3, k), rng.uniform(.7, 2.2, k)
        L2, centre, half, q0, P0 = rng.choice([0., 1.], k) * rng.uniform(0, 4, k), rng.uniform(2.5, 5), rng.uniform(2., 2.4), rng.uniform(-.08, .08, 2), rng.uniform(-.06, .06, 2)
        if k > 1 and np.diff(np.sort(a)).min() < 1e-3:
            continue
        done += 1
        bump = lambda x: np.maximum(0, 1 - ((x - centre) / half)**2)**4
        q = np.column_stack([q0[0] * bump(r), np.sqrt(2) + q0[1] * bump(r)])
        s = T.Settings(F.Settings(m, n, 1e-3, UNIT, 1., -.04, "made up"), tuple(T.Packet(str(i), float(c[i]), float(mass[i]), float(L2[i])) for i in range(k)))
        order, warm = [int(i) for i in np.argsort(a)], np.zeros(3 * m + 2)
        warm[2 * m] = -np.sqrt(9 * (c * np.sqrt(mass**2 + p**2 + L2 / a**2)).sum() / 12**3 + 1e-6)
        g = T.solve_stage(s, q, canonical(Action, m, n, q, np.column_stack([P0[0] * bump(r), P0[1] * bump(r)])), 0., np.column_stack([a, p, 0 * a]), tuple(order), warm, "slice")
        z = g2.r
        G = K.slice_(g2, UNIT, np.array([q0[0] * bump(z), np.sqrt(2) + q0[1] * bump(z)]), np.array([P0[0] * bump(z), P0[1] * bump(z)]), 1., np.ones(1200), np.ones(1200),
                     np.column_stack([a, p, c / 2, mass, L2])[order])
        U = -12 * (G["K"] / 3 - G["Aw"] / 2)
        d = {u: np.abs(g.packets[u][order] - G["shells"][v]).max() for u, v in dict(X="X", N="N", A="A", X_r="Xp", dr="dr", dp="dp", dclock="clock").items()}
        d.update(K=abs(g.field.K - G["K"]), Kdot=abs(g.field.Kdot - G["Kd"]), **{"wall mass": abs(g.field.wall["mass"] - 6 * U * U), "(largest wall mass)": 6 * U * U})
        worst = {u: max(worst.get(u, 0.), float(v)) for u, v in d.items()}
    print(f"slices: {many} random ones, 1 to 4 packets, {m} rows, {n} shells. Most off the second code (1200 points): " + ", ".join(f"{u} {v:.1e}" for u, v in worst.items()), flush=True)


def begin(m, per, inv, case):
    F, T, Action, basis = modules()
    n = m * per
    s = T.Settings(F.Settings(m, n, 1 / inv, UNIT, 1., -.04, "made up"), tuple(T.Packet(f"packet {i + 1}", c, mass, 0.) for i, (_, _, c, mass) in enumerate(PACKETS)))
    r = (np.arange(n) + .5) * 12 / n
    b = np.maximum(0, 1 - ((r - 3.6) / 2.4)**2)**4 * (case == "pulse")
    q = np.column_stack([Q[0] * b, np.sqrt(2) + Q[1] * b])
    p = canonical(Action, m, n, q, np.column_stack([P[0] * b, P[1] * b]))
    x = T.initialize(s, q, 0 * q, tuple(k[:2] for k in PACKETS), enabled=True)
    return F, T, basis, s, T.replace(x, p=F._fix(p, (n, 2), "p"), warm=T.solve_stage(s, x.q, p, 0., x.y, x.order, x.warm, "again").field.warm)


def first(case):
    """No motion. The engine's reader differences the whole of A, the rows only what is left of it when c p r_a X^3 / r^3 is out. So its M carries its own difference error on that known
    function: worked out here by the reader's own five points, and taken off."""
    for m in (32, 64, 128):
        F, T, _, s, x = begin(m, 12, 2 * m, case)
        g = T.solve_stage(s, x.q, x.p, x.x_w, x.y, x.order, x.warm, "first")
        c, r, X = T.readback(s, g, x.q, x.p, x.x_w, x.y), (np.arange(m) + .5) * 12 / m, 1 + g.field.x
        k = T.Kinks(s, g.field.warm, x.y, x.order, g.field.source)
        known = k.dA((F._grid(m, s.field.n)["ops"][0] @ g.field.x + k.dx) / X)
        top = lambda v, w: f"{np.abs(v[w]).max():.1e}"
        a, w = c["clear"], ~c["passed"]
        print(f"first slice, {case}, {m} rows, {s.field.n} shells: engine's reader on {int(a.sum())} clear rows H {top(c['H'], a)}, M {top(c['M'], a)} ({top(c['M'] + known, a)} less its own difference error), "
              f"H' {top(c['Hdot'], a)}, M' {top(c['Mdot'], a)} | the solve's rows, all H {top(c['rows_H'], w)}, M {top(c['rows_M'], w)}, H' {top(c['rows_Hdot'], w)}, M' {top(c['rows_Mdot'], w)} | "
              f"shell balance {np.abs(T.junctions(s, g)).max():.0e}", flush=True)


def step(m, per, inv, tau, case, out):
    F, T, basis, s, x = begin(m, per, inv, case)
    n = s.field.n
    zero, rows, meet, worst, read, began = basis(n, 12., np.array([0.]))[0], [], [], {}, [], time.time()

    def note(x, g):
        rows.append(np.r_[x.tau, 1 + x.x_w, g.field.wall["mass"], g.field.K, (zero @ x.q)[0, 0], (9 * g.field.N1[0] - g.field.N1[1]) / 8,
                          np.c_[x.y, x.y[:, 0] / g.packets["X"]].ravel()])
        if len(rows) % (inv // 8) == 1:                     # the constraints and their rates, eight times a unit
            c = T.readback(s, g, x.q, x.p, x.x_w, x.y)
            top = lambda k, w: float(np.abs(c[k][w]).max())
            seam = T.seams(s, g) / np.column_stack([g.packets[k] for k in ("jump_X", "jump_N", "jump_A")]) - 1
            read.append([x.tau, top("Hdot", c["clear"]), top("Mdot", c["clear"]), top("rows_Hdot", ~c["passed"]), top("rows_Mdot", ~c["passed"]),
                         float(np.nanmax(np.abs(np.r_[seam.ravel(), 0.]))), float(np.isnan(seam).any())])
    for _ in range(round(tau * inv)):
        t = T.trial(s, x, enabled=True)
        note(x, t.stages[0])
        x = t.after
        meet += [dict(e) for e in t.meetings]
        for g in t.stages:
            for k, v in (*g.field.residual.items(), ("shell balance", float(np.abs(T.junctions(s, g)).max()))):
                worst[k] = max(worst.get(k, 0.), v)
        for k, v in t.drift.items():
            worst["drift " + k] = max(worst.get("drift " + k, 0.), float(np.abs(v).max()))
    note(x, t.stages[-1])
    np.savez(out, rows=np.array(rows), read=np.array(read), meet=json.dumps(meet), worst=json.dumps(worst), code=json.dumps([m, n, inv, F._sha((HERE.parents[1] / "engine/sd_p4_packet_step.py").read_bytes())]))
    print(out, f"{time.time() - began:.0f} s", meet[0]["t"] if meet else "no meeting", flush=True)


def second(M, per, tau, case, every, out):
    import packet as K
    began = time.time()
    pulse = dict(centre=3.6, half=2.4, q=list(Q), p=list(P)) if case == "pulse" else None
    T = K.run(M, per, pulse, K.K8 * .001, tau, [[r, p, c / 2, mass, 0.] for r, p, c, mass in PACKETS], first_row=None, every=every)
    np.savez(out, rows=T, meet=json.dumps([{k: np.asarray(v).tolist() for k, v in c.items()} for c in K.run.crossings]), code=json.dumps([M, per]))
    print(out, f"{time.time() - began:.0f} s", [c["t"] for c in K.run.crossings], flush=True)


def miss(a, b):
    """Largest difference over the run, per quantity."""
    (u, mu), (v, mv) = ((d["rows"], json.loads(str(d["meet"]))) for d in (np.load(a), np.load(b)))
    names = ("wall X", "wall mass", "K", "S centre", "N centre", "r 1", "p 1", "clock 1", "areal 1", "r 2", "p 2", "clock 2", "areal 2")
    if u.shape[1] == v.shape[1]:                            # two runs of the step: columns alike
        w = v
    else:                                                   # packet.py: t, X, mass, K, (r, p, areal, clock, speed) for each, S, N - 1
        w = v[:, [0, 1, 2, 3, 14, 15, 4, 5, 7, 6, 9, 10, 12, 11]]
    t = np.intersect1d(np.round(u[:, 0], 9), np.round(w[:, 0], 9))
    pick = lambda z: z[np.isin(np.round(z[:, 0], 9), t)][:, 1:]
    d = dict(zip(names, np.abs(pick(u) - pick(w)).max(0)))
    key = "areal" if "areal" in mv[0] else "R"
    return {**d, "meeting t": abs(mu[0]["t"] - mv[0]["t"]), "meeting R": abs(mu[0]["areal"] - mv[0][key])}, len(t)


def table(folder):
    for case in ("none", "pulse"):
        files = sorted(Path(folder).glob(f"step_{case}_*.npz"), key=lambda f: json.loads(str(np.load(f)["code"]))[:3])
        coarse, fine = (Path(folder) / f"second_{case}{a}.npz" for a in ("", "_fine"))
        for f in files:
            d, (m, n, inv, sha) = miss(f, fine), json.loads(str(np.load(f)["code"]))
            w, r = json.loads(str(np.load(f)["worst"])), np.load(f)["read"]
            print(f"{case}: {m} rows, {n} shells, step 1/{inv}, code {sha[:8]}, {d[1]} common times\n   off the second code: " + ", ".join(f"{k} {v:.1e}" for k, v in d[0].items()))
            print("   solves: " + ", ".join(f"{k} {v:.1e}" for k, v in w.items()))
            top = r.max(0)
            print(f"   read back at {len(r)} times: engine's reader on rows no packet cuts H' {top[1]:.1e}, M' {top[2]:.1e}; the solve's rows, all H' {top[3]:.1e}, M' {top[4]:.1e}")
            if r.shape[1] > 6:                               # the runs made before junctions() and this count existed don't have it
                lost = int(r[:, 6].sum())
                print(f"   the jumps read from the rows on each side alone: no reading at {lost} of {len(r)} times, when the packets are too near each other. "
                      + (f"At the other {len(r) - lost}, off the packets' own by {top[5]:.1e} of themselves. " if lost < len(r) else "") + f"The shell balance holds to {w['shell balance']:.0e} at every stage")
            print("   the meeting off its exact law: " + ", ".join(f"{k[5:]} {v:.0e}" for k, v in json.loads(str(np.load(f)["meet"]))[0].items() if k.startswith("miss")), flush=True)
        (u, mu), (v, mv) = ((z["rows"], json.loads(str(z["meet"]))) for z in (np.load(coarse), np.load(fine)))
        e = np.abs(u - v[np.isin(np.round(v[:, 0], 9), np.round(u[:, 0], 9))]).max(0)
        print(f"{case}: the second code against itself refined, {json.loads(str(np.load(coarse)['code']))} to {json.loads(str(np.load(fine)['code']))} (points, steps a unit): "
              f"wall X {e[1]:.1e}, wall mass {e[2]:.1e}, r {max(e[4], e[9]):.1e}, p {max(e[5], e[10]):.1e}, S centre {e[14]:.1e}, N centre {e[15]:.1e}, meeting t {abs(mu[0]['t'] - mv[0]['t']):.1e}")


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(step=lambda: step(int(a[1]), int(a[2]), int(a[3]), float(a[4]), a[5], a[6]), second=lambda: second(int(a[1]), int(a[2]), float(a[3]), a[4], int(a[5]), a[6]), slices=lambda: slices(int(a[1]), int(a[2])), first=lambda: first(a[1]),
         table=lambda: table(a[1]))[a[0]]()
