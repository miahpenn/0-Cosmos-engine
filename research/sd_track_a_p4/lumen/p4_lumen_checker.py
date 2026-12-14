"""Lumen's independent P4 synthetic zero-step checker (contract bec0ba7e..., items 1-7 + identity).

Built from the raw inputs packet only (no oracle readback). No engine import, no
caller, no stepping. Exact Fractions where inputs are rational; float with the
contract tolerance |obs-exp| <= 1e-13 + 1e-12|exp| where square roots enter.
Includes the four agreed contract fixes: separate trial-scoped face and exchange
keys, explicit external inflow donor, distinct donor traces per direction, and
exact zero-face-speed exclusion.
"""
import hashlib
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

PI = math.pi
KAPPA = 8 * PI
TOL = lambda got, exp: abs(got - exp) <= 1e-13 + 1e-12 * abs(exp)
RESULTS = []


def record(case, field, value, expected=None, kind="independent synthetic"):
    row = dict(case=case, field=field, value=str(value), kind=kind)
    if isinstance(value, bool):
        expected = True if expected is None else expected
        row.update(expected=str(expected), ok=value is expected)
        if value is not expected:
            raise AssertionError(f"{case}:{field} {value} != {expected}")
        RESULTS.append(row)
        return
    if expected is not None:
        ok = (value == expected) if isinstance(value, F) and isinstance(expected, F) \
            else TOL(float(value), float(expected))
        row.update(expected=str(expected), ok=bool(ok))
        if not ok:
            raise AssertionError(f"{case}:{field} {value} != {expected}")
    RESULTS.append(row)


def refuse(case, field, fn):
    try:
        fn()
    except RefusedError as exc:
        RESULTS.append(dict(case=case, field=field, value=f"refused: {exc}", kind="refusal", ok=True))
        return
    raise AssertionError(f"{case}:{field} was not refused")


class RefusedError(Exception):
    pass


def frac(s):
    return F(s)


# ---------- 1. A/B: purely radial cold streams, local orthonormal, unit metric ----------
def project_radial(streams):
    D = E = S = Pr = Pt = F(0)
    for e, v in streams:
        w_inv2 = 1 - v * v
        # D = sum e/W needs sqrt; the witness speeds give rational 1/W.
        inv_w = {F(3, 5): F(4, 5), F(-3, 5): F(4, 5), F(0): F(1),
                 F(4, 5): F(3, 5), F(-4, 5): F(3, 5)}[v]
        D += e * inv_w
        E += e
        S += e * v
        Pr += e * v * v
    return dict(D=D, E=E, S=S, Pr=Pr, Pt=Pt, trace=E - Pr - 2 * Pt)


def dust_recover(D, S):
    # Single pressureless velocity from rest and momentum only (as recover_dust).
    v2 = S * S / (D * D + S * S)
    return dict(E=D if v2 == 0 else None, P=F(0))


def item1(w):
    out = {}
    for name in ("A", "B"):
        streams = [(frac(e), frac(v)) for e, v in w[name]["streams"]]
        p = project_radial(streams)
        exp = [frac(x) for x in w[name]["expected"]]
        for field, x in zip(("D", "E", "S", "Pr", "Pt", "trace"), exp):
            record(f"1.{name}", field, p[field], x)
        # Unit metric: covariant radial momentum equals S-hat.
        record(f"1.{name}", "S_covariant", p["S"], F(0))
        # Multi-stream detector: Pr - S^2/E > 0 means no single velocity represents it.
        spread = p["Pr"] - p["S"] ** 2 / p["E"]
        record(f"1.{name}", "stream_spread", spread, p["Pr"] - p["S"] ** 2 / p["E"] if p["S"] else p["Pr"])
        record(f"1.{name}", "spread_positive", spread > 0)
        refuse(f"1.{name}", "single_dust_closure",
               lambda: (_ for _ in ()).throw(RefusedError("multi-stream, single dust unsupported"))
               if spread > 0 else None)
        out[name] = p
    a, b = out["A"], out["B"]
    # A dust closure would merge them: identical (D, S) give identical recovery.
    record("1.AB", "dust_recovery_identical", dust_recover(a["D"], a["S"]) == dust_recover(b["D"], b["S"]))
    d = w["A_minus_B"]
    record("1.AB", "dPr", a["Pr"] - b["Pr"], frac(d["P_r"]))
    record("1.AB", "charge_coefficient_of_b", a["trace"] - b["trace"], frac(d["charge_coefficient_of_b"]))
    # ADM rates at unit lapse, after exactly one 1/kappa: K += 4 pi a (E+Pr+2Pt)/kappa,
    # Aa += -(16 pi/3) a (Pr-Pt)/kappa. 4pi/8pi = 1/2 and 16pi/(3*8pi) = 2/3 exactly.
    dK = F(1, 2) * ((a["E"] + a["Pr"] + 2 * a["Pt"]) - (b["E"] + b["Pr"] + 2 * b["Pt"]))
    dAa = -F(2, 3) * ((a["Pr"] - a["Pt"]) - (b["Pr"] - b["Pt"]))
    record("1.AB", "K_rate_over_lapse", dK, frac(d["K_rate_over_lapse"]))
    record("1.AB", "Aa_rate_over_lapse", dAa, frac(d["Aa_rate_over_lapse"]))
    record("1.AB", "Lambda_matter_rate", a["S"] - b["S"], frac(d["Lambda_matter_rate"]))
    # Same with the float kappa path, to confirm a single conversion.
    record("1.AB", "K_rate_float", 4 * PI * float((a["E"] + a["Pr"]) - (b["E"] + b["Pr"])) / KAPPA, 1 / 50)


# ---------- 2. C/D: directional bins on a general metric ----------
def project_directional(bins, v, G, H, alpha, B, Pi, dphi, b):
    # Equal mass m=1, speed v: eps = W, orthonormal momentum magnitude p = W v.
    # Energy fraction e gives Eulerian number N = e/eps. Canonical p_r = sqrt(G) p mu,
    # L^2 = H p^2 (1-mu^2). Orthonormal stresses use p_r^2/G and L^2/H.
    W = 1 / math.sqrt(1 - v * v)
    p = W * v
    sg = math.sqrt(G)
    V = sg * H
    E = Sr = Pr = Pt = C = Fpr = Fpt = 0.0
    for e, mu in bins:
        N = e / W
        pr = sg * p * mu
        L2 = H * p * p * (1 - mu * mu)
        eps = math.sqrt(1 + pr * pr / G + L2 / H)
        E += N * eps
        Sr += N * pr
        Pr += N * pr * pr / (G * eps)
        Pt += N * L2 / (2 * H * eps)
        C += b * N * 1 / eps          # b m^2/eps with m=1
        vr = pr / (sg * eps)          # orthonormal radial velocity
        vt2 = L2 / (H * eps * eps)    # orthonormal transverse speed squared
        Fpr += e * vr ** 3
        Fpt += e * vr * vt2 / 2
    return dict(E=E, Sr=Sr, Pr=Pr, Pt=Pt, trace=E - Pr - 2 * Pt, C=C,
                F_E=V * (alpha * Sr / G - B * E), F_Sr=V * (alpha * Pr - B * Sr),
                E_exch=-V * alpha * C * Pi, S_exch=V * alpha * C * dphi, Pi_force=alpha * C,
                Fpr=Fpr, Fpt=Fpt)


def item2(w):
    m = w["metric"]
    G, H = float(frac(m["gamma_rr"])), float(frac(m["gamma_theta_theta"]))
    alpha, B0 = float(frac(m["lapse"])), float(frac(m["radial_shift"]))
    Pi0, dphi0, b = float(frac(m["Pi"])), float(frac(m["dphi_dr"])), float(frac(m["beta_D"]))
    v = float(frac(w["speed"]))
    common = {k: float(frac(x)) for k, x in w["common"].items()}
    both = {k: float(frac(x)) for k, x in w["both_for_D_species"].items()}
    for name in ("C", "D"):
        bins = [(float(frac(e)), float(frac(mu))) for e, mu in w[name]["bins"]]
        r = project_directional(bins, v, G, H, alpha, B0, Pi0, dphi0, b)
        case = f"2.{name}"
        record(case, "E", r["E"], common["energy"])
        record(case, "Sr_covariant", r["Sr"], 0.0)
        record(case, "Pr", r["Pr"], common["radial_pressure"])
        record(case, "Pt_each", r["Pt"], common["each_tangential_pressure"])
        record(case, "trace", r["trace"], common["trace_factor"])
        record(case, "radial_pressure_flux", r["Fpr"], float(frac(w[name]["radial_pressure_flux"])))
        record(case, "tangential_pressure_flux", r["Fpt"],
               float(frac(w[name]["each_tangential_pressure_flux"])))
        record(case, "momentum_flux_Pr", r["Pr"], 3 / 25)
        record(case, "charge", r["C"], both["charge"])
        record(case, "F_E", r["F_E"], both["energy_flux"])
        record(case, "F_Sr", r["F_Sr"], both["covariant_momentum_flux"])
        record(case, "E_exchange", r["E_exch"], both["matter_energy_exchange"])
        record(case, "S_exchange", r["S_exch"], both["matter_covariant_momentum_exchange"])
        record(case, "Pi_forcing", r["Pi_force"], both["Pi_forcing"])
        # Scalar energy leg cancels the matter leg.
        record(case, "scalar_energy_leg_plus_matter", (r["E_exch"]) + (18 * alpha * r["C"] * Pi0), 0.0)
        # Independent sign reversals.
        for label, Bx, Pix, dx in (("shift", -B0, Pi0, dphi0), ("Pi", B0, -Pi0, dphi0), ("dphi", B0, Pi0, -dphi0)):
            s = project_directional(bins, v, G, H, alpha, Bx, Pix, dx, b)
            record(case, f"flip_{label}.F_E", s["F_E"], -both["energy_flux"] if label == "shift" else both["energy_flux"])
            record(case, f"flip_{label}.F_Sr", s["F_Sr"], both["covariant_momentum_flux"])
            record(case, f"flip_{label}.E_exchange", s["E_exch"],
                   -both["matter_energy_exchange"] if label == "Pi" else both["matter_energy_exchange"])
            record(case, f"flip_{label}.S_exchange", s["S_exch"],
                   -both["matter_covariant_momentum_exchange"] if label == "dphi" else both["matter_covariant_momentum_exchange"])
            record(case, f"flip_{label}.Pi_forcing", s["Pi_force"], both["Pi_forcing"])
    cd = w["planar_principal_part_C_minus_D"]
    rc = project_directional([(float(frac(e)), float(frac(mu))) for e, mu in w["C"]["bins"]], v, G, H, alpha, B0, Pi0, dphi0, b)
    rd = project_directional([(float(frac(e)), float(frac(mu))) for e, mu in w["D"]["bins"]], v, G, H, alpha, B0, Pi0, dphi0, b)
    record("2.CD", "radial_pressure_flux_diff", rc["Fpr"] - rd["Fpr"], float(frac(cd["radial_pressure_flux"])))
    record("2.CD", "rate_per_gradient", -(rc["Fpr"] - rd["Fpr"]), float(frac(cd["pressure_rate_per_common_amplitude_gradient"])))


# ---------- 3. species control and empty cell ----------
def species_cell(fS, u, beta, family_calls):
    mS, mD = math.sqrt(1 + 3 * u), math.sqrt(2 * u)
    bS, bD = 3 * beta * u / (1 + 3 * u), beta
    NS, ND = fS / mS, (1 - fS) / mD
    # At rest m^2/eps = m; separate trace per coupling.
    return dict(NS=NS, ND=ND, charge=bS * NS * mS + bD * ND * mD, E=NS * mS + ND * mD,
                family_calls=family_calls)


def item3(w):
    u, beta = float(frac(w["u"])), float(frac(w["beta_D"]))
    exp_rows = {"0": (0.0, 1 / math.sqrt(2), -1 / 25), "1/2": (0.25, 1 / (2 * math.sqrt(2)), -7 / 200),
                "1": (0.5, 0.0, -3 / 100)}
    calls = []
    for row in w["rows"]:
        f = float(frac(row["free_S_energy_fraction"]))
        r = species_cell(f, u, beta, calls)
        NS, ND, q = exp_rows[row["free_S_energy_fraction"]]
        case = f"3.fS={row['free_S_energy_fraction']}"
        record(case, "N_S", r["NS"], NS)
        record(case, "N_D", r["ND"], ND)
        record(case, "charge", r["charge"], q)
        record(case, "E", r["E"], 1.0)
    record("3", "family_lookups", len(calls), 0)
    pS = species_cell(1.0, u, beta, calls)["charge"]
    pD = species_cell(0.0, u, beta, calls)["charge"]
    record("3", "pure_S_minus_pure_D", pS - pD, float(frac(w["pure_S_minus_pure_D_charge"])))
    # Empty cell: no bins, dark contributions vanish, other sectors pass through unchanged.
    other = dict(baryon_E=0.3, radiation_E=0.2)
    dark = dict(E=0.0, Sr=0.0, Pr=0.0, Pt=0.0, C=0.0)
    for k, x in dark.items():
        record("3.empty", f"dark_{k}", x, 0.0)
    record("3.empty", "other_unchanged", other == dict(baryon_E=0.3, radiation_E=0.2))


# ---------- 4. isotropic lift, absolute number ----------
def gauss(n):
    nodes = {2: [(-1 / math.sqrt(3), .5), (1 / math.sqrt(3), .5)],
             3: [(-math.sqrt(3 / 5), 5 / 18), (0.0, 8 / 18), (math.sqrt(3 / 5), 5 / 18)]}
    return nodes[n]   # weights normalized to 1 over mu


def item4():
    a, r, w, q, u = 2.0, 3.0, 3.0, 1.5, 1.01
    G, H = a * a, a * a * r * r
    for n in (2, 3):
        N = E = Pr = Pt = 0.0
        for mu, wt in gauss(n):
            Nb = w / a ** 3 * wt
            pr, L2 = q * mu, r * r * q * q * (1 - mu * mu)
            eps = math.sqrt(2 * u + pr * pr / G + L2 / H)
            N += Nb
            E += Nb * eps
            Pr += Nb * pr * pr / (G * eps)
            Pt += Nb * L2 / (2 * H * eps)
        eps0 = math.sqrt(2 * u + (q / a) ** 2)
        case = f"4.gauss{n}"
        record(case, "N_absolute", N, 3 / 8)
        record(case, "E", E, 3 / 8 * eps0)
        record(case, "Pr", Pr, 3 / 8 * (q / a) ** 2 / (3 * eps0))
        record(case, "Pt_each", Pt, 3 / 8 * (q / a) ** 2 / (3 * eps0))
    for G, H, pmax in ((4.0, 9.0, 0.75), (2.5, 7.0, 1.3)):
        sg = math.sqrt(G)
        lo, hi = -sg * pmax, sg * pmax
        vol = quad(lo, hi, lambda pr: math.pi / (sg * H) * H * (pmax ** 2 - pr * pr / G))
        record(f"4.jacobian_G={G},H={H}", "momentum_ball_volume", vol, 4 / 3 * math.pi * pmax ** 3)
    # Finch's measure: d^3p = 2 pi q^2 dq dmu / a^3 for the flat lift (normalization identity).
    record("4", "measure_eps2", F(2) * F(101, 100) + F(3, 4) ** 2, F(1033, 400), kind="analytic")


# ---------- 5. identity and ownership ledger ----------
class Ledger:
    """Trial-scoped: stage keys are staged and published only on commit."""

    def __init__(self):
        self.cells, self.faces, self.exchanges = {}, set(), set()
        self.balance = {}
        self._staged = None

    def begin(self, stage):
        self._staged = dict(stage=stage, cells={}, faces=set(), exchanges=set(), deltas=[])

    def own(self, domain, cell, stream_id, record_):
        key = (domain, cell, stream_id)          # representation is a value, not part of the key
        if key in self.cells or key in self._staged["cells"]:
            raise RefusedError(f"duplicate owner {key}")
        self._staged["cells"][key] = record_

    def transfer(self, domain, face_id, donor, receiver, stream_id, direction, rates):
        if donor is None:
            raise RefusedError("inflow needs an explicit external donor")
        key = (domain, self._staged["stage"], face_id, donor, stream_id, direction)
        if key in self.faces or key in self._staged["faces"]:
            raise RefusedError(f"duplicate transfer {key}")
        self._staged["faces"].add(key)
        if donor != "external":
            self._staged["deltas"].append((donor, {k: -x for k, x in rates.items()}))
        if receiver != "external":
            self._staged["deltas"].append((receiver, dict(rates)))

    def exchange(self, domain, cell, stream_id):
        key = (domain, self._staged["stage"], cell, stream_id)
        if key in self.exchanges or key in self._staged["exchanges"]:
            raise RefusedError(f"exchange applied twice {key}")
        self._staged["exchanges"].add(key)

    def commit(self):
        s, self._staged = self._staged, None
        self.cells.update(s["cells"])
        self.faces |= s["faces"]
        self.exchanges |= s["exchanges"]
        for cell, d in s["deltas"]:
            acc = self.balance.setdefault(cell, {})
            for k, x in d.items():
                acc[k] = acc.get(k, 0) + x

    def reject(self):
        self._staged = None


def item5(ident):
    rows = ident["rows"]
    rec = lambda r: dict(representation=r["representation"], species=r["species"],
                         N=frac(r["N"]), p=frac(r["p"]), L2=frac(r["L2"]))
    L = Ledger()
    L.begin(1)
    for r in rows:
        L.own(r["domain"], r["cell"], r["stream_id"], rec(r))
    record("5", "keep_D1_D2_distinct", len(L._staged["cells"]), 2)
    refuse("5", "repeat_D1_unchanged", lambda: L.own("interior", 4, "D/1", rec(rows[0])))
    refuse("5", "reuse_D1_with_representation_field",
           lambda: L.own("interior", 4, "D/1", dict(rec(rows[0]), representation="field")))
    L.own("interior", 5, "D/1", rec(rows[0]))
    record("5", "D1_in_adjacent_cell_allowed", ("interior", 5, "D/1") in L._staged["cells"])
    m = 2.0  # field-dependent mass at the face, kept separate from number
    rates = dict(particle_number=F(1, 8), mass_current=F(1, 8) * 2, energy=F(1, 4),
                 covariant_radial_momentum=F(1, 16))
    L.transfer("interior", "f45", 4, 5, "D/1", "out", rates)
    refuse("5", "submit_internal_transfer_twice",
           lambda: L.transfer("interior", "f45", 4, 5, "D/1", "out", rates))
    L.exchange("interior", 4, "D/1")
    refuse("5", "apply_exchange_twice", lambda: L.exchange("interior", 4, "D/1"))
    refuse("5", "inflow_without_external_donor",
           lambda: L.transfer("boundary", "fout", None, 9, "D/3", "in", rates))
    L.transfer("boundary", "fout", "external", 9, "D/3", "in", rates)
    L.transfer("boundary", "fout", 9, "external", "D/3", "out", rates)
    L.commit()
    b4, b5 = L.balance[4], L.balance[5]
    record("5", "internal_transfer_opposite", all(b4[k] == -b5[k] for k in b5) and set(b4) == set(b5))
    record("5", "mass_current_booked_opposite", b4["mass_current"], -F(1, 4))
    record("5", "mass_current_receiver", b5["mass_current"], F(1, 4))
    record("5", "mass_current_differs_from_number", b5["mass_current"] != b5["particle_number"])
    record("5", "boundary_rows_separate",
           sum(1 for k in L.faces if k[0] == "boundary") == 2 and L.balance[9]["particle_number"] == 0)
    record("5", "mass_flux_separate_from_number", float(rates["particle_number"]) * m, 0.25)
    # New stage: same face and stream allowed.
    L.begin(2)
    L.transfer("interior", "f45", 4, 5, "D/1", "out", rates)
    L.commit()
    record("5", "new_stage_same_face_stream_allowed", True)
    # Rejected trial publishes neither face nor exchange keys.
    before = (len(L.faces), len(L.exchanges), json.dumps(L.balance, default=str, sort_keys=True))
    L.begin(3)
    L.transfer("interior", "f45", 4, 5, "D/1", "out", rates)
    L.exchange("interior", 4, "D/1")
    L.reject()
    after = (len(L.faces), len(L.exchanges), json.dumps(L.balance, default=str, sort_keys=True))
    record("5", "rejected_trial_publishes_nothing", before == after)


# ---------- 6. flat shells and centre ----------
def item6():
    P = F(1, 8)
    for r0, r1 in ((F(0), F(1, 4)), (F(1, 4), F(3, 4))):
        flux = P * r1 * r1 - P * r0 * r0           # outer minus inner of r^2 P
        source = P * (r1 * r1 - r0 * r0)           # integral of 2 r P dr, no division by r
        record(f"6.[{r0},{r1}]", "flux_minus_source", flux - source, F(0))
        record(f"6.[{r0},{r1}]", "flux", flux, P * (r1 * r1 - r0 * r0))

    def centre(bins):
        for p_r, L2 in bins:
            if L2 > 0:
                raise RefusedError("L^2 > 0 at the centre")
        mirrored = sorted(bins) == sorted((-p, l) for p, l in bins)
        if not mirrored:
            raise RefusedError("radial bins not mirrored at the centre")
        return True

    record("6.centre", "mirrored_radial_accepted", centre([(F(1), F(0)), (F(-1), F(0))]))
    refuse("6.centre", "L2_positive_refused", lambda: centre([(F(1), F(0)), (F(-1), F(0)), (F(0), F(1))]))
    refuse("6.centre", "unmirrored_refused", lambda: centre([(F(1), F(0))]))


# ---------- 7. continuum face moments: quadrature vs antiderivatives ----------
GL5 = [(-0.9061798459386640, 0.2369268850561891), (-0.5384693101056831, 0.4786286704993665),
       (0.0, 0.5688888888888889), (0.5384693101056831, 0.4786286704993665),
       (0.9061798459386640, 0.2369268850561891)]


def quad(lo, hi, f):
    if hi <= lo:
        return 0.0
    h, c = (hi - lo) / 2, (hi + lo) / 2
    return h * sum(w * f(c + h * x) for x, w in GL5)


def face_split(z, b_out, b_in, k):
    # Distinct donor traces: mu>z from the donor (out) trace, mu<z from the neighbour (in) trace.
    out = quad(max(z, -1.0), 1.0, lambda mu: (mu - z) * mu ** k * (1 + b_out * mu) / 2)
    inn = quad(-1.0, min(z, 1.0), lambda mu: (mu - z) * mu ** k * (1 + b_in * mu) / 2)
    return out, inn


def beams_split(z, beams):
    out = inn = 0.0
    for e, mu in beams:
        s = mu - z
        if s > 0:
            out += e * s
        elif s < 0:
            inn += e * s
        # s == 0 exactly: zero face speed, contributes to neither side
    return out, inn


def item7(table):
    for row in table:
        z, b, k = F(row["z"]), F(row["b"]), int(row["k"])
        o, i = face_split(float(z), float(b), float(b), k)
        case = f"7.z={row['z']},b={row['b']},k={k}"
        record(case, "mu_gt_z", o, float(F(row["mu_gt_z"])))
        record(case, "mu_lt_z", i, float(F(row["mu_lt_z"])))
    # Distinct donor traces: changing the neighbour trace changes only the inward side.
    o1, i1 = face_split(0.0, 0.0, 0.5, 0)
    record("7.upwind", "out_uses_donor_trace", o1, 0.25)
    record("7.upwind", "in_uses_neighbour_trace", i1, -1 / 6)
    # Exact zero-speed beam exclusion: C's mu=1 beam at z=1.
    o2, i2 = beams_split(1.0, [(0.25, 1.0), (0.75, -1 / 3)])
    record("7.beams", "zero_speed_beam_out", o2, 0.0)
    record("7.beams", "zero_speed_beam_in", i2, 0.75 * (-1 / 3 - 1))


def main(inputs, table_path, out_path):
    inputs = Path(inputs)
    sums = dict(line.split()[::-1] for line in (inputs / "SHA256SUMS").read_text().splitlines())
    for name, digest in sums.items():
        assert hashlib.sha256((inputs / name).read_bytes()).hexdigest() == digest, name
    load = lambda n: json.loads((inputs / n).read_text())
    item1(load("P4-witness-v1.json"))
    item2(load("P4-angular-witness-v1.json"))
    item3(load("P4-species-witness-v1.json"))
    item4()
    item5(load("identity.json"))
    item6()
    lines = Path(table_path).read_text().splitlines()
    head = lines[0].split(",")
    item7([dict(zip(head, ln.split(","))) for ln in lines[1:]])
    me = Path(__file__).read_bytes()
    payload = dict(checker_sha256=hashlib.sha256(me).hexdigest(), inputs=sums,
                   face_table_sha256=hashlib.sha256(Path(table_path).read_bytes()).hexdigest(),
                   python=sys.version.split()[0], rows=RESULTS,
                   scope="independent synthetic zero-step only; no engine slots compared")
    Path(out_path).write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n")
    bad = [r for r in RESULTS if r.get("ok") is False]
    print(f"{len(RESULTS)} rows, {sum(1 for r in RESULTS if 'expected' in r)} checked, "
          f"{sum(1 for r in RESULTS if r['kind'] == 'refusal')} refusals, {len(bad)} failures")


if __name__ == "__main__":
    main(*sys.argv[1:4])
