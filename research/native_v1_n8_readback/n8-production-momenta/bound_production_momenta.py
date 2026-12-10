"""Bound the saved production momentum rates with stdlib interval arithmetic."""
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "n8-rate-ledger"))
from compare_instantaneous import (  # noqa: E402
    PP, PROD_SHA, REFERENCE_PAD, U, check, digest, oracle, p_derivative, plate, verified,
)

SOURCE = "86615700e88e63fa5d8e3857759b4b42d82b0a03"
VENDOR = "d6052d605673ce9d82cdc99b0df79855fa2ea215"
LEDGER_SHA = "b04fdd1cd71b973ccbc25cd2b25a7c7e01bf9c9af646695b7e86e10ac708d969"
LEDGER_RESULT_SHA = "1a792884fd3a7cce8d076ee5131e46284009232e60c67e5d8890439fb0bcde48"
FIELDS = {"PS": ("S", 0.0001, 0.00002),
          "PD": ("D", 0.0008, -0.00003),
          "Pi": ("phi", 0.1, 0.0003)}
# The absolute pad covers Decimal conversions and correctly rounded exp/sqrt
# on the restricted fixture argument ranges at 90 digits.
DECIMAL_PAD = Q("1e-78")
ARRAY_POWER_UNITS = 4
EXP_UNITS = 4


@dataclass(frozen=True)
class Interval:
    low: Q
    high: Q

    @classmethod
    def point(cls, value):
        return cls(Q(value), Q(value))

    def rounded(self, units=1):
        error = units * U * max(abs(self.low), abs(self.high))
        return Interval(self.low - error, self.high + error)

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __add__(self, other):
        return Interval(self.low + other.low, self.high + other.high).rounded()

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        products = [x*y for x in (self.low, self.high) for y in (other.low, other.high)]
        return Interval(min(products), max(products)).rounded()

    def __truediv__(self, other):
        check(other.low * other.high > 0, "interval divisor includes zero")
        quotients = [x/y for x in (self.low, self.high) for y in (other.low, other.high)]
        return Interval(min(quotients), max(quotients)).rounded()

    def power(self, exponent):
        check(self.low > 0 and exponent in (2, 3), "unexpected power operand")
        return Interval(self.low**exponent, self.high**exponent).rounded(ARRAY_POWER_UNITS)

    def exp(self):
        check(-1 < self.low <= self.high < 1, "unexpected exponential argument")
        return self.decimal_image(Decimal.exp).rounded(EXP_UNITS)

    def sqrt(self):
        check(Q(1, 2) < self.low <= self.high < 5, "unexpected sqrt argument")
        return self.decimal_image(Decimal.sqrt).rounded()

    def decimal_image(self, function):
        with localcontext() as ctx:
            ctx.prec = 90
            lo, hi = [Q(function(Decimal(x.numerator) / Decimal(x.denominator)))
                      for x in (self.low, self.high)]
        return Interval(lo - DECIMAL_PAD, hi + DECIMAL_PAD)

    def enclosed(self, value):
        return self.low <= value <= self.high

    def to_clock(self, anchor):
        return Interval(self.low / anchor, self.high / anchor)

    def endpoints(self):
        return [self.low, self.high]


def source_intervals(inputs):
    point = Interval.point
    one, three = point(1), point(3)
    s, d, phi = (point(inputs["scalars"][field][0]) for field in ("S", "D", "phi"))
    v0, beta, today = map(point, (8.242522415500654e-5, -0.04, 0.179055))
    kappa = point(float.fromhex("0x1.921fb54442d18p+4"))
    floor = point(0.10)
    present_dr = point(0.07)
    u = (point(-2) * beta * phi).exp()
    u0 = (point(-2) * beta * today).exp()
    lam = (kappa / (point(2) * floor * v0)) * (point(-4) * beta * today).exp()

    # BETA_S is zero, so exp(-2*BETA_S*phi)=1 and its phi gradient vanishes.
    gradients = {
        "PS": s + (lam / point(2)) * s.power(3) + point(1.5) * lam * s * d.power(2),
        "PD": -(u * d) + (lam / point(2)) * d.power(3) + point(1.5) * lam * s.power(2) * d,
        "Pi": -v0 * (-phi).exp() + kappa * (beta * u * d.power(2)),
    }

    stone0 = (one - present_dr) / (one + three*u0).sqrt()
    drain0 = present_dr / u0.sqrt()
    stone, drain = (one + three*u).sqrt(), u.sqrt()
    numerator = stone0 * three * u / stone + drain0 * drain
    denominator = stone0 * stone + drain0 * drain
    return gradients, beta * (numerator / denominator)


def derivative_intervals(values, weights, order):
    return [Interval(centre - radius, centre + radius)
            for centre, radius in p_derivative(values, weights, order)]


def validate(inputs, rates, input_bytes):
    geom = inputs["stage_geometry"]
    check(inputs["checkout"] == SOURCE and inputs["vendor"] == VENDOR
          and inputs["time"] == rates["temporal_steps"] == 0
          and rates["input_sha256"] == digest(input_bytes), "unexpected record identity")
    check([Q(r) for r in inputs["radius"]] == [Q(2*i + 1, 16) for i in range(8)],
          "unexpected grid")
    check(all(geom[field] == [1.0]*8 for field in ("a", "b", "X"))
          and geom["beta"] == [0.0]*8 and len(geom["alpha"]) == len(geom["K"]) == 8
          and all(0.5 <= a <= 2.0 for a in geom["alpha"]), "unexpected geometry")
    for name, (field, field_value, momentum_value) in FIELDS.items():
        check(inputs["scalars"][field] == [field_value]*8
              and inputs["scalars"][name] == [momentum_value]*8
              and len(rates["scalars"][name]) == 8, "unexpected scalar operand")
    dust = inputs["matter"]["dark_matter"]
    check(dust["momentum_r"] == [0.0]*8
          and len(dust["rest"]) == 8 and all(x > 0 for x in dust["rest"]),
          "unexpected dust operands")


def build_bounds(inputs, weights, *, captured_derivatives=None):
    geometry = inputs["stage_geometry"]
    alpha = list(map(Q, geometry["alpha"]))
    if captured_derivatives is None:
        alpha_d1 = derivative_intervals(alpha, weights, 1)
        metric_d1 = derivative_intervals([Q(1)]*8, weights, 1)
        ap, bp, xp = (metric_d1,)*3
    else:
        ap, bp, xp, alpha_d1 = (captured_derivatives[field + ".d1"]
                                for field in ("a", "b", "X", "alpha"))
    gradients, coupling = source_intervals(inputs)
    dust = inputs["matter"]["dark_matter"]["rest"]
    anchor = alpha[0]
    point = Interval.point
    result = {}
    for channel, (field, _, _) in FIELDS.items():
        values = list(map(Q, inputs["scalars"][field]))
        if captured_derivatives is None:
            d1 = derivative_intervals(values, weights, 1)
            d2 = derivative_intervals(values, weights, 2)
        else:
            d1, d2 = (captured_derivatives[field + f".f.d{order}"] for order in (1, 2))
        rows = []
        for i, r_value in enumerate(inputs["radius"]):
            r = Q(r_value)
            a = point(alpha[i])
            # invr=1 exactly. Keep the separate rounded metric-gradient
            # operations and addition order from scalar_system.one.
            metric_gradient = point(Q(1, 2))*ap[i] - bp[i] + xp[i]
            radial_factor = metric_gradient - point(2) / point(r)
            lap = a * (d2[i] - d1[i] * radial_factor)
            lapse_gradient = alpha_d1[i] * d1[i]
            trace = a * point(geometry["K"][i]) * point(inputs["scalars"][channel][i])
            potential = a * gradients[channel]
            enclosure = lap + trace + lapse_gradient - potential
            exchange = point(0)
            if channel == "Pi":
                # At rest W=1 and sqrt_gamma=r^2 exactly for this dyadic grid.
                rho = point(dust[i]) / point(r*r)
                exchange = a * coupling * rho
                enclosure = enclosure + exchange
            rows.append({
                "laplacian": lap.to_clock(anchor),
                "lapse_gradient": lapse_gradient.to_clock(anchor),
                "trace": trace.to_clock(anchor),
                "potential": (-potential).to_clock(anchor),
                "exchange": exchange.to_clock(anchor),
                "total": enclosure.to_clock(anchor),
            })
        result[channel] = rows
    return result


def score(bounds, inputs, rates):
    reference = oracle()
    alpha = list(map(Q, inputs["stage_geometry"]["alpha"]))
    anchor = alpha[0]
    weights = [Q((i+1)**3 - i**3, 8**3) for i in range(8)]
    report = {}
    for channel, terms in bounds.items():
        rows = []
        obs = [Q(value)/anchor for value in rates["scalars"][channel]]
        for i, (value, term) in enumerate(zip(obs, terms, strict=True)):
            ratio = alpha[i] / anchor
            target = ratio * reference[channel]
            allowed = term["total"]
            radius = max(abs(allowed.low-target), abs(allowed.high-target)) + ratio*REFERENCE_PAD
            rows.append({
                "observed": value, "reference": target, "difference": value-target,
                "reference_radius": radius, "contained": allowed.enclosed(value),
                **{name: enclosure.endpoints() for name, enclosure in term.items()},
            })
        report[channel] = {
            "rows": rows,
            "domain_difference": sum(w*x["difference"] for w, x in zip(weights, rows, strict=True)),
            "domain_radius": sum(w*x["reference_radius"] for w, x in zip(weights, rows, strict=True)),
        }
    return report


def compare_native(report, archive):
    ledger = verified(archive, LEDGER_SHA)
    raw = ledger["n8-rate-ledger/instantaneous-rate-ledger.json"]
    check(digest(raw) == LEDGER_RESULT_SHA, "unexpected saved instantaneous ledger")
    native = json.loads(raw)["scalar"]

    def exact(record):
        return Q(record["exact"])

    def compare(n_error, n_radius, p_error, p_radius):
        # Each kernel retains its own lapse-weighted reference for its
        # spatial representation. Compare the reference-adjusted errors.
        delta = exact(n_error) - p_error
        radius = exact(n_radius) + p_radius
        return {"difference": delta, "radius": radius, "contained": abs(delta) <= radius}

    result = {}
    for channel, production in report.items():
        other = native[channel]["native"]
        result[channel] = {
            "rows": [compare(ne, nb, p["difference"], p["reference_radius"])
                     for ne, nb, p in zip(other["errors"], other["bounds"],
                                          production["rows"], strict=True)],
            "domain": compare(other["global_error"], other["global_bound"],
                              production["domain_difference"], production["domain_radius"]),
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="exact N8-production-stage0-evidence.zip")
    parser.add_argument("output", type=Path, help="new JSON output path")
    parser.add_argument("--ledger", type=Path, help="exact N8-instantaneous-rate-ledger.zip")
    args = parser.parse_args()
    data = verified(args.archive, PROD_SHA)
    input_bytes = data[PP + "inputs.json"]
    inputs, rates = json.loads(input_bytes), json.loads(data[PP + "rates.json"])
    validate(inputs, rates, input_bytes)
    conditions = json.loads(data["i5-evidence/production-stencil-conditions.json"])
    check(conditions["elementary_function_checks"] == "passed", "missing archived preflight")
    bounds = build_bounds(inputs, conditions["weights"])
    report = score(bounds, inputs, rates)
    passed = all(row["contained"] for channel in report.values() for row in channel["rows"])
    output = {
        "scope": "frozen production N=8, shared proper-time clock at r=1/16",
        "archive_sha256": PROD_SHA,
        "inputs_sha256": digest(input_bytes),
        "rates_sha256": digest(data[PP + "rates.json"]),
        "conditions": {
            "outer_weights": "archived selected-profile weights apply to stage-0 operands",
            "array_power_relative_units": ARRAY_POWER_UNITS,
            "exp_relative_units": EXP_UNITS,
            "unit_roundoff": U,
            "basic_float_operations": "binary64 round-to-nearest; normal values or exact zeros",
        },
        "channels": report,
    }
    if args.ledger:
        comparison = compare_native(report, args.ledger)
        passed = passed and all(channel["domain"]["contained"]
                                and all(row["contained"] for row in channel["rows"])
                                for channel in comparison.values())
        output["native_comparison"] = {
            "archive_sha256": LEDGER_SHA, "result_sha256": LEDGER_RESULT_SHA,
            "channels": comparison,
        }
    output["status"] = "conditional_match" if passed else "outside_enclosure"
    with args.output.open("x", encoding="utf-8") as file:
        json.dump(plate(output), file, indent=2)
        file.write("\n")
    check(passed, "saved momentum rate or comparison outside its enclosure")


if __name__ == "__main__":
    main()
