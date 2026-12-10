"""Recover identifiable N=8 operand combinations from archived readbacks."""
from fractions import Fraction as Q
from math import gcd, inf, isfinite, lcm, nextafter
from pathlib import Path
import argparse
import json
import sys

DEFAULT_REVIEW = Path(__file__).resolve().parent.parent


def rn(x):
    """Round one exact rational to binary64."""
    return Q(float(x))


def rounding_cell(output):
    y = float(output)
    if not isfinite(y) or y == 0:
        raise ValueError("expected finite nonzero fixture output")
    return [(Q(nextafter(y, direction)) + Q(y)) / 2 for direction in (-inf, inf)]


def inverse_affine(output, scale=1, offset=0):
    """Binary64 x for which RN(scale*x + offset) is the saved output."""
    y = Q(output)
    low, high = sorted((x-offset)/scale for x in rounding_cell(y))
    x = float(low)
    if Q(x) < low:
        x = nextafter(x, inf)
    points = set()
    for _ in range(128):
        if Q(x) > high:
            return points
        if rn(scale*Q(x) + offset) == Q(y):
            points.add(Q(x))
        x = nextafter(x, inf)
    raise ValueError("fixture inverse spans more than 128 binary64 values")


def dust_exchange_candidates(inputs, rates, i):
    r = Q(inputs["radius"][i])
    rest = Q(inputs["matter"]["dark_matter"]["rest"][i])
    density = rn(rest / r**2)
    phi_dot = Q(rates["scalars"]["phi"][i])
    alpha = Q(inputs["stage_geometry"]["alpha"][i])
    if phi_dot != rn(alpha * Q(inputs["scalars"]["Pi"][i])):
        raise ValueError("saved field rate differs from the flat zero-shift identity")
    dust_energy = Q(rates["matter"]["dark_matter"]["energy_t"][i])
    # On the flat rest slice the remaining source is -r² RN(RN(beta*rho)*phi_dot).
    betas = {
        b for qt in inverse_affine(dust_energy, scale=-r**2)
        for product in inverse_affine(qt, scale=phi_dot)
        for b in inverse_affine(product, scale=density)
    }
    if not betas:
        raise ValueError("DM rate did not bind any effective coupling values")
    return density, betas, {rn(rn(alpha*b)*density) for b in betas}


def known_inner_terms(inputs, weights, derivative, channel, field):
    geo = inputs["stage_geometry"]
    alpha = list(map(Q, geo["alpha"]))
    alpha_p = derivative(alpha, weights, 1)
    metric_p = derivative([Q(1)]*8, weights, 1)
    values = list(map(Q, inputs["scalars"][field]))
    df, ddf = (derivative(values, weights, order) for order in (1, 2))
    for i in range(6):
        r = Q(inputs["radius"][i])
        fp, fpp = df[i][0], ddf[i][0]
        md = metric_p[i][0]
        bracket = rn(rn(rn(md/2 - md) + md) - rn(Q(2)/r))
        lap = rn(alpha[i] * rn(fpp-rn(fp*bracket)))
        drift = rn(alpha_p[i][0] * fp)
        trace = rn(rn(alpha[i]*Q(geo["K"][i]))*Q(inputs["scalars"][channel][i]))
        yield rn(rn(lap+trace)+drift)


def possible_gradient(y, summed, alpha, exchanges, coupled):
    baseline = {x for exchange in exchanges for x in inverse_affine(y, offset=exchange)} if coupled else {y}
    return {
        grad for net in baseline
        for potential in inverse_affine(net, scale=-1, offset=summed)
        for grad in inverse_affine(potential, scale=alpha)
    }


def outer_summed_endpoints(y, alpha, grads, exchanges, coupled):
    baseline = {x for exchange in exchanges for x in inverse_affine(y, offset=exchange)} if coupled else {y}
    return [endpoint+rn(alpha*grad) for net in baseline for grad in grads
            for endpoint in rounding_cell(net)]


def weights_visibility(alpha, weights):
    outer_alpha = alpha[3:]
    null = [outer_alpha[1]-outer_alpha[2], outer_alpha[2]-outer_alpha[0],
            outer_alpha[0]-outer_alpha[1], Q(0), Q(0)]
    common = lcm(*(x.denominator for x in null))
    integer = [int(x*common) for x in null]
    factor = gcd(*integer)
    if factor == 0:
        raise ValueError("fixture lapse columns do not support this control")
    null = [Q(x//factor, 2**49) for x in integer]
    if not any(null) or sum(null) or sum(x*y for x,y in zip(null, outer_alpha, strict=True)):
        raise ValueError("null direction failed exact constant and lapse products")
    rows = {}
    for role, data in weights.items():
        i, order = map(int, role.split(":"))
        original = [Q(float.fromhex(x)) for x in data["weights"]]
        for sign in (1, -1):
            delta = [sign * x for x in null]
            alternate = [x+dx for x,dx in zip(original,delta,strict=True)]
            if all(rn(x)==x for x in alternate):
                break
        else:
            raise ValueError("alternate coefficient is not representable")
        errors = [sum(w*(j-i)**n for j,w in enumerate(original,3)) -
                  (1 if n==order==1 else 2 if n==order==2 else 0) for n in range(5)]
        changes = [sum(dw*(j-i)**n for j,dw in enumerate(delta,3)) for n in range(5)]
        if not any(changes):
            raise ValueError("control did not change the polynomial moments")
        rows[role] = {"weights_hex": data["weights"],
                      "alternate_hex": [float(x).hex() for x in alternate],
                      "exact_moment_residuals": errors,
                      "moment_shifts": changes}
    return {"exact_null_direction": null, "rows": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reader-root", type=Path, default=DEFAULT_REVIEW)
    args = parser.parse_args()
    sys.path.insert(0, str(args.reader_root / "n8-production-momenta"))
    from bound_production_momenta import (FIELDS, PP, PROD_SHA, digest, oracle,
                                          p_derivative, plate, validate, verified)

    data = verified(args.archive, PROD_SHA)
    input_bytes, rate_bytes = data[PP+"inputs.json"], data[PP+"rates.json"]
    inputs, rates = json.loads(input_bytes), json.loads(rate_bytes)
    validate(inputs, rates, input_bytes)
    weights = json.loads(data["i5-evidence/production-stencil-conditions.json"])["weights"]
    geo = inputs["stage_geometry"]
    alpha = list(map(Q, geo["alpha"]))
    exchange_rows = [dust_exchange_candidates(inputs,rates,i) for i in range(8)]
    exchange = [sorted(x[-1]) for x in exchange_rows]
    common_beta = set.intersection(*(x[1] for x in exchange_rows))
    if not common_beta:
        raise ValueError("saved dust rows admit no common effective coupling")
    o = oracle()
    ideal = {"PS": o["U_S"], "PD": o["U_D"], "Pi": o["kappa"]*o["U_phi"]}
    channels = {}
    for ch, (field, _, _) in FIELDS.items():
        saved = list(map(Q, rates["scalars"][ch]))
        coupled = ch == "Pi"
        candidates = [possible_gradient(saved[i], summed, alpha[i], exchange[i], coupled)
                      for i, summed in enumerate(known_inner_terms(inputs, weights, p_derivative,ch,field))]
        common = set.intersection(*candidates)
        if not common:
            raise ValueError(f"no repeatable assembled gradient fits all interior rows: {ch}")
        outer = []
        for i in (6,7):
            sums = outer_summed_endpoints(saved[i], alpha[i], common, exchange[i], coupled)
            trace = rn(rn(alpha[i]*Q(geo["K"][i]))*Q(inputs["scalars"][ch][i]))
            corrections = [(value-trace)/alpha[0] for value in sums]
            if not corrections:
                raise ValueError(f"no outer combined spatial candidate: {ch}/{i}")
            outer.append([min(corrections),max(corrections)])
        channels[ch] = {"inner_candidate_counts": list(map(len,candidates)),
                        "common_assembled_gradient": sorted(common),
                        "gradient_minus_ideal": sorted(x-ideal[ch] for x in common),
                        "inferred_outer_spatial_plus_assembly_error": outer}
    output = {
        "archive_sha256": PROD_SHA,
        "inputs_sha256": digest(input_bytes), "rates_sha256": digest(rate_bytes),
        "conditions": [
            "binary64 round-to-nearest basic operations and the pinned flat rest-slice assembly",
            "per-cell dust recovery and effective coupling shared between production dust and scalar",
            "uniform assembled gradients for the intersection and outer transfer",
        ],
        "common_effective_beta": sorted(common_beta),
        "max_scalar_exchange_interval_width_on_shared_clock":
            max((row[-1]-row[0])/alpha[0] for row in exchange),
        "dust": [{"density": item[0], "effective_beta": sorted(item[1]), "scalar_exchange": sorted(item[2])}
                 for item in exchange_rows],
        "channels": channels,
        "weights_visibility": weights_visibility(alpha,weights),
    }
    with args.output.open("x",encoding="utf-8") as f:
        json.dump(plate(output),f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
