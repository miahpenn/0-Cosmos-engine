"""Exact curvature-swap ledger for the saved Native N=8 and N=16 lapses.

Pass the pinned N=8 archive followed by either pinned N=16 stride archive.
All computations are rational after reading the saved binary64 coefficients.
"""

import argparse
from fractions import Fraction
from itertools import permutations
import json
from math import comb
from pathlib import Path

from native_trace_readback import load_stage


BANDS = (6, 7)
GROUPS = {
    "V": "saved values at inserted faces",
    "E": "saved physical y-slopes at shared faces",
    "O": "saved physical y-slopes at inserted faces",
}
SWAPS = ("", "O", "E", "EO", "V", "VO", "VE", "VEO")
SCALE = 10**36


def geometry(n):
    radii = [Fraction(i, n) for i in range(n + 1)]
    edges = [r*r for r in radii]
    widths = [right - left for left, right in zip(edges, edges[1:])]
    return radii, edges, widths


def read_coefficients(path, n):
    _, packed, binding = load_stage(path)
    if binding["resolution"] != n or any(value != 1 for value in packed[::2]):
        raise ValueError(f"expected the saved N={n} record with unit face values")
    _, _, widths = geometry(n)
    scales = [widths[0], *map(min, widths[:-1], widths[1:]), widths[-1]]
    # Work with alpha minus one and the physical derivative with respect to y.
    return [(Fraction(float(a)) - 1, Fraction(float(s))/scale)
            for a, s, scale in zip(packed[::2], packed[1::2], scales)], binding


def hermite(left, right, width):
    a, du = left
    b, dv = right
    u, v = width*du, width*dv
    return a, u, 3*(b - a) - 2*u - v, 2*(a - b) + u + v


def restrict_to_fine(coarse):
    _, edges, widths = geometry(8)
    _, fine_edges, fine_widths = geometry(16)
    fine = [coarse[0]]
    for i, width in enumerate(widths):
        a, b, c, d = hermite(coarse[i], coarse[i+1], width)
        t = (fine_edges[2*i+1] - edges[i])/width
        fine.extend([(a + b*t + c*t*t + d*t**3, (b + 2*c*t + 3*d*t*t)/width), coarse[i+1]])
        for j in (2*i, 2*i+1):
            # Compare all coefficients after changing local coordinate.
            shift = (fine_edges[j] - edges[i])/width
            ratio = fine_widths[j]/width
            p = (a, b, c, d)
            restricted = tuple(ratio**k*sum(p[m]*comb(m, k)*shift**(m-k) for m in range(k, 4))
                               for k in range(4))
            if restricted != hermite(fine[j], fine[j+1], fine_widths[j]):
                raise ValueError("fine restriction changed the coarse interpolant")
    return fine


def switched(restricted, fine, active):
    faces = []
    for i, (value, slope) in enumerate(restricted):
        if i % 2:
            if "V" in active:
                value = fine[i][0]
            if "O" in active:
                slope = fine[i][1]
        elif "E" in active:
            slope = fine[i][1]
        faces.append((value, slope))
    return faces


def radial_integral(r0, r1, y0, width, degree):
    """Integral of r² ((r²-y0)/width)**degree in dr."""
    return sum(comb(degree, j)*(-y0)**(degree-j)*(r1**(2*j+3)-r0**(2*j+3))/(2*j+3)
               for j in range(degree+1))/width**degree


def curvature_squares(faces, n):
    radii, edges, widths = geometry(n)
    squares = []
    for i, width in enumerate(widths):
        _, _, c, d = hermite(faces[i], faces[i+1], width)
        y0 = edges[i]
        curvature = (8*y0*c/width**2, (24*y0*d+8*width*c)/width**2, 24*d/width)
        integral = sum(left*right*radial_integral(radii[i], radii[i+1], y0, width, j+k)
                       for j, left in enumerate(curvature) for k, right in enumerate(curvature))
        squares.append(integral)
    return squares


def ledger(n8_path, n16_path):
    coarse, evidence8 = read_coefficients(n8_path, 8)
    fine, evidence16 = read_coefficients(n16_path, 16)
    restricted = restrict_to_fine(coarse)
    coarse_exact = curvature_squares(coarse, 8)
    fine_exact = curvature_squares(fine, 16)
    restricted_exact = curvature_squares(restricted, 16)
    if [a+b for a,b in zip(restricted_exact[::2], restricted_exact[1::2])] != coarse_exact:
        raise ValueError("restricted coarse band integrals changed")
    if switched(restricted, fine, "VEO") != fine:
        raise ValueError("simultaneous swaps did not recover the saved fine coefficients")

    cases = {}
    for flags in SWAPS:
        values = curvature_squares(switched(restricted, fine, flags), 16)
        cases[frozenset(flags)] = {i: SCALE*sum(values[2*i:2*i+2]) for i in BANDS}
    n16_total = cases[frozenset("VEO")]
    if n16_total != {i: SCALE*sum(fine_exact[2*i:2*i+2]) for i in BANDS}:
        raise ValueError("simultaneous swaps did not recover the fine integrals")

    def order_changes(i):
        changes = {}
        for order in permutations(GROUPS):
            active = frozenset()
            contributions = {}
            for group in order:
                next_active = active | {group}
                contributions[group] = cases[next_active][i] - cases[active][i]
                active = next_active
            changes["".join(order)] = contributions
        return changes

    bands = []
    for i in BANDS:
        endpoint_change = n16_total[i] - cases[frozenset()][i]
        marginals = order_changes(i)
        by_group = {group: [d[group] for d in marginals.values()] for group in GROUPS}
        averages = {group: sum(values)/len(values) for group, values in by_group.items()}
        if any(sum(d.values()) != endpoint_change for d in marginals.values()) or sum(averages.values()) != endpoint_change:
            raise ValueError("swap attribution did not close")
        bands.append({
            "radial_band": [str(Fraction(i, 8)), str(Fraction(i + 1, 8))],
            "integrals_by_case": {flags or "none": str(cases[frozenset(flags)][i]) for flags in SWAPS},
            "N16_minus_N8": str(endpoint_change),
            "marginals_by_order": {order: {g: str(v) for g, v in d.items()} for order, d in marginals.items()},
            "average_marginals": {g: str(v) for g, v in averages.items()},
            "marginal_range": {g: [str(min(v)), str(max(v))] for g, v in by_group.items()},
        })
    return {
        "classification": "exact-rational offline decomposition from saved lapse coefficients",
        "observable": "band integral of (4*y*alpha_yy)^2 against r^2 dr, y=r^2",
        "units": "10^-36 of squared curvature norm",
        "numeric_encoding": "exact rational strings in the indicated units",
        "sources": {"N8": evidence8, "N16": evidence16},
        "swap_groups": GROUPS,
        "bands": bands,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n8_archive", type=Path)
    parser.add_argument("n16_archive", type=Path)
    args = parser.parse_args()
    print(json.dumps(ledger(args.n8_archive, args.n16_archive), indent=2, allow_nan=False))
