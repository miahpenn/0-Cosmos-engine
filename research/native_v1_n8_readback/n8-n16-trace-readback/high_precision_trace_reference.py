"""High-precision trace references from pinned Native N=8/N=16 initial records.

Run with the two retained archive paths, N=8 first. NumPy, SciPy and mpmath
are required. The companion offline reader checks the archive and stage hashes.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
import scipy

from native_trace_readback import KAP, load_stage, strong_grid


def mpf(value):
    if isinstance(value, Fraction):
        return mp.mpf(value.numerator) / value.denominator
    return mp.mpf(float(value))


def radial_mean(left, right, origin, width, degree):
    """Exact r² dr mean of ((r² - origin) / width)**degree."""
    integral = sum(
        comb(degree, j) * (-origin)**(degree - j) * (right**(2*j + 3) - left**(2*j + 3)) / (2*j + 3)
        for j in range(degree + 1)
    )
    return (integral / width**degree) / ((right**3 - left**3) / 3)


def hermite(left, right, left_slope, right_slope):
    return [left, left_slope, 3*(right - left) - 2*left_slope - right_slope,
            2*(left - right) + left_slope + right_slope]


def moment_inputs(radii, edges, rounded):
    """Preserve the reader's binary64 operand order for the sensitivity control."""
    n = len(radii) - 1
    if rounded:
        radii = np.sqrt(np.asarray(edges, dtype=float))
        edges = np.asarray(edges, dtype=float)
        nodes, weights = leggauss(24)
        dr = 1/n
        radial_nodes = (radii[:-1, None] + radii[1:, None])/2 + dr*nodes/2
        y = radial_nodes**2
        volumes = np.diff(radii**3) / (3*dr)
        weight = (weights/2) * radial_nodes**2 / volumes[:, None]
    else:
        volumes = [(right**3 - left**3)*n/3 for left, right in zip(radii, radii[1:])]

    systems = []
    for i, edge in enumerate(edges):
        start = max(0, min(n - 4, i - 2))
        cells = np.arange(start, start + 4)
        scale = max(abs(edges[start] - edge), abs(edges[start + 4] - edge))
        if rounded:
            x = (y[cells] - edge) / scale
            matrix = np.stack([np.sum(weight[cells] * x**k, axis=1) for k in range(4)], axis=1)
        else:
            matrix = [[radial_mean(radii[j], radii[j + 1], edge, scale, k) for k in range(4)]
                      for j in range(start, start + 4)]
        systems.append((start, scale, matrix))

    means = []
    for i, (left, right) in enumerate(zip(edges, edges[1:])):
        width = right - left
        if rounded:
            x = (y[i] - left) / width
            means.append([np.sum(weight[i] * x**k) for k in range(5)])
        else:
            means.append([radial_mean(radii[i], radii[i + 1], left, width, k) for k in range(5)])
    return volumes, systems, means


def density_polynomials(raw, radii, edges, rounded):
    volumes, systems, means = moment_inputs(radii, edges, rounded)
    fields = []
    for name, component in (("dark_matter", 0), ("baryons", 0), ("radiation", 1)):
        stored = raw[name][component]
        if rounded:
            averages = [mpf(v) for v in stored / volumes]
        else:
            averages = [mpf(Fraction(v) / volume) for v, volume in zip(stored, volumes)]
        values, slopes = [], []
        for start, scale, matrix in systems:
            solution = mp.lu_solve([[mpf(v) for v in row] for row in matrix], averages[start:start+4])
            values.append(solution[0])
            slopes.append(solution[1] / mpf(scale))
        polynomials = []
        for i, (left, right) in enumerate(zip(edges, edges[1:])):
            width = mpf(right - left)
            cubic = hermite(values[i], values[i+1], width*slopes[i], width*slopes[i+1])
            m = [mpf(value) for value in means[i]]
            bubble = (averages[i] - mp.fdot(cubic, m[:4])) / (m[2] - 2*m[3] + m[4])
            polynomials.append([*cubic[:2], cubic[2] + bubble, cubic[3] - 2*bubble, bubble])
        fields.append(polynomials)
    return fields


def reference(row, lapse, n, y_image, wh_image, *, rounded, digits):
    geometry, raw, scalar = row["state"]
    if (geometry["L0"] != 0 or any(np.any(geometry[key]) for key in ("k", "ell", "p"))
            or any(np.any(rows[2]) for rows in raw.values()) or np.any(raw["radiation"][0])
            or np.any(np.diff(scalar, axis=1))):
        raise ValueError("expected the pinned flat, rest, homogeneous scalar witness")
    radii = [Fraction(i, n) for i in range(n+1)]
    edges = [r*r for r in radii]
    widths = [right - left for left, right in zip(edges, edges[1:])]
    scales = [widths[0], *map(min, widths[:-1], widths[1:]), widths[-1]]
    with mp.workdps(digits):
        fields = density_polynomials(raw, radii, edges, rounded)
        s, ps, d, pd, phi, pi = [mpf(values[0]) for values in scalar]
        kap, v0, beta = map(mpf, (KAP, 8.242522415500654e-5, -.04))
        kinetic = ps**2 + pd**2 + pi**2/kap
        lam = kap/(2*mpf(.10)*v0)*mp.exp(-4*beta*mpf(.179055))
        potential = (s*s/2 - mp.exp(-2*beta*phi)*d*d/2
                     + lam/8*(s**4 + 6*s*s*d*d + d**4) + v0*mp.exp(-phi)/kap)
        k = mpf(geometry["K"])
        projected = mpf(row["rate"]["K_rate"])

        def local(i, y):
            width = mpf(widths[i])
            x = (y - mpf(edges[i])) / width
            a, u, b, v = (mpf(q) for q in lapse[2*i:2*i+4])
            pol = hermite(a, b, u*width/mpf(scales[i]), v*width/mpf(scales[i+1]))
            alpha = mp.polyval(pol[::-1], x)
            dy = (pol[1] + 2*x*pol[2] + 3*x*x*pol[3]) / width
            dyy = (2*pol[2] + 6*x*pol[3]) / width**2
            dm, baryons, radiation = (mp.polyval(parts[i][::-1], x) for parts in fields)
            if min(dm, baryons, radiation) <= 0:
                raise ValueError("rest-density reconstruction left the positive branch")
            # Q = K²/3 + κ(ρ + trace_stress)/2 on the archived flat rest slice.
            source = k**2/3 + (dm + baryons + 2*radiation)/2 + kap*(kinetic - potential)
            return -(4*y*dyy + 6*dy) + source*alpha

        terms = []
        for j, (yy, ww) in enumerate(zip(y_image, wh_image)):
            y, wh = mpf(yy), mpf(ww)
            terms.append((2*wh/y)*(projected - local(j//72, y))**2)
        centre = local(0, mp.mpf(0))
        return {
            "strong_trace_norm": mp.nstr(mp.sqrt(mp.fsum(terms)), 25),
            "local_Kdot_at_r0": mp.nstr(centre, 25),
            "projected_minus_local_at_r0": mp.nstr(projected - centre, 25),
        }


def read_reference(path, n):
    row, lapse, provenance = load_stage(path)
    if provenance["resolution"] != n:
        raise ValueError(f"expected an N={n} archive")
    edges = np.linspace(0., 1., n+1)**2
    centres = ((np.arange(n) + .5)/n)**2
    y, wh = strong_grid(edges, centres)
    results = {}
    for label, rounded in (("exact_radial_integrals", False), ("fixed_binary64_moments", True)):
        early = reference(row, lapse, n, y, wh, rounded=rounded, digits=65)
        final = reference(row, lapse, n, y, wh, rounded=rounded, digits=100)
        if early != final:
            raise ValueError(f"precision agreement failed for N={n}, {label}")
        results[label] = final
    return {
        **provenance,
        "strong_geometry_nodes": len(y),
        "geometry_y_sha256": sha256(y.astype("<f8").tobytes()).hexdigest(),
        "geometry_wh_sha256": sha256(wh.astype("<f8").tobytes()).hexdigest(),
        "reference": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n8_archive", type=Path)
    parser.add_argument("n16_archive", type=Path)
    args = parser.parse_args()
    print(json.dumps({
        "classification": "high-precision offline references from saved records in coordinate time",
        "precision_digits_checked": [65, 100],
        "output_significant_digits": 25,
        "historical_strong_trace_norm_retained": False,
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__,
                    "scipy": scipy.__version__, "mpmath": mp.__version__},
        "N8": read_reference(args.n8_archive, 8),
        "N16": read_reference(args.n16_archive, 16),
    }, indent=2, allow_nan=False))
