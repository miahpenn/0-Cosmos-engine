"""Reconstruct two CMC trace diagnostics from the retained Native N=8 ZIP.

Usage: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python native_n8_trace_readback.py ARCHIVE
Dependencies: NumPy and SciPy. No engine modules are imported.
This reader is scoped to the saved flat, rest, homogeneous initial witness.
The historical source did not retain the strong-grid operand or norm bytes.
"""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from numpy.polynomial import polynomial
from numpy.polynomial.legendre import leggauss
import scipy
from scipy.interpolate import PPoly
from scipy.linalg import solve
from scipy.special import roots_jacobi


ARCHIVE_SHA256 = "ff61382d94e75b53678b7a88db0366bd0d6746f15fc7d12e74c02de4f6dfc7cf"
SOURCE_COMMIT = "86615700e88e63fa5d8e3857759b4b42d82b0a03"
KAP = 8 * np.pi
N = 8


def load_stage(path):
    with path.open("rb") as stream:
        if sha256(stream.read()).hexdigest() != ARCHIVE_SHA256:
            raise ValueError("archive SHA-256 mismatch")
        stream.seek(0)
        with ZipFile(stream) as archive:
            binding = json.loads(archive.read("live-retry/guarded/binding.json"))
            raw = archive.read("live-retry/guarded/initial.json")
    digest = sha256(raw).hexdigest()
    if digest != binding["record_sha256"]:
        raise ValueError("initial record SHA-256 mismatch")
    row = json.loads(raw)
    rate = row["rate"]
    if (binding["status"], row["status"], row["kind"], row["t"],
            binding["resolution"], binding["radius"]) != ("valid", "valid", "initial", 0, N, 1):
        raise ValueError("expected the accepted N=8 initial stage on [0, 1]")
    if row["input_digest"] != binding["input_digest"] or rate["external_digest"] != row["input_digest"]:
        raise ValueError("stage input identity mismatch")
    lapse = np.asarray(rate["solved_lapse"])
    if lapse.shape != (2 * (N + 1) + 1,) or not np.array_equal(lapse[:-1], row["pre_solved_z"][:-2]):
        raise ValueError("solved-lapse coefficient mismatch")
    return row, lapse[:-1], digest


def reconstruct_rest_density(edges, raw):
    """Degree-four radial moment map, specialized to the zero-momentum witness."""
    nodes, weights = leggauss(24)
    radius = np.sqrt(edges)
    dr = 1 / N
    r = (radius[:-1, None] + radius[1:, None]) / 2 + dr * nodes / 2
    y = r**2
    moments = np.diff(radius**3) / (3 * dr)
    weighted = (weights / 2) * r**2 / moments[:, None]
    face = np.zeros((N + 1, N))
    slope = np.zeros_like(face)
    for i, edge in enumerate(edges):
        start = max(0, min(N - 4, i - 2))
        cells = np.arange(start, start + 4)
        scale = max(abs(edges[start] - edge), abs(edges[start + 4] - edge))
        x = (y[cells] - edge) / scale
        system = np.stack([np.sum(weighted[cells] * x**k, axis=1) for k in range(4)], axis=1)
        inverse = solve(system, np.eye(4))
        face[i, cells] = inverse[0]
        slope[i, cells] = inverse[1] / scale

    bubble = np.array([0., 0., 1., -2., 1.])
    widths = np.diff(edges)
    maps = np.zeros((N, 5, N))
    for i, width in enumerate(widths):
        left, right = face[i:i + 2]
        u, v = width * slope[i:i + 2]
        maps[i, :4] = np.stack([left, u, 3 * (right - left) - 2 * u - v, 2 * (left - right) + u + v])
        x = (y[i] - edges[i]) / width
        means = np.array([np.sum(weighted[i] * x**k) for k in range(5)])
        maps[i] += bubble[:, None] * (np.eye(N)[i] - means @ maps[i]) / (means @ bubble)

    fields = []
    for name, index in (("dark_matter", 0), ("baryons", 0), ("radiation", 1)):
        coeff = maps @ (raw[name][index] / moments)
        fields.append(PPoly((coeff / widths[:, None]**np.arange(5)).T[::-1], edges))
    return fields


def strong_grid(edges, centres):
    nodes, weights = [], []
    splits = np.sort(np.r_[edges, centres])
    for left, right in zip(splits[:-1], splits[1:]):
        u, v = roots_jacobi(36, 0, 1.5 if left == 0 else 0)
        y = left + (right - left) * (u + 1) / 2
        w = v * ((right - left) / 2)**2.5 if left == 0 else v * (right - left) / 2 * y**1.5
        nodes.extend(y)
        weights.extend(w / 4)
    return np.asarray(nodes), np.asarray(weights)


def lapse_at(edges, coeff, y, derivative):
    widths = np.diff(edges)
    scale = np.r_[widths[0], np.minimum(widths[:-1], widths[1:]), widths[-1]]
    cells = np.clip(np.searchsorted(edges, y, side="right") - 1, 0, N - 1)
    basis = np.zeros((len(y), len(coeff)))
    for i in np.unique(cells):
        selected = cells == i
        width = widths[i]
        left, right = width / scale[i], width / scale[i + 1]
        local = np.array([[1, 0, 0, 0], [0, left, 0, 0],
                          [-3, -2 * left, 3, -right], [2, left, -2, right]])
        local = polynomial.polyder(local, m=derivative, axis=0) / width**derivative
        x = (y[selected] - edges[i]) / width
        basis[selected, 2 * i:2 * i + 4] = polynomial.polyvander(x, len(local) - 1) @ local
    return basis @ (coeff - np.tile([1., 0.], N + 1)) + (1. if derivative == 0 else 0.)


def trace_source(geometry, scalar, fields, y):
    dm, baryons, radiation = (field(y) for field in fields)
    radiation_pressure = radiation**2 / (np.sqrt(4 * radiation**2) + radiation)
    s, ps, d, pd, phi, pi = (np.full_like(y, values[0]) for values in scalar)
    kinetic = np.sum(np.array([1., 1., 1 / KAP])[:, None] * np.array([ps, pd, pi])**2, axis=0)
    v0, beta = 8.242522415500654e-5, -.04
    lam = KAP / (2 * .10 * v0) * np.exp(-4 * beta * .179055)
    potential = (.5 * s**2 - .5 * np.exp(-2 * beta * phi) * d**2
                 + lam / 8 * (s**4 + 6 * s * s * d * d + d**4) + v0 * np.exp(-phi) / KAP)
    rho = np.sqrt(dm**2) / KAP + np.sqrt(baryons**2) / KAP + radiation / KAP + (.5 * kinetic + potential)
    stress_trace = 3 * radiation_pressure / KAP + (1.5 * kinetic - 3 * potential)
    return geometry["K"]**2 / 3 + KAP / 2 * (rho + stress_trace)


def readback(path):
    row, coeff, digest = load_stage(path)
    geometry, raw, scalar_rows = row["state"]
    scalar = np.asarray(scalar_rows)
    if (geometry["L0"] != 0 or any(np.any(geometry[key]) for key in ("k", "ell", "p"))
            or any(np.any(rows[2]) for rows in raw.values())
            or np.any(raw["radiation"][0]) or np.any(np.diff(scalar, axis=1))):
        raise ValueError("trace reconstruction requires the flat, rest, homogeneous-scalar witness")

    edges = np.linspace(0., 1., N + 1)**2
    centres = ((np.arange(N) + .5) / N)**2
    fields = reconstruct_rest_density(edges, raw)
    y, wh = strong_grid(edges, centres)
    projected = row["rate"]["K_rate"]

    def trace(points):
        lapse, dy, dyy = (lapse_at(edges, coeff, points, order) for order in range(3))
        laplacian = 4 * points * dyy + 6 * dy
        local = -laplacian + trace_source(geometry, scalar, fields, points) * lapse
        return local, laplacian

    centre, centre_laplacian = (float(item[0]) for item in trace(np.array([0.])))
    local, _ = trace(y)
    tau = projected - local
    norm = np.sqrt((2 * wh / y) @ (tau * tau))
    return {
        "archive_sha256": ARCHIVE_SHA256,
        "stage_record_sha256": digest,
        "historical_source_commit": SOURCE_COMMIT,
        "readback": "offline reconstruction, coordinate time",
        "reconstruction_runtime": {
            "python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
            "environment": {key: os.environ.get(key) for key in
                            ("OPENBLAS_CORETYPE", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
        },
        "projected_Kdot": projected,
        "local_Kdot_at_r0": centre,
        "projected_minus_local_at_r0": projected - centre,
        "negative_lapse_laplacian_at_r0": -centre_laplacian,
        "strong_trace_norm": float(norm),
        "strong_geometry_nodes": len(y),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    print(json.dumps(readback(args.archive), indent=2, allow_nan=False))
