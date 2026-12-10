"""Compare two load formulas on the saved manufactured N=8 case without a solve."""
import argparse
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from numpy.polynomial import polynomial as poly
import scipy
from scipy.special import roots_jacobi
import scipy.linalg
from threadpoolctl import threadpool_info


RESULT_SHA = "55abc3d838e03b51351722680d9c469b49059784a19d20d5e6ccd651640881e7"
EVIDENCE_SHA = "bb2ac4aded91507176e5d1388c397467fd129274233b507a131b8493c388ffe4"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_runtime(receipt):
    runtime = receipt["runtime"]
    require((sys.version.split()[0], np.__version__, scipy.__version__) ==
            (runtime["python"], runtime["numpy"], runtime["scipy"]),
            "runtime version mismatch")
    require(sha256(Path(sys.executable).read_bytes()).hexdigest() == runtime["python_executable_sha256"],
            "interpreter fingerprint mismatch")

    def fingerprint(pool):
        implementation = (pool["internal_api"], pool["version"], pool["architecture"], pool["num_threads"])
        return Path(pool["filepath"]).name, (*implementation, pool["sha256"])

    actual = [dict(pool, sha256=sha256(Path(pool["filepath"]).read_bytes()).hexdigest())
              for pool in threadpool_info()]
    require(dict(map(fingerprint, actual)) == dict(map(fingerprint, runtime["pools"])),
            "BLAS fingerprint mismatch")


def reconstruct_quadrature():
    edges = np.linspace(0.,1.,9)**2
    mids = ((np.arange(8)+.5)/8)**2
    nodes, weights = [], []
    for lower, middle, upper in zip(edges[:-1], mids, edges[1:]):
        for lo, hi in ((lower, middle), (middle, upper)):
            t,w = roots_jacobi(36,0,.5 if lo == 0 else 0)
            y = lo+(hi-lo)*(t+1)/2
            mu = w*((hi-lo)/2)**1.5/2 if lo == 0 else w*(hi-lo)/4*np.sqrt(y)
            nodes.extend(y)
            weights.extend(mu)
    return edges, np.array(nodes), np.array(weights)


def reconstruct_basis(edges, y):
    widths = np.diff(edges)
    scales = np.r_[widths[0], np.minimum(widths[:-1], widths[1:]), widths[-1]]
    basis = np.zeros((len(y), 18))
    cell_ids = np.clip(np.searchsorted(edges,y,side="right")-1,0,7)
    for i, width in enumerate(widths):
        rows = np.flatnonzero(cell_ids == i)
        t = (y[rows]-edges[i])/width
        a,b = width/scales[i], width/scales[i+1]
        coefficients = np.array([[1,0,0,0], [0,a,0,0], [-3,-2*a,3,-b], [2,a,-2,b]], dtype=float)
        basis[np.ix_(rows, np.arange(2*i,2*i+4))] = poly.polyvander(t,3)@coefficients
    return basis


def exact(values):
    return [Fraction(float(value)) for value in values]


def exact_rhs(basis, mu, q, flux):
    source = exact(q)
    weights = exact(mu)
    columns = [exact(column) for column in basis.T]
    flux = Fraction(float(flux))
    rate = (sum(w*v for w,v in zip(weights,source))-flux)/sum(weights)
    load = [sum(w*b*(rate-v) for w,b,v in zip(weights,column,source)) for column in columns]
    # The represented unit vector is the constant 1 in the mathematical basis.
    # This separate check quantifies error from the stored basis's dyadic row sums.
    rounded_partition = [sum(comps) for comps in zip(*columns[::2])]
    rate_with_basis_partition = (
        sum(w*v*a for w,v,a in zip(weights,source,rounded_partition))-flux
    )/sum(weights)
    return rate, load+[Fraction(0)], rate_with_basis_partition-rate


def small_flux_control(basis, mu, one):
    # Reuse the reconstructed grid, but change the source and flux only in this
    # arithmetic control. No CMC state, matrix, or solution is evaluated here.
    flux = 2.**-65
    volume = mu.sum()
    mass_row = basis.T@mu
    legacy_rate = (mu@(basis@one)-flux)/volume
    rate_offset = -flux/volume
    centered_rate = 1.+rate_offset
    old_load = legacy_rate*mass_row-mass_row
    one_load = (centered_rate-1.)*mass_row
    centered_load = basis.T@(mu*np.full(len(mu),rate_offset))
    q = np.ones(len(mu))
    _, target, _ = exact_rhs(basis,mu,q,flux)
    error = max(abs(a-b) for a,b in zip(exact(centered_load),target))
    require(legacy_rate == centered_rate == 1. and not np.any(old_load) and not np.any(one_load)
            and np.any(centered_load), "small-flux control did not separate the formulas")
    return {
        "classification": "arithmetic-only control on the reconstructed grid",
        "Q": 1.0,
        "incoming_flux_hex": flux.hex(),
        "reported_rate_old": float(legacy_rate),
        "reported_rate_centered": float(centered_rate),
        "internal_centered_offset": float(rate_offset),
        "exact_rhs_inf": float(max(map(abs,target))),
        "legacy_rhs_inf": float(max(abs(old_load))),
        "single_load_using_reported_rate_inf": float(max(abs(one_load))),
        "centered_rhs_inf": float(max(abs(centered_load))),
        "centered_rhs_error_inf": float(error),
    }


def evaluate_case(evidence, fixture, score):
    edges, nodes, mu = reconstruct_quadrature()
    y = evidence["y"]
    require(nodes.tobytes() == y.tobytes(), "quadrature node bytes disagree with saved Native evidence")
    V = reconstruct_basis(edges,y)
    Q, incoming = evidence["Q"], evidence["incoming"]
    one = np.tile([1.,0.],9)
    require(incoming[:-1].tobytes() == one.tobytes(), "expected a unit incoming lapse")
    ic, fi = incoming[:-1], incoming[-1]
    volume = mu.sum()
    full_rate_old = (mu@(Q*(V@ic))-fi)/volume
    m, pot = V.T@mu, V.T@(mu*Q)
    full_rate_unit = (mu@Q-fi)/volume
    offset = Q-Q[0]
    small_rate = (mu@(offset+Q*(V@(ic-one)))-fi)/volume
    rate_centered = Q[0]+small_rate
    loads = {
        "legacy_two_loads": np.r_[full_rate_old*m-pot,0.],
        "legacy_two_loads_with_centered_reported_rate": np.r_[rate_centered*m-pot,0.],
        "single_load_with_centered_reported_rate": np.r_[V.T@(mu*(rate_centered-Q)),0.],
        "centered_small_rate": np.r_[V.T@(mu*(small_rate-offset)),0.],
    }
    saved_rhs = evidence["rhs"]
    require(saved_rhs.tobytes() == loads["centered_small_rate"].tobytes() and
            float(evidence["scalars"][0]).hex() == float(rate_centered).hex(),
            "reconstructed centered rate or RHS does not match the saved bytes")
    rate_reference, rhs_reference, partition_rate_shift = exact_rhs(V,mu,Q,fi)
    solution = exact(evidence["solution"])
    lx = [sum(a*b for a,b in zip(exact(row),solution)) for row in evidence["matrix"]]
    rows_to_report = {}
    for name, load in loads.items():
        load_exact = exact(load)
        rhs_errors = [abs(a-b) for a,b in zip(load_exact,rhs_reference)]
        rows_to_report[name] = {
            "rhs_error_inf_against_exact_dyadic_reference": float(max(rhs_errors)),
            "worst_rhs_slot": rhs_errors.index(max(rhs_errors)),
            "difference_from_saved_rhs_inf": float(max(abs(a-b) for a,b in zip(load_exact,exact(saved_rhs)))),
            "saved_solution_residual_inf_with_this_rhs": float(max(abs(a-b) for a,b in zip(lx,load_exact))),
        }

    inverse = [exact([float.fromhex(item) for item in row]) for row in fixture["surrogate_inverse_hex"]]
    columns = [exact(col) for col in evidence["matrix"].T]
    inverse_defect = max(sum(abs(Fraction(i == j)-sum(a*b for a,b in zip(row,col)))
                             for j,col in enumerate(columns)) for i,row in enumerate(inverse))
    require(float(inverse_defect) == score["inverse_defect_inf"] and inverse_defect <= Fraction(1,8),
            "saved inverse defect check failed")
    old_diff = [x-y for x,y in zip(exact(loads["legacy_two_loads"]), exact(saved_rhs))]
    # ||L^-1 delta||_inf <= ||C delta||_inf / (1 - ||I-CL||_inf).
    old_exact_solution_shift_bound = max(abs(sum(a*b for a,b in zip(row,old_diff)))
                                        for row in inverse)/(1-inverse_defect)
    return {
        "classification": "load-only reconstruction from one saved Native N=8 manufactured case",
        "quadrature_nodes_and_centered_rate_and_rhs_byte_match": True,
        "projected_rate_old": float(full_rate_old),
        "projected_rate_without_evaluating_the_unit_basis": float(full_rate_unit),
        "projected_rate_centered": float(rate_centered),
        "rate_error_exact_reference_old": float(Fraction(float(full_rate_old))-rate_reference),
        "rate_error_exact_reference_centered": float(Fraction(float(rate_centered))-rate_reference),
        "rate_shift_if_exactly_summing_stored_unit_basis": float(partition_rate_shift),
        "centered_rate_offset_from_Q_at_first_node": float(small_rate),
        "rows": rows_to_report,
        "bound_on_exact_solution_shift_with_frozen_matrix": float(old_exact_solution_shift_bound),
        "sub_ulp_flux_control": small_flux_control(V,mu,one),
    }


def main(path):
    require(sha256(path.read_bytes()).hexdigest() == RESULT_SHA, "result archive hash mismatch")
    with ZipFile(path) as archive:
        provenance = json.loads(archive.read("provenance.json"))
        check_runtime(provenance)
        raw = archive.read("evidence.npz")
        require(sha256(raw).hexdigest() == EVIDENCE_SHA, "evidence hash mismatch")
        with np.load(BytesIO(raw), allow_pickle=False) as evidence:
            result = evaluate_case(evidence, json.loads(archive.read("fixture.json")),
                                   json.loads(archive.read("score.json")))
    return dict(result, evidence_sha256=EVIDENCE_SHA, result_archive_sha256=RESULT_SHA,
                runtime=provenance["runtime"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_archive", type=Path)
    args = parser.parse_args()
    print(json.dumps(main(args.result_archive), indent=2, allow_nan=False))
