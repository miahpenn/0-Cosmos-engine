"""Compare the manufactured N=8 and N=16 loads offline without any solve."""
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


ARCHIVES = {
    8: ("55abc3d838e03b51351722680d9c469b49059784a19d20d5e6ccd651640881e7",
        "bb2ac4aded91507176e5d1388c397467fd129274233b507a131b8493c388ffe4"),
    16: ("3c1e8ce389a17c5ad386a626600e77d13664472e10d20aca18ae85260befab62",
         "1ee16374472a2acc22f45e329e458bc6bdfcf87c673645857d817c8aee121a9d"),
}
CMC_SOURCE_SHA = "536c69debea2c2a4be137ab5c76024476e9c395cf89f9c0241f1052b26023fdf"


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


def reconstruct_quadrature(n):
    edges = np.linspace(0.,1.,n+1)**2
    mids = ((np.arange(n)+.5)/n)**2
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
    basis = np.zeros((len(y), 2*len(edges)))
    cell_ids = np.clip(np.searchsorted(edges,y,side="right")-1,0,len(widths)-1)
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
    numerator = mu@(basis@one)
    zero_flux_legacy_rate = numerator/volume
    zero_flux_legacy_load = zero_flux_legacy_rate*mass_row-mass_row
    q = np.ones(len(mu))
    _, target, _ = exact_rhs(basis, mu, q, flux)
    results = {}
    for label, signed_flux in (("positive", flux), ("negative", -flux)):
        legacy_rate = (numerator-signed_flux)/volume
        rate_offset = -signed_flux/volume
        centered_rate = 1.+rate_offset
        old_load = legacy_rate*mass_row-mass_row
        one_load = (centered_rate-1.)*mass_row
        centered_load = basis.T@(mu*np.full(len(mu),rate_offset))
        signed_target = target if signed_flux > 0 else [-x for x in target]
        error = max(abs(a-b) for a,b in zip(exact(centered_load),signed_target))
        legacy_response = max(abs(old_load-zero_flux_legacy_load))
        constant_test = sum(exact(centered_load[::2]))
        require(legacy_response == 0 and centered_rate == 1. and not np.any(one_load)
                and constant_test*signed_flux < 0, "small-flux control did not separate the formulas")
        results[label] = {
            "incoming_flux_hex": signed_flux.hex(),
            "reported_rate_old": float(legacy_rate),
            "reported_rate_centered": float(centered_rate),
            "internal_centered_offset": float(rate_offset),
            "legacy_flux_response_inf": float(legacy_response),
            "single_load_using_reported_rate_inf": float(max(abs(one_load))),
            "centered_rhs_inf": float(max(abs(centered_load))),
            "centered_constant_test_load": float(constant_test),
            "centered_rhs_error_inf": float(error),
        }
    return {
        "classification": "arithmetic-only control on the reconstructed grid",
        "Q": 1.0,
        "zero_flux_legacy_rate": float(zero_flux_legacy_rate),
        "zero_flux_legacy_rhs_inf": float(max(abs(zero_flux_legacy_load))),
        "exact_rhs_inf": float(max(map(abs,target))),
        "signed_inputs": results,
    }


def rate_roundoff(exact_sum, exact_input_sum, volume_exact, flux, dot_sum, volume, rate, anchor=0):
    """Express each rounded intermediate as its contribution to the full rate."""
    anchor = Fraction(float(anchor))
    flux_exact = Fraction(float(flux))
    subtotal = float(dot_sum-flux)
    stages = [
        ("input_rounding", anchor+(exact_input_sum-flux_exact)/volume_exact),
        ("weighted_dot", anchor+(Fraction(float(dot_sum))-flux_exact)/volume_exact),
        ("flux_subtraction", anchor+Fraction(subtotal)/volume_exact),
        ("volume_reduction", anchor+Fraction(subtotal)/Fraction(float(volume))),
        ("division", anchor+Fraction(float(subtotal/volume))),
        ("reported_rate_addition", Fraction(float(rate))),
    ]
    reference = anchor+(exact_sum-flux_exact)/volume_exact
    previous = reference
    contributions = {}
    for name, value in stages:
        contributions[name] = value-previous
        previous = value
    require(sum(contributions.values()) == Fraction(float(rate))-reference, "rate ledger does not telescope")
    return {name: float(delta) for name,delta in contributions.items()}


def evaluate_case(evidence, fixture, score):
    n = fixture["n"]
    edges, nodes, mu = reconstruct_quadrature(n)
    y = evidence["y"]
    require(nodes.tobytes() == y.tobytes(), "quadrature node bytes disagree with saved Native evidence")
    V = reconstruct_basis(edges,y)
    Q, incoming = evidence["Q"], evidence["incoming"]
    one = np.tile([1.,0.],n+1)
    require(incoming[:-1].tobytes() == one.tobytes(), "expected a unit incoming lapse")
    ic, fi = incoming[:-1], incoming[-1]
    volume = mu.sum()
    legacy_input = Q*(V@ic)
    legacy_sum = mu@legacy_input
    full_rate_old = (legacy_sum-fi)/volume
    m, pot = V.T@mu, V.T@(mu*Q)
    unit_sum = mu@Q
    full_rate_unit = (unit_sum-fi)/volume
    offset = Q-Q[0]
    centered_input = offset+Q*(V@(ic-one))
    centered_sum = mu@centered_input
    small_rate = (centered_sum-fi)/volume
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
    weights = exact(mu)
    exact_volume = sum(weights)
    ideal_sum = sum(a*b for a,b in zip(weights, exact(Q)))
    legacy_ledger = rate_roundoff(
        ideal_sum, sum(a*b for a,b in zip(weights,exact(legacy_input))),
        exact_volume, fi, legacy_sum, volume, full_rate_old)
    unit_ledger = rate_roundoff(
        ideal_sum, ideal_sum, exact_volume, fi, unit_sum, volume, full_rate_unit)
    centered_ledger = rate_roundoff(
        ideal_sum-Fraction(float(Q[0]))*exact_volume,
        sum(a*b for a,b in zip(weights,exact(centered_input))),
        exact_volume, fi, centered_sum, volume, rate_centered, anchor=Q[0])
    frozen_rhs = exact(saved_rhs)
    solution = exact(evidence["solution"])
    lx = [sum(a*b for a,b in zip(exact(row),solution)) for row in evidence["matrix"]]
    rows_to_report = {}
    for name, load in loads.items():
        load_exact = exact(load)
        rhs_errors = [abs(a-b) for a,b in zip(load_exact,rhs_reference)]
        rows_to_report[name] = {
            "rhs_error_inf_against_exact_dyadic_reference": float(max(rhs_errors)),
            "worst_rhs_slot": rhs_errors.index(max(rhs_errors)),
            "difference_from_saved_rhs_inf": float(max(abs(a-b) for a,b in zip(load_exact,frozen_rhs))),
            "saved_solution_residual_inf_with_this_rhs": float(max(abs(a-b) for a,b in zip(lx,load_exact))),
        }

    inverse = [exact([float.fromhex(item) for item in row]) for row in fixture["surrogate_inverse_hex"]]
    columns = [exact(col) for col in evidence["matrix"].T]
    inverse_defect = max(sum(abs(Fraction(i == j)-sum(a*b for a,b in zip(row,col)))
                             for j,col in enumerate(columns)) for i,row in enumerate(inverse))
    require(float(inverse_defect) == score["inverse_defect_inf"] and inverse_defect <= Fraction(1,8),
            "saved inverse defect check failed")
    old_diff = [x-y for x,y in zip(exact(loads["legacy_two_loads"]), frozen_rhs)]
    # ||L^-1 delta||_inf <= ||C delta||_inf / (1 - ||I-CL||_inf).
    old_exact_solution_shift_bound = max(abs(sum(a*b for a,b in zip(row,old_diff)))
                                        for row in inverse)/(1-inverse_defect)
    require(rows_to_report["centered_small_rate"]["saved_solution_residual_inf_with_this_rhs"]
            == score["solve_residual_inf"], "saved solution residual mismatch")
    return {
        "classification": f"load-only reconstruction from the saved Native N={n} manufactured case",
        "quadrature_nodes_and_centered_rate_and_rhs_byte_match": True,
        "projected_rate_old": float(full_rate_old),
        "projected_rate_without_evaluating_the_unit_basis": float(full_rate_unit),
        "projected_rate_centered": float(rate_centered),
        "rate_error_exact_reference_old": float(Fraction(float(full_rate_old))-rate_reference),
        "rate_error_exact_reference_centered": float(Fraction(float(rate_centered))-rate_reference),
        "rate_shift_if_exactly_summing_stored_unit_basis": float(partition_rate_shift),
        "centered_rate_offset_from_Q_at_first_node": float(small_rate),
        "rate_roundoff_by_operation": {
            "legacy": legacy_ledger,
            "legacy_with_analytic_unit_lapse": unit_ledger,
            "centered": centered_ledger,
        },
        "rows": rows_to_report,
        "bound_on_exact_solution_shift_with_frozen_matrix": float(old_exact_solution_shift_bound),
        "sub_ulp_flux_control": small_flux_control(V,mu,one),
    }


def read_case(path, n):
    archive_sha, evidence_sha = ARCHIVES[n]
    require(sha256(path.read_bytes()).hexdigest() == archive_sha, "result archive hash mismatch")
    with ZipFile(path) as archive:
        provenance = json.loads(archive.read("provenance.json"))
        check_runtime(provenance)
        require(provenance["case"]["n"] == n and
                provenance["source_sha256"]["engine/native_v1/native_cmc.py"] == CMC_SOURCE_SHA,
                "resolution or Native CMC source fingerprint mismatch")
        raw = archive.read("evidence.npz")
        require(sha256(raw).hexdigest() == evidence_sha, "evidence hash mismatch")
        with np.load(BytesIO(raw), allow_pickle=False) as evidence:
            result = evaluate_case(evidence, json.loads(archive.read("fixture.json")),
                                   json.loads(archive.read("score.json")))
    return dict(result, evidence_sha256=evidence_sha, result_archive_sha256=archive_sha,
                runtime=provenance["runtime"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n8_result_archive", type=Path)
    parser.add_argument("n16_result_archive", type=Path)
    args = parser.parse_args()
    result = {
        "classification": "offline load comparisons on two distinct manufactured weak systems",
        "N8": read_case(args.n8_result_archive, 8),
        "N16": read_case(args.n16_result_archive, 16),
    }
    print(json.dumps(result, indent=2, allow_nan=False))
