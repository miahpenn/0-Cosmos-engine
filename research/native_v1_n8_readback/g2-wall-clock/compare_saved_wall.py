"""Compare the two retained G-2 cases using saved bytes and rational arithmetic."""
from fractions import Fraction as F
from hashlib import sha1, sha256
from io import BytesIO
import json
from math import ulp
from pathlib import Path
from zipfile import ZipFile

import numpy as np


ROOT = Path(__file__).resolve().parent
N8_LAUNCHER = "G2-N8-held-launcher-offline-review.zip"
N8_EVAL = "G2-N8-zero-step-wall-clock-evaluation.zip"
N16_LAUNCHER = "G2-N16-launcher-offline-review.zip"
N16_EVAL = "G2-N16-zero-step-wall-clock-evaluation.zip"
ARCHIVE_SHA256 = {
    N8_LAUNCHER: "364f7341faabfd32582171a374a997a36409fb14e501af756d0c9f103faa0867",
    N8_EVAL: "da27ddb6240831fc3139d8fbf354c9efcaf2f8c697cac4ea1a08c4262242dcaf",
    N16_LAUNCHER: "540dfdd28b4f6b36839421968b050b37ecd93ec7d1239ca021944ed3748eedcb",
    N16_EVAL: "f656017e851a2367eebe7a7746163901516a896e36ffe70a3d31ad26a393d69e",
}
CALLS = {"source": 1, "wall_clock_i": 1, "scaled_solve": 1, "time_steps": 0}
KAP = float.fromhex("0x1.921fb54442d18p+4")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def read_archive(name, data):
    require(digest(data) == ARCHIVE_SHA256[name], f"archive fingerprint mismatch: {name}")
    with ZipFile(BytesIO(data)) as archive:
        files = {member: archive.read(member) for member in archive.namelist()}
        require(len(files) == len(archive.namelist()), f"duplicate member in {name}")
    manifest = dict(line.split("  ", 1)[::-1] for line in files.pop("SHA256SUMS").decode().splitlines())
    require(manifest == {member: digest(raw) for member, raw in files.items()},
            f"manifest mismatch: {name}")
    return files


def read_binding(n, launcher, result):
    preflight = launcher["preflight.json"]
    if n == 8:
        require(preflight == result["preflight.json"], "N=8 preflight copies differ")
    pre = json.loads(preflight)
    pins = json.loads(launcher["pins.json"])
    attempt = json.loads(result["attempt.json"])
    complete = json.loads(result["completion.json"])
    require(attempt["case"] == pre["case"] ==
            {"clock": "i", "epsilon": "1/32", "geometry": "flat", "n": n,
             "order_per_half_cell": 36, "radius": 1, "time_steps": 0},
            f"N={n} case mismatch")
    require(pre["status"] == "held-preflight" and pre["native_calls"] == 0
            and attempt["status"] == "started" and complete["status"] == "scored"
            and complete["attempt_id"] == attempt["attempt_id"] and complete["calls"] == CALLS
            and pre["entry_point"] == attempt["entry_point"] == complete["entry_point"]
            == f"native-v1-g2-wall-clock-i/n{n}/v1"
            and result["verified-completion.json"] == result["completion.json"],
            f"N={n} receipt identity mismatch")
    require(complete["preflight_sha256"] == attempt["preflight_sha256"] == digest(preflight)
            and complete["attempt_sha256"] == digest(result["attempt.json"])
            and complete["evidence_sha256"] == digest(result["evidence.npz"])
            and complete["score_sha256"] == digest(result["score.json"]), f"N={n} receipt hash mismatch")
    paths = {"launcher": "launch_gate.py", "scorer": "score_wall_gate.py",
             "source_archive": "native-source.zip", "runtime": "runtime.json"}
    require(pre["files"] == pins["files"] == {key: digest(launcher[path]) for key, path in paths.items()}
            and pre["pins_sha256"] == digest(launcher["pins.json"])
            and pre["base_commit"] == pins["base_commit"] and pre["sources"] == pins["sources"],
            f"N={n} launcher binding mismatch")
    with ZipFile(BytesIO(launcher["native-source.zip"])) as source:
        actual = {}
        for name in source.namelist():
            raw = source.read(name)
            blob = sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
            actual[name] = {"git_blob": blob, "sha256": digest(raw)}
    require(actual == pre["sources"], f"N={n} source blobs mismatch")
    return pre, complete


def poly(coefficients, y):
    return sum(c*y**i for i, c in enumerate(coefficients))


def slope_scale(n, face):
    return F(1 if face == 0 else 2*face - 1, n*n)


def read_case(n, files, cubic, epsilon, analytic_rate):
    derivative = [i*c for i, c in enumerate(cubic) if i]
    laplacian = [(4*i+6)*c for i, c in enumerate(derivative)]
    with np.load(BytesIO(files["evidence.npz"]), allow_pickle=False) as data:
        rhs = list(map(F, data["rhs"].tolist()))
        matrix = data["matrix"].tolist()
        solution = list(map(F, data["solution"].tolist()))
        wall_slope = list(map(F, data["wall_slope"].tolist()))
        datum, factor, anchor, rate, lapse, flux = map(F, data["readbacks"].tolist())
        q = data["Q"]
        y = list(map(F, data["y"].tolist()))
        source = [(1+epsilon*poly(laplacian, node))/(1+epsilon*poly(cubic, node)) for node in y]
        encoded = np.array([(KAP/2)*((2*float(value))/KAP) for value in source])
        require(len(y) == 72*n and encoded.tobytes() == q.tobytes() and anchor == F(float(q[0])),
                f"N={n} manufactured source mismatch")
        q_digest = digest(q.tobytes())
    score = json.loads(files["score.json"])
    wall_slot = 2*n
    require(len(solution) == 2*n+3 and matrix[-1] == [int(i == wall_slot) for i in range(len(solution))]
            and rhs[-1] == solution[wall_slot] == 0 and lapse == 1 and datum == 0 and factor == 2,
            f"N={n} wall clock or prescribed flux mismatch")
    require(float(rate) == float(anchor)+float(solution[-1]) == score["rate"], f"N={n} rate mismatch")
    centre_y = F(2*n-1, 2*n)**2
    centre_lapse = analytic_rate*(1+epsilon*poly(cubic, centre_y))
    require(float(centre_lapse) == score["analytic_last_centre"], f"N={n} last-centre target mismatch")
    terms = {i: factor*w*x for i, (w, x) in enumerate(zip(wall_slope, solution[:-1])) if w}
    slope_flux = factor*solution[wall_slot+1]/slope_scale(n, n)
    exact_flux = sum(terms.values())
    rounding_allowance = F(32, 2**53)*sum(map(abs, terms.values()))
    residual = max(abs(sum(F(a)*x for a, x in zip(row, solution))-b) for row, b in zip(matrix, rhs))
    require(abs(flux-exact_flux) <= rounding_allowance and float(flux) == score["derivative_flux"]
            and abs(flux) <= F(score["derivative_flux_bound"]) <= F("3e-10")
            and float(residual) == score["solve_residual"], f"N={n} reconstructed flux or residual mismatch")
    return {
        "quadrature_nodes": len(y), "encoded_Q_sha256": q_digest,
        "wall_lapse": float(lapse), "last_centre_y": str(centre_y),
        "last_centre_lapse": score["last_centre_lapse"],
        "analytic_last_centre_lapse": str(centre_lapse),
        "projected_rate": float(rate), "projected_rate_hex": float(rate).hex(),
        "rate_error_ulp_at_analytic_target": float((rate-analytic_rate)/F(ulp(float(analytic_rate)))),
        "prescribed_flux": float(datum), "derivative_flux": float(flux),
        "derivative_flux_bound": score["derivative_flux_bound"],
        "analytic_slope_slot_flux": float(slope_flux),
        "captured_flux_by_slot": {i: float(value) for i, value in terms.items()},
        "solve_residual_inf": float(residual),
    }, solution


def shared_faces(coarse, fine, cubic, epsilon, analytic_rate):
    derivative = [i*c for i, c in enumerate(cubic) if i]
    rows = []
    for i in range(9):
        j = 2*i
        r = F(i, 8)
        y = r*r
        exact_delta = analytic_rate*(1+epsilon*poly(cubic, y))-1
        exact_slope = analytic_rate*epsilon*poly(derivative, y)
        delta8, delta16 = coarse[2*i], fine[2*j]
        slope8 = coarse[2*i+1]/slope_scale(8, i)
        slope16 = fine[2*j+1]/slope_scale(16, j)
        rows.append({
            "r": str(r), "y": str(y),
            "N8_lapse_error": float(delta8-exact_delta), "N16_lapse_error": float(delta16-exact_delta),
            "N16_minus_N8_lapse": float(delta16-delta8),
            "N8_y_slope_error": float(slope8-exact_slope), "N16_y_slope_error": float(slope16-exact_slope),
            "N16_minus_N8_y_slope": float(slope16-slope8),
        })
    return rows


def compare():
    n8_launch = read_archive(N8_LAUNCHER, (ROOT/N8_LAUNCHER).read_bytes())
    n8 = read_archive(N8_EVAL, (ROOT/N8_EVAL).read_bytes())
    n16_bundle = read_archive(N16_EVAL, (ROOT/N16_EVAL).read_bytes())
    n16_launch = read_archive(N16_LAUNCHER, n16_bundle[N16_LAUNCHER])
    n16 = {path.removeprefix("evaluation/"): raw for path, raw in n16_bundle.items()
           if path.startswith("evaluation/")}
    pre8, completion8 = read_binding(8, n8_launch, n8)
    pre16, completion16 = read_binding(16, n16_launch, n16)
    require(all(n8_launch[name] == n16_launch[name] for name in ("native-source.zip", "runtime.json"))
            and all(pre8[key] == pre16[key] for key in ("base_commit", "sources", "runtime")),
            "N=8 and N=16 source or runtime differ")
    fixture = json.loads(n16_launch["profile-continuity.json"])
    cubic = list(map(F, fixture["unchanged_cubic_coefficients"]))
    epsilon = F(fixture["epsilon"])
    analytic_rate = 1/(1+epsilon*poly(cubic, F(1)))
    require(analytic_rate == F(1061229604, 1060826945)
            and sum(i*c for i, c in enumerate(cubic)) == 0, "analytic wall target mismatch")
    n8_result, coarse = read_case(8, n8, cubic, epsilon, analytic_rate)
    n16_result, fine = read_case(16, n16, cubic, epsilon, analytic_rate)
    require(n16_result["encoded_Q_sha256"] == fixture["encoded_Q_sha256"], "N=16 source digest differs")
    rows = shared_faces(coarse, fine, cubic, epsilon, analytic_rate)
    return {
        "archive_sha256": ARCHIVE_SHA256, "native_source_commit": pre8["base_commit"],
        "wall_overlay_blob": pre8["sources"]["engine/native_v1/wall_cmc.py"]["git_blob"],
        "runtime": pre8["runtime"], "analytic_rate": str(analytic_rate),
        "saved_call_counts_each": CALLS, "new_native_calls": 0,
        "N8": {"completion": completion8, **n8_result},
        "N16": {"completion": completion16, **n16_result},
        "shared_faces": rows,
        "max_shared_face_lapse_difference": max(abs(row["N16_minus_N8_lapse"]) for row in rows),
        "max_shared_face_y_slope_difference": max(abs(row["N16_minus_N8_y_slope"]) for row in rows),
    }


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, sort_keys=True, allow_nan=False))
