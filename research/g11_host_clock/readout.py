"""Offline G-11 readout for a single cell and an independently resolved host phase."""

from bisect import bisect_left
from itertools import pairwise
from math import ceil, floor, isfinite, pi, tau
from pathlib import Path
import argparse
import json


class ReadoutError(ValueError):
    pass


REQUIRED = ("phase", "tau_centre", "tau_wall", "ln_proper_volume")


def _number(value):
    if type(value) not in (int, float) or not isfinite(value):
        raise ReadoutError("expected a finite number")
    return float(value)


def readout(record):
    """Return direct proper-volume changes between whole host phase crossings."""
    if not isinstance(record, dict) or record.get("schema") != "g11-host-clock/1":
        raise ReadoutError("unsupported input schema")
    sources = record.get("sources")
    if not isinstance(sources, dict) or not all(
        isinstance(sources.get(k), str) and sources[k].strip()
        for k in ("volume", "phase", "centre_clock", "wall_clock")
    ):
        raise ReadoutError("volume, phase and both clock sources are required")
    samples = record.get("samples")
    if not isinstance(samples, list) or len(samples) < 2:
        raise ReadoutError("at least two synchronized samples are required")
    series = {k: [] for k in REQUIRED}
    for row in samples:
        if not isinstance(row, dict) or not all(k in row for k in REQUIRED):
            raise ReadoutError("sample lacks phase, proper volume or one of the clocks")
        if row.get("phase_resolved") is not True:
            raise ReadoutError("phase not qualified for the whole supplied segment")
        for k in REQUIRED:
            series[k].append(_number(row[k]))
    phase = series["phase"]
    # This local check is necessary but cannot establish phase provenance or rule
    # out a missed turn by a tracker: phase must already have been qualified.
    if any(not 0 < b - a < pi for a, b in pairwise(phase)):
        raise ReadoutError("phase must increase by less than pi per sample")
    for key in ("tau_centre", "tau_wall"):
        if any(not 0 < b - a < float("inf") for a, b in pairwise(series[key])):
            raise ReadoutError(f"{key} must increase monotonically")

    def at(q):
        hi = bisect_left(phase, q)
        if hi < len(phase) and q == phase[hi]:
            return tuple(series[key][hi] for key in REQUIRED[1:])
        if not 0 < hi < len(phase):
            raise ReadoutError("cycle boundary outside samples")
        w = (q - phase[hi - 1]) / (phase[hi] - phase[hi - 1])
        return tuple((1 - w)*series[key][hi - 1] + w*series[key][hi]
                     for key in REQUIRED[1:])

    first = ceil(phase[0] / tau)
    last = floor(phase[-1] / tau)
    # Do not extrapolate if the division rounded an endpoint onto an integer.
    if first*tau < phase[0]:
        first += 1
    if last*tau > phase[-1]:
        last -= 1
    cycles = []
    if first < last:
        t0, w0, v0 = at(first*tau)
        for n in range(first, last):
            t1, w1, v1 = at((n+1)*tau)
            dtc, dtw, dn = _number(t1-t0), _number(w1-w0), _number((v1-v0)/3)
            if min(dtc, dtw) <= 0:
                raise ReadoutError("unresolved interpolated proper-time interval")
            cycles.append({
                "cycle": n,
                "phase_start": n*tau, "phase_end": (n+1)*tau,
                "tau_centre_start": t0, "tau_centre_end": t1,
                "tau_wall_start": w0, "tau_wall_end": w1,
                "delta_tau_centre": dtc, "delta_tau_wall": dtw,
                "delta_volume_efolds": dn,
                "expansion_per_radian": _number(dn/tau),
                "centre_to_wall_elapsed_ratio": _number(dtc/dtw),
                "omega_centre_mean": _number(tau/dtc),
                "H_volume_wall_mean": _number(dn/dtw),
            })
            t0, w0, v0 = t1, w1, v1
    return {
        "schema": "g11-host-clock-result/1", "sources": sources,
        "status": "cycles_reported" if cycles else "no_complete_cycle",
        "phase_range": [phase[0], phase[-1]],
        "phase_range_used": [first*tau, last*tau] if cycles else None,
        "cycles": cycles,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    args = parser.parse_args()
    try:
        result = readout(json.loads(args.record.read_text()))
    except (ValueError, OSError, OverflowError) as exc:
        parser.exit(2, f"G-11 readout refused: {exc}\n")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
