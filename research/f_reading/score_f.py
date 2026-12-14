"""Score the F reading per PREDECLARATION_F_reading.md."""
from pathlib import Path
RUNS = Path(__file__).resolve().parent / "runs"
import json, sys, numpy as np
def load(f): z = json.load(open(f)); return z, np.array(z['rows'], float)
def push_rate(a):
    t, P = a[:, 0], a[:, 1]
    edges = np.arange(0, t[-1] + 1e-12, 0.033); idx = np.digitize(t, edges)
    tb = np.array([t[idx == i].mean() for i in np.unique(idx)]); Pb = np.array([P[idx == i].mean() for i in np.unique(idx)])
    slope = np.polyfit(tb, Pb, 1)[0]
    blocks = [np.polyfit(tb[i:i + 6], Pb[i:i + 6], 1)[0] for i in range(0, len(tb) - 5, 5)]
    return slope, np.std(blocks) / np.sqrt(len(blocks))
for tag in sys.argv[1:]:
    zo, ao = load(RUNS / f'off_{tag}.json'); zf, af = load(RUNS / f'F_{tag}.json')
    so, eo = push_rate(ao); sf, ef = push_rate(af)
    n1 = abs(sf) < 1e-15 and abs(sf) < 2 * ef
    Ho, Hf = ao[:, 6], af[:, 6]; m = ~np.isnan(Ho) & ~np.isnan(Hf)
    n2 = (np.nanmax(Hf) <= np.nanmax(Ho) * (1 + 1e-6)) and (Hf[m][-1] <= Ho[m][-1] * (1 + 1e-6))
    print(f"{tag}: push rate off {so:+.2e} +- {eo:.1e} | F {sf:+.2e} +- {ef:.1e} -> N1 {'PASS' if n1 else 'FAIL'}")
    print(f"      centre |H| max off {np.nanmax(Ho):.3e} F {np.nanmax(Hf):.3e}; end off {Ho[m][-1]:.3e} F {Hf[m][-1]:.3e} -> N2 {'PASS' if n2 else 'FAIL'}")
    print(f"      K[0] end off {ao[-1,2]:.6e} F {af[-1,2]:.6e} diff {af[-1,2]-ao[-1,2]:+.2e}; alpha[0] diff {af[-1,4]-ao[-1,4]:+.2e}; centre K spread end off {ao[-1,3]:.2e} F {af[-1,3]:.2e}")
    print(f"      F holds: {sum(zf['holds'].values())}  ({len(zf['holds'])} kinds)")
