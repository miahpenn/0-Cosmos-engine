"""Readback only (no matrices built, no eigen solve): R2 smooth low modes from the stored spectra in edge_check_results.json.

Asked by Lumen²: the R2 roots with the smallest |Im| should sit at Re about -0.1 to -1 and converge with refinement.
Stored: full R2 spectra at N8 and N16 (eigenvalues only). Not stored: N32 spectra, any eigenvectors besides the slowest
mode's f node values, and the node positions or mass weights, so the per-node energy readback (Lumen²'s item a) and the
N32 point are not done here.

Predeclared before reading:
B1 For each state and grid, take the R2 roots with Im >= 0, sorted by |Im| ascending; report the lowest three.
B2 CONVERGING if the lowest-|Im| root's Re changes by <= 20% relative from N8 to N16; SHRINKING if |Re| falls by >= 2x;
   DRIFTING otherwise. With two grids this is a two-point reading only (N32 needed for a trend).
B3 Lumen²'s band: Re of the lowest-|Im| root in [-1, -0.1] on each grid.
"""
import json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
d = json.loads((HERE / 'edge_check_results.json').read_text())
out = {}
for fx in ('audits_a12_compatible', 'v1_homogeneous_witness'):
    out[fx] = {}
    for g in ('N8', 'N16'):
        sp = [complex(a, b) for a, b in d[fx][g]['R2']['spectrum_sorted_by_real'] if b >= 0]
        low = sorted(sp, key=lambda z: abs(z.imag))[:3]
        out[fx][g] = [[z.real, z.imag] for z in low]
    a, b = out[fx]['N8'][0][0], out[fx]['N16'][0][0]
    rel = abs(b - a) / abs(a)
    out[fx]['B2'] = 'CONVERGING' if rel <= 0.2 else ('SHRINKING' if abs(b) <= abs(a) / 2 else 'DRIFTING')
    out[fx]['B2_rel_change'] = rel
    out[fx]['B3_in_band'] = {g: -1 <= out[fx][g][0][0] <= -0.1 for g in ('N8', 'N16')}
(HERE / 'readback_low_modes_results.json').write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
