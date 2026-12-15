"""Explicit frozen radial roster projection through the existing P4 consumers.

This adapter neither advances a roster nor owns any flux. Counts are extensive
per unit solid angle; p_r is native covariant radial momentum. Geometry is
flat, shell volumes are exact for the uniform radial grid, and field/force
quantities are centre samples. This is not a live production caller.
"""
from dataclasses import dataclass, field
from math import isfinite

import numpy as np

from .lattice_wall import is_lattice_wall
from .sd_p4_zero_step import ExchangeLeg, Stream, _FrozenSource, _prepare

NATIVE_FRAME = "flat-native-covariant-radial-v1"
RESOLVED_OWNER = "resolved_sd"
_SPECIES = {"D": "d", "free_S": "free_s"}
_RTOL_GRID = 1e-12  # Uniform radial convention already used by _prepare.


@dataclass(frozen=True, slots=True)
class RosterEntry:
    packet_id: str
    cell: int
    species: str
    count: float  # Extensive, per unit solid angle.
    p_r: float
    L2: float = 0.0
    owner: str = RESOLVED_OWNER


@dataclass(frozen=True, slots=True)
class ShellExchange:
    """Extensive shell rates under centre-sample quadrature, per solid angle."""

    cell: int
    packet_id: str
    matter_energy: float
    matter_radial_momentum: float
    scalar_energy: float
    scalar_radial_momentum: float


@dataclass(frozen=True, slots=True)
class FrozenStageSource:
    """A single source for the P4 consumers of this exact frozen slice."""

    _source: _FrozenSource = field(repr=False)
    active_cells: int
    volumes: tuple[float, ...]
    roster: tuple[RosterEntry, ...]
    centre_densitized_exchange: tuple[ExchangeLeg, ...]
    shell_exchange: tuple[ShellExchange, ...]
    _beta: float = field(repr=False)

    def observe(self, grid, geometry, fields, matter, *, lambda_m=2.0):
        """Read matter, scalar, and geometry terms; no transport or solver step."""
        from .scalar_system import scalar_rhs_arrays
        from .v55_matter import total_matter_projection
        from .v55_pirk_adapter import geometry_stage_terms

        source = self._source
        source._check(grid, geometry, fields, matter)
        if _volumes(grid, self.active_cells) != self.volumes:
            raise ValueError("P4 source grid measure changed")
        result = (
            total_matter_projection(grid, geometry, fields, matter, p4_zero_step=source),
            scalar_rhs_arrays(grid, geometry, fields, p4_zero_step=source),
            geometry_stage_terms(grid, geometry, fields, matter, lambda_m=lambda_m,
                                 p4_zero_step=source),
        )
        source._check(grid, geometry, fields, matter)
        if _volumes(grid, self.active_cells) != self.volumes:
            raise ValueError("P4 source grid measure changed")
        return result

    def _rebind_gauge_only(self, grid, geometry, fields, matter, *, transition):
        """Copy-only native diagnostic seam, not a general metric admission."""
        old = self._source.geometry
        self._source._check(grid, old, fields, matter)
        if geometry is old or _volumes(grid, self.active_cells) != self.volumes:
            raise ValueError("P4 gauge rebind requires a distinct slice and the same shell measure")
        if transition not in ("outer_Aa", "cmc_alpha"):
            raise ValueError("unsupported P4 gauge rebind transition")
        for name in ("a", "b", "X", "alpha", "beta", "Aa", "K", "Lambda", "B"):
            a, b = np.asarray(getattr(old, name)), np.asarray(getattr(geometry, name))
            if a.shape != b.shape or a.dtype != b.dtype or not np.all(np.isfinite(b)):
                raise ValueError(f"P4 gauge rebind changed shape, dtype or finiteness: {name}")
            if name == "alpha" and transition == "cmc_alpha":
                if not np.all(b > 0) or b[-1] != 1:
                    raise ValueError("P4 CMC trial lapse must be positive and normalized at the outer cell")
            elif name == "Aa" and transition == "outer_Aa":
                if a[:-1].tobytes() != b[:-1].tobytes():
                    raise ValueError("P4 boundary trial changed interior Aa")
            elif a.tobytes() != b.tobytes():
                raise ValueError(f"P4 gauge rebind changed an unowned field: {name}")
        return _bind_roster(grid, geometry, fields, matter, self.roster, self.volumes,
                            self.active_cells, self._beta)

    def charge_density(self, grid, geometry, fields, *, rho_dm=None):
        self._source._check(grid, geometry, fields)
        if _volumes(grid, self.active_cells) != self.volumes:
            raise ValueError("P4 source grid measure changed")
        return self._source.scalar_charge(grid, geometry, fields, rho_dm)


def _volumes(grid, active_cells):
    if is_lattice_wall(grid):
        raise ValueError("P4 source adapter does not admit a native lattice wall")
    r = np.asarray(grid.centers, dtype=float)
    if (r.ndim != 1 or r.size < 3 or not np.all(np.isfinite(r)) or r[0] <= 0
            or not np.all(np.diff(r) > 0)):
        raise ValueError("P4 source requires a uniform positive radial grid")
    # Native centres are (i+1/2)dr. Treat the last cell as unsupported/guard
    # in this first adapter; boundary transport has no role in this stage.
    if type(active_cells) is not int or not 1 <= active_cells < r.size:
        raise ValueError("declare a physical active prefix with at least one outer guard")
    dr = 2 * float(r[0])
    spacing = getattr(grid, "dr", dr)
    if (not isfinite(dr) or not isfinite(spacing)
            or not np.isclose(spacing, dr, rtol=_RTOL_GRID, atol=0.0)
            or not np.allclose(r, (np.arange(r.size) + 0.5) * dr, rtol=_RTOL_GRID, atol=0.0)):
        raise ValueError("P4 source requires the uniform native centre-based grid")
    try:
        unit = dr**3 / 3.0
        vol = tuple(unit * (3*i*(i+1) + 1) for i in range(active_cells))
    except OverflowError as exc:
        raise ValueError("unsupported shell volume") from exc
    if any(not isfinite(v) or v <= 0 for v in vol):
        raise ValueError("unsupported shell volume")
    return vol


def _scalar(value):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError("P4 roster values must be finite real scalars")
    return float(value)


def prepare_stage(grid, geometry, fields, matter, roster, *, active_cells, frame,
                  enabled=False, beta=-0.04, electromagnetic_projection=None):
    """Bind one accepted roster to one frozen slice; do not submit any faces."""
    if enabled is not True:
        raise ValueError("P4 stage source requires explicit opt-in")
    if type(frame) is not str or frame != NATIVE_FRAME:
        raise ValueError("P4 source requires the native radial frame")
    if electromagnetic_projection is not None or matter.charged_dust is not None:
        raise ValueError("P4 source does not admit EM or charged dust")
    vol = _volumes(grid, active_cells)
    n = len(grid.centers)
    for name, constant in (("a", 1), ("b", 1), ("X", 1), ("alpha", 1), ("beta", 0),
                           ("Aa", 0), ("K", 0), ("Lambda", 0), ("B", 0)):
        value = np.asarray(getattr(geometry, name))
        if value.shape != (n,) or not np.all(value == constant):
            raise ValueError("P4 source requires the flat frozen unit-lapse zero-shift slice")
    beta = _scalar(beta)
    records, ids = [], set()
    for row in roster:
        if type(row) is not RosterEntry or type(row.owner) is not str or row.owner != RESOLVED_OWNER:
            raise ValueError("P4 source requires resolved ownership; exterior or foreign records refuse")
        if type(row.packet_id) is not str or not row.packet_id or row.packet_id in ids:
            raise ValueError("P4 roster requires unique global packet IDs")
        if type(row.cell) is not int or not 0 <= row.cell < active_cells:
            raise ValueError("P4 roster entry outside the physical active cells")
        if type(row.species) is not str or row.species not in _SPECIES:
            raise ValueError("P4 source requires resolved D or already-free S")
        count, p_r, L2 = _scalar(row.count), _scalar(row.p_r), _scalar(row.L2)
        if count <= 0 or L2 < 0:
            raise ValueError("P4 roster requires positive count and nonnegative L²")
        ids.add(row.packet_id)
        records.append(RosterEntry(row.packet_id, row.cell, row.species, count, p_r, L2))
    records.sort(key=lambda row: (row.cell, row.packet_id))
    return _bind_roster(grid, geometry, fields, matter, tuple(records), vol, active_cells, beta)


def _bind_roster(grid, geometry, fields, matter, records, vol, active_cells, beta):
    """Bind only a previously validated immutable roster; never compute faces."""
    streams = tuple(Stream(row.cell, row.packet_id, _SPECIES[row.species],
                           row.count / vol[row.cell], row.p_r, row.L2)
                    for row in records)
    # centre_open admits cell 0 to the projection. Empty faces are deliberate:
    # the roster-to-stage seam must never also apply a transport rate.
    source, faces, densitized, blocked = _prepare(
        grid, geometry, fields, matter, streams, faces=(), beta=beta, centre_open=True,
    )
    if faces or blocked:
        raise ValueError("P4 stage-source preparation produced an unexpected face record")
    shell = []
    for leg in densitized:
        i = leg.cell
        # Flat native sqrt(G)H = r_i². Replace the centre density factor
        # by the exact V_i, not dr*r_i² and not an angle-integrated volume.
        centre_a = float(grid.centers[i]) ** 2
        ratio = vol[i] / centre_a
        e, p = leg.matter_energy * ratio, leg.matter_momentum * ratio
        if not isfinite(e) or not isfinite(p):
            raise ValueError("P4 source produced nonfinite extensive shell rates")
        shell.append(ShellExchange(i, leg.stream_id, e, p, -e, -p))
    source._check(grid, geometry, fields, matter)
    if _volumes(grid, active_cells) != vol:
        raise ValueError("P4 source grid measure changed")
    return FrozenStageSource(source, active_cells, vol, records, densitized, tuple(shell), beta)
