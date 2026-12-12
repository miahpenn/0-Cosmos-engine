"""Opt-in same-slice actual-wall rates for the reviewed cubic N=8 inputs.

Input loading, each lapse solve, and each RHS evaluation are separate calls.
Nothing in this module enters a time integrator or a historical rate adapter.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from types import MappingProxyType

import numpy as np
from numpy.polynomial import polynomial as poly

N = 8
RADIUS = 1.0
_NATIVE_INPUT = "99af6bb1d85b874976cc379fe328adb8ff11a4bad83769861252efa9587b3e60"
_PRODUCTION_INPUT = "0559f019b8b54438eda859195243a5a11c67e0517d792ed85107a83e654ae8e4"
_SCALARS = ("S", "P_S", "D", "P_D", "phi", "Pi")
_SPECIES = ("dark_matter", "baryons", "radiation")
_FLUID_ROWS = ("rest", "energy_t", "momentum_r")
_NATIVE_GEOMETRY = ("p", "k", "ell", "J", "RV", "L0", "K", "kh", "eh", "w")
_PRODUCTION_GEOMETRY = ("a", "b", "X", "K", "Aa", "Lambda", "beta", "B")
_FACE_WEIGHTS = tuple(Fraction(n, 2816) for n in (3675, -1225, 441, -75))


def _frozen(value):
    array = np.asarray(value, dtype="<f8", order="C")
    return np.frombuffer(array.tobytes(), dtype="<f8").reshape(array.shape)


def _sha(data):
    return sha256(data).hexdigest()


def _load(path, expected_sha):
    data = Path(path).read_bytes()
    if _sha(data) != expected_sha:
        raise ValueError("wrong serialized cubic input")
    with np.load(BytesIO(data), allow_pickle=False) as archive:
        return {name: _frozen(archive[name]) for name in archive.files}


def _matter(data):
    return {
        species: tuple(data[f"matter/{species}/{row}"] for row in _FLUID_ROWS)
        for species in _SPECIES
    }


def _scalars(data):
    return tuple(data[f"scalar/{name}"] for name in _SCALARS)


@dataclass(frozen=True, eq=False)
class NativeInput:
    assembly: object
    geometry: object
    matter: object
    scalars: tuple
    moments: object
    registry: object
    geometry_boundary: float
    scalar_boundary: np.ndarray


@dataclass(frozen=True, eq=False)
class _UnshiftedLapse:
    space: object
    delta: np.ndarray

    def __call__(self, y, order=0):
        return self.space.basis(y, order) @ self.delta + (1.0 if order == 0 else 0.0)

    def minimum(self):
        values = []
        for i in range(self.space.n):
            local = self.space.local(i) @ self.delta[2 * i : 2 * i + 4]
            roots = poly.polyroots(poly.polyder(local))
            extrema = [
                float(x.real) for x in roots if abs(x.imag) < 1e-12 and 0 < x.real < 1
            ]
            values.extend(1.0 + poly.polyval([0.0, 1.0, *extrema], local))
        return float(min(values))


@dataclass(frozen=True, eq=False)
class NativeWall:
    inputs: NativeInput
    lapse: _UnshiftedLapse
    rate: float
    rate_offset: float
    minimum_lapse: float
    wall_lapse: float
    prescribed_flux: float
    physical_flux: float
    matrix: np.ndarray
    rhs: np.ndarray
    solution: np.ndarray
    nodes: np.ndarray
    volume_weights: np.ndarray
    inverse_metric: np.ndarray
    Q: np.ndarray
    wall_row: np.ndarray
    wall_y_derivative_row: np.ndarray
    wall_factor: float
    rate_anchor: float

    def consume(self, A, S, raw, sc, mg, geometry_boundary, scalar_boundary):
        p = self.inputs
        if not (
            A is p.assembly
            and S is p.geometry
            and raw is p.matter
            and sc is p.scalars
            and mg is p.moments
            and geometry_boundary == p.geometry_boundary
            and scalar_boundary is p.scalar_boundary
            and self.lapse.space is A.lapse
            and np.array_equal(A.cy, self.nodes)
            and np.array_equal(A.lapse.e, self.wall_row)
            and A.lapse.er.tobytes() == self.wall_y_derivative_row.tobytes()
        ):
            raise ValueError("Native wall result belongs to different inputs")
        return p.registry, (
            self.lapse,
            self.rate,
            {
                "physical_flux": self.physical_flux,
                "alpha_min": self.minimum_lapse,
            },
        )

    def cmc_operands(self):
        return (
            self.matrix,
            self.rhs,
            self.solution,
            self.volume_weights,
            self.Q,
            self.inverse_metric,
        )

    def readbacks(self):
        return {
            "physical_input_sha256": _NATIVE_INPUT,
            "delta_coefficients": self.lapse.delta.tolist(),
            "rate": self.rate,
            "rate_offset": self.rate_offset,
            "rate_anchor": self.rate_anchor,
            "lapse_minimum": self.minimum_lapse,
            "wall_lapse": self.wall_lapse,
            "prescribed_flux": self.prescribed_flux,
            "physical_flux": self.physical_flux,
            "matrix_sha256": _sha(self.matrix.tobytes()),
            "rhs_sha256": _sha(self.rhs.tobytes()),
            "solution_sha256": _sha(self.solution.tobytes()),
            "nodes_sha256": _sha(self.nodes.tobytes()),
            "volume_weights_sha256": _sha(self.volume_weights.tobytes()),
            "inverse_metric_sha256": _sha(self.inverse_metric.tobytes()),
            "Q_sha256": _sha(self.Q.tobytes()),
            "wall_row_sha256": _sha(self.wall_row.tobytes()),
            "wall_value_row": self.wall_row.tolist(),
            "wall_y_derivative_row": self.wall_y_derivative_row.tolist(),
            "wall_y_derivative_row_sha256": _sha(self.wall_y_derivative_row.tobytes()),
            "wall_factor": self.wall_factor,
        }


def load_native_cubic(path):
    """Load the reviewed Native physical state without a legacy incoming gauge."""
    from .native_v1 import composed
    from .native_v1.moments import MomentGrid
    from .native_v1.scalar import StructuralRegistry

    data = _load(path, _NATIVE_INPUT)
    assembly = composed.Integrated(N)
    physical_geometry = {key: data[f"geometry/{key}"] for key in _NATIVE_GEOMETRY}
    # Both pinned geometry operators unpack this key for the legacy branch.
    # The empty array cannot initialize a legacy solve.
    geometry = MappingProxyType(dict(physical_geometry, incoming=_frozen([])))
    matter = MappingProxyType(_matter(data))
    scalars = _scalars(data)
    moments = MomentGrid(assembly)
    registry = StructuralRegistry(assembly, geometry, matter, scalars, moments)
    return NativeInput(
        assembly,
        geometry,
        matter,
        scalars,
        moments,
        registry,
        float(data["boundary/geometry_g"]),
        data["boundary/scalar_flux"],
    )


def solve_native_cubic_wall(inputs, *, clock_atol, derivative_flux_atol):
    """Solve the actual-wall problem once. The tolerances belong to the caller."""
    from .native_v1 import wall_cmc

    # Use the wall checker for the established tolerances and stop before solving
    # if the caller did not provide finite, nonnegative bounds.
    if not all(np.isfinite(v) and v >= 0 for v in (clock_atol, derivative_flux_atol)):
        raise ValueError("finite nonnegative Native wall tolerances required")
    A, S = inputs.assembly, inputs.geometry
    args = [S[key] for key in ("k", "ell", "L0", "p", "K")]
    wall = wall_cmc.solve_wall_clock_i(A, *args, inputs.registry)
    result = wall.result
    wall_cmc.check_wall_readouts(
        result, clock_atol=clock_atol, derivative_flux_atol=derivative_flux_atol
    )
    if not (
        np.array_equal(wall.y, A.cy)
        and np.array_equal(wall.system.matrix[-1, :-1], A.lapse.e)
    ):
        raise ValueError("Native wall record uses different CMC nodes or wall row")
    solution = _frozen(wall.solution)
    delta = solution[:-1]
    if not np.array_equal(delta, result.delta_coeff):
        raise ValueError("Native unshifted solution and readback differ")
    wall_slope = _frozen(wall.wall_slope)
    wall_factor = float(wall.wall_factor)
    if wall_slope.shape != delta.shape or not np.isfinite(wall_slope).all():
        raise ValueError("invalid Native wall derivative row")
    if wall_slope.tobytes() != A.lapse.er.tobytes():
        raise ValueError("Native wall derivative row differs from assembly")
    k_wall, ell_wall = A.pface @ S["k"], A.pface @ S["ell"]
    expected_factor = float(
        2 * A.Y**1.5 * np.exp(S["L0"] + A.Y * ell_wall + A.Y * k_wall / 2)
    )
    if (
        not np.isfinite(wall_factor)
        or wall_factor <= 0
        or wall_factor != expected_factor
    ):
        raise ValueError("Native wall derivative factor differs from assembly")
    if float(wall_factor * (wall_slope @ delta)) != result.derivative_wall_flux:
        raise ValueError("Native wall derivative flux does not replay")
    lapse = _UnshiftedLapse(A.lapse, delta)
    minimum = lapse.minimum()
    if not np.isfinite(minimum) or minimum <= 0:
        raise ValueError("nonpositive Native actual-wall lapse")
    return NativeWall(
        inputs,
        lapse,
        float(result.rate),
        float(result.rate_offset),
        minimum,
        float(result.wall_lapse),
        float(result.prescribed_wall_flux),
        float(result.derivative_wall_flux),
        _frozen(wall.system.matrix),
        _frozen(wall.system.rhs),
        solution,
        _frozen(wall.y),
        _frozen(wall.mu),
        _frozen(wall.s2),
        _frozen(wall.Q),
        _frozen(wall.system.matrix[-1, :-1]),
        wall_slope,
        wall_factor,
        float(wall.system.q_anchor),
    )


def evaluate_native_cubic_rhs(inputs, wall):
    """Evaluate the Native cubic rate using its own actual-wall result."""
    from .native_v1 import composed_wall

    if type(wall) is not NativeWall or wall.inputs is not inputs:
        raise ValueError("Native RHS requires its own actual-wall result")
    return composed_wall.evaluate(
        inputs.assembly,
        inputs.geometry,
        inputs.matter,
        inputs.scalars,
        inputs.moments,
        inputs.geometry_boundary,
        inputs.scalar_boundary,
        wall=wall,
    )


@dataclass(frozen=True, eq=False)
class ProductionInput:
    grid: object
    geometry_fields: object
    scalar_fields: tuple
    matter_fields: object


@dataclass(frozen=True, eq=False)
class ProductionWall:
    inputs: ProductionInput
    shape: np.ndarray
    Q: np.ndarray
    volume_weights: np.ndarray
    volume: float
    centres: np.ndarray
    X: np.ndarray
    alpha: np.ndarray
    actual_face_shape: Fraction
    target_rate: float
    actual_face_lapse: float

    def shape_readbacks(self):
        return {
            "physical_input_sha256": _PRODUCTION_INPUT,
            "shape": self.shape.tolist(),
            "Q": self.Q.tolist(),
            "volume_weights": self.volume_weights.tolist(),
            "volume": self.volume,
            "centres": self.centres.tolist(),
            "X": self.X.tolist(),
        }


def load_production_cubic(path):
    """Load the reviewed production physical state without an initializer."""
    from . import lattice_wall

    data = _load(path, _PRODUCTION_INPUT)
    return ProductionInput(
        lattice_wall.lattice_wall_grid(N, RADIUS, clock="i"),
        MappingProxyType(
            {key: data[f"geometry/{key}"] for key in _PRODUCTION_GEOMETRY}
        ),
        _scalars(data),
        MappingProxyType(_matter(data)),
    )


def _production_stage(inputs, alpha):
    from . import lattice_wall, v55_pirk_adapter
    from .matter_system import ConservedSpecies
    from .production_kernel import ProductionState
    from .scalar_system import ScalarFields
    from .v55_matter import V55MatterState

    grid = inputs.grid
    if not (
        lattice_wall.is_lattice_wall(grid)
        and grid.n == N
        and grid.r_max == RADIUS
        and grid.clock == "i"
    ):
        raise ValueError("production cubic input requires the N=8 clock-i wall")
    if np.any(inputs.geometry_fields["beta"]) or np.any(inputs.geometry_fields["B"]):
        raise ValueError("production cubic stage requires zero shift and driver")
    _, vacuum, _ = v55_pirk_adapter.vendor_modules()
    geometry = vacuum.VacuumState(**inputs.geometry_fields, alpha=_frozen(alpha))
    scalars = ScalarFields(*inputs.scalar_fields)
    matter = V55MatterState(
        **{name: ConservedSpecies(*rows) for name, rows in inputs.matter_fields.items()}
    )
    return ProductionState(
        grid=inputs.grid, geometry=geometry, scalars=scalars, matter=matter
    )


def _face(values):
    return sum(
        weight * Fraction(float(value))
        for weight, value in zip(_FACE_WEIGHTS, values[-1:-5:-1])
    )


def solve_production_cubic_wall(inputs):
    """Compute one shipped shape and apply the reviewed actual-face clock."""
    from . import lattice_wall

    stage = _production_stage(inputs, np.ones(N))
    grid = lattice_wall.bind(stage.grid, stage.geometry)
    shape, Q, weights, volume = lattice_wall.wall_lapse_shape(
        grid, stage.geometry, stage.scalars, stage.matter
    )
    if shape.shape != (N,) or not np.isfinite(shape).all() or np.any(shape <= 0):
        raise ValueError("invalid production wall shape")
    if Q.shape != shape.shape or not np.isfinite(Q).all() or np.any(Q < 0):
        raise ValueError("invalid production wall Q")
    if (
        weights.shape != shape.shape
        or not np.isfinite(weights).all()
        or np.any(weights <= 0)
    ):
        raise ValueError("invalid production wall volume weights")
    if not np.isfinite(volume) or volume <= 0 or volume != np.sum(weights):
        raise ValueError("invalid production wall volume")
    face = _face(shape)
    if face <= 0:
        raise ValueError("nonpositive production actual-face shape")
    rate = float(1 / face)
    alpha = _frozen(rate * shape)
    if not np.isfinite(rate) or not np.isfinite(alpha).all() or np.any(alpha <= 0):
        raise ValueError("invalid production actual-face lapse")
    matched_face = _face(alpha)
    bound = Fraction(8, 2**53) * sum(
        abs(weight * Fraction(float(value)))
        for weight, value in zip(_FACE_WEIGHTS, alpha[-1:-5:-1])
    )
    if abs(matched_face - 1) > bound:
        raise ValueError("production actual-face normalization differs")
    return ProductionWall(
        inputs,
        _frozen(shape),
        _frozen(Q),
        _frozen(weights),
        float(volume),
        _frozen(grid.centers),
        _frozen(stage.geometry.X),
        alpha,
        face,
        rate,
        float(matched_face),
    )


def evaluate_production_cubic_rhs(inputs, wall):
    """Evaluate one detached wall stage. The coordinate clock stays actual-face normalized."""
    from . import lattice_wall
    from .matter_system import ConservedSpecies, Species, _metric_arrays, primitives
    from .production_kernel import V55ProductionKernel
    from .v55_matter import metric_slice_from_q

    if type(wall) is not ProductionWall or wall.inputs is not inputs:
        raise ValueError("production RHS requires its own actual-wall result")
    stage = _production_stage(inputs, wall.alpha)
    expected_alpha = stage.geometry.alpha
    expected_alpha_bytes = wall.alpha.tobytes()
    grid = lattice_wall.bind(stage.grid, stage.geometry)
    alpha_r = grid.cell_derivative_fourth(expected_alpha, parity=1)
    alpha_rr = grid.cell_second_derivative_fourth(expected_alpha, parity=1)

    def check_lapse():
        if (
            stage.geometry.alpha is not expected_alpha
            or stage.geometry.alpha.tobytes() != expected_alpha_bytes
            or np.any(stage.geometry.beta)
            or np.any(stage.geometry.B)
        ):
            raise ValueError("production actual-wall stage changed between consumers")

    kernel = V55ProductionKernel()
    check_lapse()
    scalars, matter, metric_derivatives = kernel._wall_rhs(stage)
    check_lapse()
    geometry = kernel._geometry_stage_terms(
        stage.grid, stage.geometry, stage.scalars, stage.matter, None
    )
    check_lapse()
    local_rate = geometry["primary_l2"]["K"] + geometry["primary_l3"]["K"]
    # Independent readback of the last recovered radiation pressure in the
    # archived W2 units. The RHS retains its usual last-centre flux operands.
    metric = lattice_wall._tail(metric_slice_from_q(grid, stage.geometry), 3)
    radiation = stage.matter.radiation
    tail = ConservedSpecies(
        radiation.rest[-3:], radiation.energy_t[-3:], radiation.momentum_r[-3:]
    )
    raw_wall_pressure = primitives(_metric_arrays(metric), tail, Species.RADIATION)[
        -1
    ].pressure
    return {
        "physical_input_sha256": _PRODUCTION_INPUT,
        "scalars": scalars,
        "matter": matter,
        "geometry": geometry,
        "metric_derivatives": metric_derivatives,
        "wall_lapse": wall.actual_face_lapse,
        "actual_face_shape": str(wall.actual_face_shape),
        "wall_shape_operands": wall.shape_readbacks(),
        "alpha": expected_alpha,
        "alpha_r": alpha_r,
        "alpha_rr": alpha_rr,
        "K_rate": wall.target_rate,
        "local_K_rate": local_rate,
        "local_K_rate_minus_target": local_rate - wall.target_rate,
        "W2_last_centre_alpha": float(expected_alpha[-1]),
        "W2_last_centre_X": float(stage.geometry.X[-1]),
        "W2_raw_radiation_pressure_reconstructed_from_last_centre": float(
            raw_wall_pressure
        ),
    }
