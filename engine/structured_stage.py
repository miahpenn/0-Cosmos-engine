"""Engine-owned dispatch for the frozen structured cubic, not an evolution API."""

from __future__ import annotations

from dataclasses import dataclass
from importlib import import_module
from os import PathLike
from pathlib import Path


CUBIC_PRESET = "structured-cubic-r2"
DEFAULT_BACKEND = "native"
_BACKENDS = ("native", "production")
_NATIVE_CLOCK_ATOL = 2e-14
_NATIVE_DERIVATIVE_FLUX_ATOL = 4e-11


@dataclass(frozen=True, slots=True)
class StructuredStageSpec:
    """Only the exact serialized initial cubic preset is admitted here."""

    preset: str = CUBIC_PRESET
    backend: str = DEFAULT_BACKEND
    stage: str = "initial"
    resolution: int = 8
    radius: float = 1.0
    outer_edge: str = "lattice_wall"
    wall_clock: str = "i"
    zero_shift: bool = True
    electromagnetic: bool = False

    def __post_init__(self):
        choices = {
            "preset": (str, (CUBIC_PRESET,)),
            "backend": (str, _BACKENDS),
            "stage": (str, ("initial",)),
            "resolution": (int, (8,)),
            "radius": (float, (1.0,)),
            "outer_edge": (str, ("lattice_wall",)),
            "wall_clock": (str, ("i",)),
            "zero_shift": (bool, (True,)),
            "electromagnetic": (bool, (False,)),
        }
        for name, (kind, allowed) in choices.items():
            value = getattr(self, name)
            if type(value) is not kind or value not in allowed:
                raise ValueError(f"unsupported structured cubic {name}: {value!r}")


@dataclass(frozen=True, slots=True)
class PreparedStructuredStage:
    """A backend and its actual-wall record, tied to one typed physical input."""

    spec: StructuredStageSpec
    _inputs: object
    _wall: object

    @property
    def wall(self):
        """The unmodified backend record, also used for readback."""
        return self._wall


def _routes(spec):
    cubic = import_module(".structured_cubic_wall", __package__)
    if spec.backend == "native":
        return (
            cubic.NativeInput,
            cubic.NativeWall,
            cubic.load_native_cubic,
            cubic.solve_native_cubic_wall,
            cubic.evaluate_native_cubic_rhs,
            {
                "clock_atol": _NATIVE_CLOCK_ATOL,
                "derivative_flux_atol": _NATIVE_DERIVATIVE_FLUX_ATOL,
            },
        )
    if spec.backend == "production":
        return (
            cubic.ProductionInput,
            cubic.ProductionWall,
            cubic.load_production_cubic,
            cubic.solve_production_cubic_wall,
            cubic.evaluate_production_cubic_rhs,
            {},
        )
    raise ValueError("unknown structured cubic backend")


def _check_pair(inputs, wall, input_kind, wall_kind):
    if type(inputs) is not input_kind or type(wall) is not wall_kind:
        raise TypeError("structured stage backend and prepared record differ")
    if wall.inputs is not inputs:
        raise ValueError("structured wall record belongs to another physical input")


def prepare_structured_stage(
    serialized_input: str | PathLike[str],
    *,
    spec: StructuredStageSpec = StructuredStageSpec(),
) -> PreparedStructuredStage:
    """Load the exact preset bytes and prepare one wall record; never call RHS."""
    if type(spec) is not StructuredStageSpec:
        raise TypeError("expected StructuredStageSpec")
    if not isinstance(serialized_input, (str, PathLike)):
        raise TypeError("structured stage requires a path to its serialized input")
    path = Path(serialized_input)
    input_kind, wall_kind, load, prepare, _, limits = _routes(spec)
    # The pinned loader checks the arm-specific input digest before hydration.
    inputs = load(path)
    if type(inputs) is not input_kind:
        raise TypeError("structured loader returned the wrong backend input")
    wall = prepare(inputs, **limits)
    _check_pair(inputs, wall, input_kind, wall_kind)
    return PreparedStructuredStage(spec, inputs, wall)


def evaluate_structured_stage_rhs(stage: PreparedStructuredStage):
    """Use the prepared wall record directly, with no refresh or fallback."""
    if type(stage) is not PreparedStructuredStage:
        raise TypeError("structured RHS requires a prepared stage")
    if type(stage.spec) is not StructuredStageSpec:
        raise TypeError("prepared stage requires the structured preset spec")
    input_kind, wall_kind, _, _, evaluate, _ = _routes(stage.spec)
    _check_pair(stage._inputs, stage._wall, input_kind, wall_kind)
    return evaluate(stage._inputs, stage._wall)
