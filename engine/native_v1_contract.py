"""Engine-owned V1 homogeneous research state contract; no evolution entry point.

This is a formulation-specific contract, not a ProductionKernel implementation.
The frozen native_v1 package supplies spatial mathematics. State construction
checks representation only; it does not establish physical admissibility.
"""
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np

SCHEMA = "native-v1-homogeneous-state/v1"
GEOMETRY_ORDER = ("p", "k", "ell", "J", "RV", "L0", "K", "kh", "eh", "incoming", "w")
SPECIES = ("dark_matter", "baryons", "radiation")
SCALAR_ORDER = ("S", "P_S", "D", "P_D", "phi", "P_phi")
TICK_DT = 0.000125
FINAL_TICK = 8


def _integer(value, label):
    if type(value) is not int:
        raise ValueError(f"{label}: Python integer required")


def _bytes(value, shape, label):
    a = np.asarray(value)
    if a.shape != shape or a.dtype != np.dtype("float64") or not np.all(np.isfinite(a)):
        raise ValueError(f"{label}: finite float64 with shape {shape} required")
    return a.tobytes(order="C")


def _view(data, shape):
    # Each access owns fresh ndarray metadata, even on its base array.
    return np.frombuffer(data, dtype=np.float64).reshape(shape)


@dataclass(frozen=True, slots=True, init=False)
class V1RunSpec:
    resolution: int
    stride: int

    def __init__(self, resolution, stride):
        if hasattr(self, "resolution") or hasattr(self, "stride"):
            raise ValueError("run spec is already initialized")
        _integer(resolution, "resolution")
        _integer(stride, "stride")
        if resolution not in (8, 16) or stride not in (1, 2):
            raise ValueError("outside frozen homogeneous research scope")
        object.__setattr__(self, "resolution", resolution)
        object.__setattr__(self, "stride", stride)

    @property
    def radius(self):
        return 1.0

    @property
    def dt(self):
        return self.stride * TICK_DT

    @property
    def geometry_shapes(self):
        n = self.resolution
        return {k: ((3*n+4,) if k in ("p", "k", "ell") else
                    (3*n+5,) if k in ("J", "RV") else
                    (n,) if k == "incoming" else ()) for k in GEOMETRY_ORDER}

    @property
    def gauge_shape(self):
        return (2*self.resolution+4,)


@dataclass(frozen=True, slots=True, eq=False, init=False)
class V1AcceptedState:
    _resolution: int
    _stride: int
    tick: int
    _geometry: tuple = field(repr=False)
    _matter: tuple = field(repr=False)
    _scalars: tuple = field(repr=False)
    _packed_gauge: bytes = field(repr=False)

    def __init__(self, spec, tick, geometry, matter, scalars, packed_gauge):
        if hasattr(self, "_resolution"):
            raise ValueError("accepted state is already initialized")
        if type(spec) is not V1RunSpec:
            raise ValueError("explicit V1RunSpec required")
        # Snapshot and validate primitive scope before interpreting any arrays.
        spec = V1RunSpec(spec.resolution, spec.stride)
        _integer(tick, "accepted tick")
        if not 0 <= tick <= FINAL_TICK or tick % spec.stride:
            raise ValueError("tick is not an accepted endpoint of the frozen schedule")
        if tuple(geometry) != GEOMETRY_ORDER or tuple(matter) != SPECIES:
            raise ValueError("frozen geometry/species layout or ordering mismatch")
        n = spec.resolution
        geo = tuple(_bytes(geometry[k], shape, k) for k, shape in spec.geometry_shapes.items())
        raw = []
        for k in SPECIES:
            if len(matter[k]) != 3:
                raise ValueError(f"{k}: three raw moments required")
            raw.append(tuple(_bytes(v, (n,), f"{k}[{j}]") for j, v in enumerate(matter[k])))
        if len(scalars) != 6:
            raise ValueError("six scalar coefficient arrays required")
        sc = tuple(_bytes(v, (n,), k) for k, v in zip(SCALAR_ORDER, scalars))
        gauge = _bytes(packed_gauge, spec.gauge_shape, "packed gauge")
        if _view(gauge, spec.gauge_shape)[-1] != 1.0:
            raise ValueError("augmented gauge must end in one")
        object.__setattr__(self, "_resolution", spec.resolution)
        object.__setattr__(self, "_stride", spec.stride)
        object.__setattr__(self, "tick", tick)
        object.__setattr__(self, "_geometry", geo)
        object.__setattr__(self, "_matter", tuple(raw))
        object.__setattr__(self, "_scalars", sc)
        object.__setattr__(self, "_packed_gauge", gauge)

    @property
    def spec(self):
        """Detached value object; the accepted state owns primitive scope."""
        return V1RunSpec(self._resolution, self._stride)

    @property
    def geometry(self):
        return MappingProxyType({k: _view(data, shape) for (k, shape), data in
                                 zip(self.spec.geometry_shapes.items(), self._geometry)})

    @property
    def matter(self):
        return MappingProxyType({k: tuple(_view(v, (self.spec.resolution,)) for v in vs)
                                 for k, vs in zip(SPECIES, self._matter)})

    @property
    def scalars(self):
        return tuple(_view(v, (self.spec.resolution,)) for v in self._scalars)

    @property
    def packed_gauge(self):
        return _view(self._packed_gauge, self.spec.gauge_shape)

    @property
    def t(self):
        return self.tick * TICK_DT

    def kernel_input(self):
        """Detached, ordered physical input and incoming gauge; never alias accepted state."""
        geometry = {k: (float(v) if v.ndim == 0 else v.copy()) for k, v in self.geometry.items()}
        matter = {k: tuple(v.copy() for v in vs) for k, vs in self.matter.items()}
        scalars = [v.copy() for v in self.scalars]
        return (geometry, matter, scalars), self.packed_gauge.copy()
