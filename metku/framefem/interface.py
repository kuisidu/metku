"""Backend-neutral FEM interface.

Describes what a structural framework layer (e.g. raami) needs from a FEM
backend, so that FrameFEM can be swapped for another solver (e.g. OpenSees).
This module must not import any backend implementation.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import StrEnum
from typing import Any, Protocol, Self, Sequence, runtime_checkable

import numpy as np
from numpy.typing import NDArray


class _CoercingStrEnum(StrEnum):
    """StrEnum accepting case-insensitive strings (legacy API used e.g. 'ZERO', 'y')."""

    @classmethod
    def coerce(cls, value: Self | str) -> Self:
        if isinstance(value, cls):
            return value
        try:
            return cls(str(value))
        except ValueError:
            valid = ", ".join(repr(m.value) for m in cls)
            raise ValueError(f"{value!r} is not a valid {cls.__name__}; expected one of {valid}") from None

    @classmethod
    def _missing_(cls, value: object) -> Self | None:
        if isinstance(value, str):
            for member in cls:
                if member.value.lower() == value.lower():
                    return member
        return None


class SupportMethod(_CoercingStrEnum):
    """How supported DOFs are treated in the linear system."""
    ZERO = "ZERO"  # zero rows/columns, unit diagonal
    REM = "REM"    # remove rows/columns


class LoadDirection(_CoercingStrEnum):
    X = "x"
    Y = "y"
    Z = "z"


class CoordinateSystem(_CoercingStrEnum):
    GLOBAL = "global"
    LOCAL = "local"


@dataclass(frozen=True, slots=True)
class NodeData:
    x: float
    y: float
    z: float | None = None


@dataclass(frozen=True, slots=True)
class SupportData:
    node: int                 # node index
    dofs: tuple[int, ...]     # supported local DOF indices (0=ux, 1=uy, 2=rz in 2D)
    support_id: int = 1
    value: float = 0.0


@dataclass(frozen=True, slots=True)
class ElementData:
    node_i: int
    node_j: int
    area: float
    inertia_y: float
    youngs_modulus: float
    poisson_ratio: float = 0.3
    density: float = 0.0
    rotational_stiffness: tuple[float, float] | None = None  # semi-rigid end springs
    axial_only: bool = False                                  # truss rod


@dataclass(frozen=True, slots=True)
class NodalLoadData:
    node: int
    direction: tuple[float, ...]  # direction vector over node DOFs
    magnitude: float
    load_id: int = 1


@dataclass(frozen=True, slots=True)
class LineLoadData:
    element: int
    xloc: tuple[float, float]     # start/end, normalised 0..1
    qval: tuple[float, float]
    direction: LoadDirection
    load_id: int = 1
    coords: CoordinateSystem = CoordinateSystem.GLOBAL


@dataclass(frozen=True, slots=True)
class LoadCaseData:
    load_id: int
    support_id: int = 1


@dataclass(slots=True)
class MemberEndForces:
    """Internal forces at the element ends: [start, end]."""
    N: tuple[float, float]
    V: tuple[float, float]
    M: tuple[float, float]


@dataclass(slots=True)
class AnalysisResults:
    """Backend-neutral results for one load case."""
    displacements: dict[int, NDArray[np.float64]] = field(default_factory=dict)  # node index -> DOF vector
    reactions: dict[int, NDArray[np.float64]] = field(default_factory=dict)      # node index -> DOF vector
    member_forces: dict[int, MemberEndForces] = field(default_factory=dict)      # element index -> end forces


@runtime_checkable
class FEMSolver(Protocol):
    """Operations a framework layer requires from a FEM backend.

    Entities are addressed by integer index in insertion order. Backend-specific
    node/element objects may be returned by the ``add_*`` methods but the
    framework must treat them as opaque handles.
    """

    def add_node(self, x: float, y: float, z: float | None = None) -> Any: ...

    def add_element(self, element: Any) -> None: ...

    def add_support(self, sid: int, nid: int, dof: Sequence[int], val: float = 0) -> None: ...

    def add_load(self, load: Any) -> None: ...

    def add_loadcase(self, supp_id: int = 1, load_id: int = 2) -> None: ...

    def nodal_dofs(self) -> None: ...

    def linear_statics(self, lcase: int | Sequence[int] = 0,
                       support_method: SupportMethod | str = SupportMethod.ZERO) -> Any: ...

    def displacements(self, load_id: int) -> dict[int, NDArray[np.float64]]: ...

    def member_end_forces(self, load_id: int) -> dict[int, MemberEndForces]: ...

    def reactions(self, load_id: int) -> dict[int, NDArray[np.float64]]: ...

    def results(self, load_id: int) -> AnalysisResults: ...
