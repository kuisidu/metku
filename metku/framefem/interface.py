"""Backend-neutral, declarative FEM interface (2D frames and trusses).

A framework layer (e.g. ``raami``) describes a structure as an immutable
:class:`FEMModel` and hands it to any object implementing :class:`FEMSolver`;
the solver returns typed, JSON-serialisable results. No mutation API is part of
the contract, so backends (native, OpenSees, ...) are interchangeable.

Units are SI at this boundary: m, N, Pa, N*m, kg/m^3, rad.

Sign conventions (all backends must follow them):

* Global axes: x to the right, y up, rotation ``rz`` counter-clockwise positive.
* Displacements ``(ux, uy, rz)``; reactions ``(fx, fy, mz)`` are the forces the
  support exerts on the structure (they oppose the applied loads).
* Member end forces are in the member's local axes (x from ``node_i`` to
  ``node_j``): ``N`` tension positive; ``V`` and ``M`` follow the usual beam
  convention (positive shear = upward on the start face / downward on the end
  face; positive moment = sagging). Values are ``(start, end)``.

This module must not import any backend implementation.
"""

from __future__ import annotations

from enum import StrEnum
from typing import Protocol, Self, Sequence, runtime_checkable

from pydantic import BaseModel, ConfigDict, Field, model_validator

from metku._version import __version__


class _CoercingStrEnum(StrEnum):
    """StrEnum that also accepts legacy case-variants, e.g. ``'ZERO'`` or ``'Y'``."""

    @classmethod
    def coerce(cls, value: Self | str) -> Self:
        if isinstance(value, cls):
            return value
        try:
            return cls(str(value))
        except ValueError:
            valid = ", ".join(repr(m.value) for m in cls)
            raise ValueError(
                f"{value!r} is not a valid {cls.__name__}; expected one of {valid}"
            ) from None

    @classmethod
    def _missing_(cls, value: object) -> Self | None:
        if isinstance(value, str):
            for member in cls:
                if member.value.lower() == value.lower():
                    return member
        return None


class SupportMethod(_CoercingStrEnum):
    """How supported DOFs are treated in the linear system (legacy FrameFEM)."""

    ZERO = "ZERO"  # zero rows/columns, unit diagonal
    REM = "REM"  # remove rows/columns


class LoadDirection(_CoercingStrEnum):
    X = "x"
    Y = "y"
    Z = "z"


class CoordinateSystem(_CoercingStrEnum):
    GLOBAL = "global"
    LOCAL = "local"


class Dof(_CoercingStrEnum):
    """Degrees of freedom of a 2D node."""

    UX = "ux"
    UY = "uy"
    RZ = "rz"


class ElementKind(_CoercingStrEnum):
    BEAM = "beam"  # Euler-Bernoulli beam-column
    TRUSS = "truss"  # axial force only


class AnalysisType(_CoercingStrEnum):
    LINEAR = "linear"
    SECOND_ORDER = "second_order"


class FEMSolverError(RuntimeError):
    """Raised by a backend when a model cannot be solved (mechanism, instability, no convergence)."""


class _Frozen(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


# --------------------------------------------------------------------------- model
class Node(_Frozen):
    id: int
    x: float  # [m]
    y: float  # [m]


class Material(_Frozen):
    id: int
    youngs_modulus: float = Field(gt=0)  # [Pa]
    poisson_ratio: float = 0.3
    density: float = 0.0  # [kg/m^3]


class Section(_Frozen):
    id: int
    area: float = Field(gt=0)  # [m^2]
    inertia: float = Field(default=0.0, ge=0)  # second moment of area about the bending axis [m^4]


class Element(_Frozen):
    id: int
    kind: ElementKind
    node_i: int
    node_j: int
    section: int  # Section.id
    material: int  # Material.id
    # Rotational end springs [N*m/rad] for BEAM: None = rigid, 0 = hinge.
    end_rotational_stiffness: tuple[float | None, float | None] | None = None


class Support(_Frozen):
    node: int
    fixed: tuple[Dof, ...] = Field(min_length=1)


class NodalLoad(_Frozen):
    node: int
    fx: float = 0.0  # [N]
    fy: float = 0.0  # [N]
    mz: float = 0.0  # [N*m]


class LineLoad(_Frozen):
    """Linearly varying load over the full element length (values in N/m)."""

    element: int
    q_start: float
    q_end: float
    direction: LoadDirection = LoadDirection.Y
    coords: CoordinateSystem = CoordinateSystem.GLOBAL


class LoadCase(_Frozen):
    id: int
    name: str = ""
    nodal_loads: tuple[NodalLoad, ...] = ()
    line_loads: tuple[LineLoad, ...] = ()


class CombinationTerm(_Frozen):
    load_case: int
    factor: float


class LoadCombination(_Frozen):
    id: int
    name: str = ""
    terms: tuple[CombinationTerm, ...] = Field(min_length=1)


def _check_unique(kind: str, ids: Sequence[int]) -> None:
    if len(set(ids)) != len(ids):
        raise ValueError(f"duplicate {kind} ids")


class FEMModel(_Frozen):
    """Complete, immutable description of a 2D frame/truss analysis model.

    Load cases and combinations share one id namespace: that id is the key of the
    corresponding entry in the results. A combination is analysed as one load
    (superposition for linear analysis; the combined load for second-order and
    buckling analysis).
    """

    nodes: tuple[Node, ...]
    materials: tuple[Material, ...]
    sections: tuple[Section, ...]
    elements: tuple[Element, ...]
    supports: tuple[Support, ...]
    load_cases: tuple[LoadCase, ...] = ()
    combinations: tuple[LoadCombination, ...] = ()
    metku_version: str = __version__

    @model_validator(mode="after")
    def _validate_references(self) -> Self:
        _check_unique("node", [n.id for n in self.nodes])
        _check_unique("material", [m.id for m in self.materials])
        _check_unique("section", [s.id for s in self.sections])
        _check_unique("element", [e.id for e in self.elements])
        _check_unique(
            "load case / combination",
            [*(c.id for c in self.load_cases), *(c.id for c in self.combinations)],
        )
        nodes = {n.id for n in self.nodes}
        sections = {s.id for s in self.sections}
        materials = {m.id for m in self.materials}
        elements = {e.id: e for e in self.elements}
        for e in self.elements:
            if e.node_i not in nodes or e.node_j not in nodes:
                raise ValueError(f"element {e.id} refers to an unknown node")
            if e.node_i == e.node_j:
                raise ValueError(f"element {e.id} has identical end nodes")
            if e.section not in sections or e.material not in materials:
                raise ValueError(f"element {e.id} refers to an unknown section or material")
        for s in self.supports:
            if s.node not in nodes:
                raise ValueError(f"support refers to unknown node {s.node}")
        for case in self.load_cases:
            for nl in case.nodal_loads:
                if nl.node not in nodes:
                    raise ValueError(f"load case {case.id}: unknown node {nl.node}")
            for ll in case.line_loads:
                el = elements.get(ll.element)
                if el is None:
                    raise ValueError(f"load case {case.id}: unknown element {ll.element}")
                if el.kind is not ElementKind.BEAM:
                    raise ValueError(
                        f"load case {case.id}: line load on non-beam element {ll.element}"
                    )
                if ll.direction is LoadDirection.Z:
                    raise ValueError("2D model: line load direction must be 'x' or 'y'")
        case_ids = {c.id for c in self.load_cases}
        for combo in self.combinations:
            for term in combo.terms:
                if term.load_case not in case_ids:
                    raise ValueError(f"combination {combo.id}: unknown load case {term.load_case}")
        return self

    @property
    def load_ids(self) -> tuple[int, ...]:
        """Ids of everything that can be analysed (load cases, then combinations)."""
        return (*(c.id for c in self.load_cases), *(c.id for c in self.combinations))


# ------------------------------------------------------------------------- results
class Displacement(_Frozen):
    ux: float = 0.0  # [m]
    uy: float = 0.0  # [m]
    rz: float = 0.0  # [rad]


class Reaction(_Frozen):
    fx: float = 0.0  # [N]
    fy: float = 0.0  # [N]
    mz: float = 0.0  # [N*m]


class MemberForces(_Frozen):
    """Member end forces, each as (start, end)."""

    N: tuple[float, float]  # [N]
    V: tuple[float, float]  # [N]
    M: tuple[float, float]  # [N*m]


class LoadResult(_Frozen):
    load_id: int
    displacements: dict[int, Displacement]  # node id -> displacement
    reactions: dict[int, Reaction]  # supported node id -> reaction
    member_forces: dict[int, MemberForces]  # element id -> end forces


class FEMResults(_Frozen):
    analysis: AnalysisType
    results: dict[int, LoadResult]  # load case / combination id -> result
    metku_version: str = __version__

    def __getitem__(self, load_id: int) -> LoadResult:
        return self.results[load_id]


class BucklingResult(_Frozen):
    """Linear (eigenvalue) buckling for one load.

    ``critical_factors[k]`` multiplies the load to reach the k-th buckling mode
    (ascending, positive only); ``modes[k]`` is the corresponding mode shape,
    scaled so that its largest displacement component is 1.
    """

    load_id: int
    critical_factors: tuple[float, ...]
    modes: tuple[dict[int, Displacement], ...]
    metku_version: str = __version__


class SecondOrderOptions(_Frozen):
    max_iterations: int = Field(default=50, ge=1)
    tolerance: float = Field(default=1e-9, gt=0)  # relative change of displacement vector


# -------------------------------------------------------------------------- solver
@runtime_checkable
class FEMSolver(Protocol):
    """What a framework layer requires from a FEM backend.

    Backends must be stateless with respect to the model: each call receives the
    complete :class:`FEMModel`. ``load_ids=None`` analyses every load case and
    combination of the model. Backends raise :class:`FEMSolverError` for models
    they cannot solve.
    """

    def solve_linear(self, model: FEMModel, load_ids: Sequence[int] | None = None) -> FEMResults:
        """First-order linear elastic analysis."""
        ...

    def solve_second_order(
        self,
        model: FEMModel,
        load_ids: Sequence[int] | None = None,
        options: SecondOrderOptions | None = None,
    ) -> FEMResults:
        """Second-order (P-delta) elastic analysis."""
        ...

    def buckling(self, model: FEMModel, load_id: int, n_modes: int = 4) -> BucklingResult:
        """Linear elastic buckling of the structure under the given load."""
        ...
