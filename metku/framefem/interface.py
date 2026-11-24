"""Backend-neutral, declarative FEM interface (2D and 3D frames and trusses).

A framework layer (e.g. ``raami``) describes a structure as an immutable
:class:`FEMModel` and hands it to any object implementing :class:`FEMSolver`;
the solver returns typed, JSON-serialisable results. No mutation API is part of
the contract, so backends (native, OpenSees, ...) are interchangeable.

A model is 3D iff its nodes have a z-coordinate; the 2D case is the subset of
the 3D case restricted to the x-y plane (only ux, uy, rz; local y bending).

Units are SI at this boundary: m, N, Pa, N*m, kg/m^3, rad.

Sign conventions (all backends must follow them):

* Global axes right-handed (2D: x to the right, y up); rotations follow the
  right-hand rule (2D: ``rz`` counter-clockwise positive).
* Reactions are the forces/moments the support exerts on the structure (they
  oppose the applied loads).
* Local member axes: x from ``node_i`` to ``node_j``. In 3D, y = z_ref x x
  (normalised) and z = x x y, where z_ref is ``Element.orientation`` or the
  default (global Z, global X for vertical members).
* Member end forces ``(start, end)`` follow from the local end-force vector R of
  the element: ``N``, ``T``, ``M`` (=Mz) and ``My`` are ``(-R_start, +R_end)``;
  ``V`` (=Vy) and ``Vz`` are ``(+R_start, -R_end)``. In 2D this gives N tension
  positive, positive shear = upward on the start face / downward on the end
  face, and positive moment = sagging.

Analysis support: linear, second-order (P-delta) and buckling analysis in 2D and
3D. The geometric stiffness accounts for the axial force only (no lateral-torsional
coupling from bending moments).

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
    """Node degrees of freedom. 2D models use only UX, UY, RZ."""

    UX = "ux"
    UY = "uy"
    UZ = "uz"
    RX = "rx"
    RY = "ry"
    RZ = "rz"

    @property
    def is_2d(self) -> bool:
        return self in (Dof.UX, Dof.UY, Dof.RZ)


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
    """A node. A model is 3D iff its nodes carry a z-coordinate (then all of them must)."""

    id: int
    x: float  # [m]
    y: float  # [m]
    z: float | None = None  # [m]


class Material(_Frozen):
    id: int
    youngs_modulus: float = Field(gt=0)  # [Pa]
    poisson_ratio: float = 0.3
    density: float = 0.0  # [kg/m^3]


class Section(_Frozen):
    """Beam cross-section properties.

    ``inertia`` is the second moment of area for bending in the member's local
    x-y plane (I_z in 3D notation; the only bending in 2D). 3D beams also need
    ``inertia_y`` (bending in the local x-z plane) and ``torsion_constant``.
    """

    id: int
    area: float = Field(gt=0)  # [m^2]
    inertia: float = Field(default=0.0, ge=0)  # I_z [m^4]
    inertia_y: float | None = Field(default=None, gt=0)  # I_y [m^4], 3D beams
    torsion_constant: float | None = Field(default=None, gt=0)  # J [m^4], 3D beams


class EndSprings(_Frozen):
    """Rotational springs [N*m/rad] at one beam end about the local x, y, z axes.

    ``None`` = rigid (rotation follows the node), ``0`` = hinge (released).
    """

    rx: float | None = Field(default=None, ge=0)
    ry: float | None = Field(default=None, ge=0)
    rz: float | None = Field(default=None, ge=0)


class Element(_Frozen):
    id: int
    kind: ElementKind
    node_i: int
    node_j: int
    section: int  # Section.id
    material: int  # Material.id
    # Beam-end rotational springs/releases. ``end_rotational_stiffness`` = (start, end)
    # springs about local z (the in-plane rotation in 2D); ``end_springs`` = per-end
    # (rx, ry, rz) springs, valid in 3D (in 2D only rz). Set at most one of them.
    end_rotational_stiffness: tuple[float | None, float | None] | None = None
    end_springs: tuple[EndSprings, EndSprings] | None = None
    # 3D beams: vector in the local x-z plane pointing towards local +z. Default: global Z
    # (global X for vertical members), so a horizontal member in the x-y plane has local
    # axes (x along the member, y = global y, z = global Z), the 2D convention.
    orientation: tuple[float, float, float] | None = None

    def springs(self) -> tuple[tuple[float | None, ...], tuple[float | None, ...]]:
        """Per-end (rx, ry, rz) springs with None = rigid, whichever form was used."""
        if self.end_springs is not None:
            a, b = self.end_springs
            return (a.rx, a.ry, a.rz), (b.rx, b.ry, b.rz)
        if self.end_rotational_stiffness is not None:
            kz_i, kz_j = self.end_rotational_stiffness
            return (None, None, kz_i), (None, None, kz_j)
        return (None, None, None), (None, None, None)


class Support(_Frozen):
    node: int
    fixed: tuple[Dof, ...] = Field(min_length=1)


class NodalLoad(_Frozen):
    node: int
    fx: float = 0.0  # [N]
    fy: float = 0.0  # [N]
    fz: float = 0.0  # [N], 3D only
    mx: float = 0.0  # [N*m], 3D only
    my: float = 0.0  # [N*m], 3D only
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
    """Complete, immutable description of a 2D or 3D frame/truss analysis model.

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
        has_z = [n.z is not None for n in self.nodes]
        if any(has_z) and not all(has_z):
            raise ValueError("either all nodes or no node may have a z-coordinate")
        three_d = bool(has_z) and all(has_z)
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
            if e.end_rotational_stiffness is not None and e.end_springs is not None:
                raise ValueError(
                    f"element {e.id}: set only one of end_rotational_stiffness and end_springs"
                )
            if (e.end_rotational_stiffness is not None or e.end_springs is not None) and (
                e.kind is not ElementKind.BEAM
            ):
                raise ValueError(f"element {e.id}: end springs are only valid for beams")
            if not three_d and any(s is not None for end in e.springs() for s in end[:2]):
                raise ValueError(f"element {e.id}: 2D model allows only rz end springs")
            if e.end_rotational_stiffness is not None and any(
                k is not None and k < 0 for k in e.end_rotational_stiffness
            ):
                raise ValueError(f"element {e.id}: negative end spring stiffness")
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
                if ll.direction is LoadDirection.Z and not three_d:
                    raise ValueError("2D model: line load direction must be 'x' or 'y'")
        if not three_d:
            for s in self.supports:
                if not all(d.is_2d for d in s.fixed):
                    raise ValueError("2D model: supports may fix only ux, uy and rz")
            for case in self.load_cases:
                for nl in case.nodal_loads:
                    if nl.fz or nl.mx or nl.my:
                        raise ValueError("2D model: nodal loads may only have fx, fy and mz")
        else:
            sec_by_id = {s.id: s for s in self.sections}
            coord = {n.id: (n.x, n.y, n.z or 0.0) for n in self.nodes}
            for e in self.elements:
                if e.kind is not ElementKind.BEAM:
                    continue
                sec = sec_by_id[e.section]
                if sec.inertia <= 0 or sec.inertia_y is None or sec.torsion_constant is None:
                    raise ValueError(
                        f"3D beam element {e.id}: section {sec.id} needs inertia, inertia_y "
                        "and torsion_constant"
                    )
                if e.orientation is not None:
                    a, b = coord[e.node_i], coord[e.node_j]
                    axis = tuple(q - p for p, q in zip(a, b, strict=True))
                    o = e.orientation
                    cross = (
                        axis[1] * o[2] - axis[2] * o[1],
                        axis[2] * o[0] - axis[0] * o[2],
                        axis[0] * o[1] - axis[1] * o[0],
                    )
                    if sum(c * c for c in cross) <= 1e-18 * sum(q * q for q in axis) * sum(
                        q * q for q in o
                    ):
                        raise ValueError(
                            f"element {e.id}: orientation is zero or parallel to the member axis"
                        )
        case_ids = {c.id for c in self.load_cases}
        for combo in self.combinations:
            for term in combo.terms:
                if term.load_case not in case_ids:
                    raise ValueError(f"combination {combo.id}: unknown load case {term.load_case}")
        return self

    @property
    def dimension(self) -> int:
        """3 if the nodes have z-coordinates, otherwise 2."""
        return 3 if self.nodes and self.nodes[0].z is not None else 2

    @property
    def load_ids(self) -> tuple[int, ...]:
        """Ids of everything that can be analysed (load cases, then combinations)."""
        return (*(c.id for c in self.load_cases), *(c.id for c in self.combinations))


# ------------------------------------------------------------------------- results
class Displacement(_Frozen):
    ux: float = 0.0  # [m]
    uy: float = 0.0  # [m]
    uz: float = 0.0  # [m], 3D only
    rx: float = 0.0  # [rad], 3D only
    ry: float = 0.0  # [rad], 3D only
    rz: float = 0.0  # [rad]


class Reaction(_Frozen):
    fx: float = 0.0  # [N]
    fy: float = 0.0  # [N]
    fz: float = 0.0  # [N], 3D only
    mx: float = 0.0  # [N*m], 3D only
    my: float = 0.0  # [N*m], 3D only
    mz: float = 0.0  # [N*m]


class MemberForces(_Frozen):
    """Member end forces, each as (start, end).

    2D quantities are those of the local x-y plane: ``V`` is the shear along local y
    (V_y) and ``M`` the moment about local z (M_z). 3D adds ``Vz``, ``T`` (torsion)
    and ``My``; they are ``None`` in 2D.
    """

    N: tuple[float, float]  # [N]
    V: tuple[float, float]  # [N]
    M: tuple[float, float]  # [N*m]
    Vz: tuple[float, float] | None = None  # [N]
    T: tuple[float, float] | None = None  # [N*m]
    My: tuple[float, float] | None = None  # [N*m]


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
