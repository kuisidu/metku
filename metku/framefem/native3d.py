"""Native 3D linear analysis (Euler-Bernoulli beams and truss bars, 6 DOF per node).

Used by :class:`metku.framefem.native.NativeSolver` for models whose nodes have
z-coordinates. See :mod:`metku.framefem.interface` for axes and sign conventions.
Nodes that carry only truss bars (or no element) have their rotations removed.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
from numpy.typing import NDArray

from .interface import (
    AnalysisType,
    CoordinateSystem,
    Displacement,
    Dof,
    ElementKind,
    FEMModel,
    FEMResults,
    FEMSolverError,
    LoadDirection,
    LoadResult,
    MemberForces,
    Reaction,
)

_COND_LIMIT = 1e15
_DOF_INDEX = {Dof.UX: 0, Dof.UY: 1, Dof.UZ: 2, Dof.RX: 3, Dof.RY: 4, Dof.RZ: 5}

Vec = NDArray[np.float64]
Mat = NDArray[np.float64]


def _local_axes(d: Vec, orientation: tuple[float, float, float] | None) -> Mat:
    x = d / np.linalg.norm(d)
    if orientation is not None:
        ref = np.asarray(orientation, dtype=float)
    elif abs(x[2]) > 1.0 - 1e-9:
        ref = np.array([1.0, 0.0, 0.0])
    else:
        ref = np.array([0.0, 0.0, 1.0])
    y = np.cross(ref, x)
    y /= np.linalg.norm(y)
    z = np.cross(x, y)
    return np.vstack([x, y, z])


@dataclass(slots=True)
class _Bar:
    id: int
    i: int
    j: int
    kind: ElementKind
    E: float
    G: float
    A: float
    Iy: float
    Iz: float
    J: float
    L: float
    T: Mat
    dofs: NDArray[np.int64]

    def k_local(self) -> Mat:
        L = self.L
        k = np.zeros((12, 12))
        ea = self.E * self.A / L
        k[np.ix_([0, 6], [0, 6])] = ea * np.array([[1.0, -1.0], [-1.0, 1.0]])
        if self.kind is ElementKind.TRUSS:
            return k
        gj = self.G * self.J / L
        k[np.ix_([3, 9], [3, 9])] = gj * np.array([[1.0, -1.0], [-1.0, 1.0]])
        bz = (
            self.E
            * self.Iz
            / L**3
            * np.array(
                [
                    [12, 6 * L, -12, 6 * L],
                    [6 * L, 4 * L**2, -6 * L, 2 * L**2],
                    [-12, -6 * L, 12, -6 * L],
                    [6 * L, 2 * L**2, -6 * L, 4 * L**2],
                ]
            )
        )
        by = (
            self.E
            * self.Iy
            / L**3
            * np.array(
                [
                    [12, -6 * L, -12, -6 * L],
                    [-6 * L, 4 * L**2, 6 * L, 2 * L**2],
                    [-12, 6 * L, 12, 6 * L],
                    [-6 * L, 2 * L**2, 6 * L, 4 * L**2],
                ]
            )
        )
        k[np.ix_([1, 5, 7, 11], [1, 5, 7, 11])] = bz
        k[np.ix_([2, 4, 8, 10], [2, 4, 8, 10])] = by
        return k

    def line_load_vector(
        self, q1: float, q2: float, direction: LoadDirection, coords: CoordinateSystem
    ) -> Vec:
        axis = {LoadDirection.X: 0, LoadDirection.Y: 1, LoadDirection.Z: 2}[direction]
        unit = np.zeros(3)
        unit[axis] = 1.0
        a = unit if coords is CoordinateSystem.LOCAL else self.T[:3, :3] @ unit
        L = self.L
        f = np.zeros(12)
        f[0] = L * (q1 * a[0] / 3 + q2 * a[0] / 6)
        f[6] = L * (q1 * a[0] / 6 + q2 * a[0] / 3)
        qy1, qy2, qz1, qz2 = q1 * a[1], q2 * a[1], q1 * a[2], q2 * a[2]
        f[1] = 7 / 20 * qy1 * L + 3 / 20 * qy2 * L
        f[7] = 3 / 20 * qy1 * L + 7 / 20 * qy2 * L
        f[5] = L**2 * (qy1 / 20 + qy2 / 30)
        f[11] = -(L**2) * (qy1 / 30 + qy2 / 20)
        f[2] = 7 / 20 * qz1 * L + 3 / 20 * qz2 * L
        f[8] = 3 / 20 * qz1 * L + 7 / 20 * qz2 * L
        f[4] = -(L**2) * (qz1 / 20 + qz2 / 30)
        f[10] = L**2 * (qz1 / 30 + qz2 / 20)
        return f


class _System3D:
    def __init__(self, model: FEMModel):
        self.model = model
        self.node_index = {n.id: k for k, n in enumerate(model.nodes)}
        self.ndof = 6 * len(model.nodes)
        mats = {m.id: m for m in model.materials}
        secs = {s.id: s for s in model.sections}
        pos = {n.id: np.array([n.x, n.y, n.z]) for n in model.nodes}
        self.bars: list[_Bar] = []
        has_beam = np.zeros(len(model.nodes), dtype=bool)
        connected = np.zeros(len(model.nodes), dtype=bool)
        for el in model.elements:
            d = pos[el.node_j] - pos[el.node_i]
            length = float(np.linalg.norm(d))
            if length <= 0.0:
                raise FEMSolverError(f"element {el.id} has zero length")
            r = _local_axes(d, el.orientation)
            T = np.zeros((12, 12))
            for b in range(4):
                T[3 * b : 3 * b + 3, 3 * b : 3 * b + 3] = r
            i, j = self.node_index[el.node_i], self.node_index[el.node_j]
            connected[[i, j]] = True
            if el.kind is ElementKind.BEAM:
                has_beam[[i, j]] = True
            mat, sec = mats[el.material], secs[el.section]
            self.bars.append(
                _Bar(
                    el.id,
                    i,
                    j,
                    el.kind,
                    mat.youngs_modulus,
                    mat.youngs_modulus / (2.0 * (1.0 + mat.poisson_ratio)),
                    sec.area,
                    sec.inertia_y or 0.0,
                    sec.inertia,
                    sec.torsion_constant or 0.0,
                    length,
                    T,
                    np.r_[6 * i + np.arange(6), 6 * j + np.arange(6)],
                )
            )
        fixed = np.zeros(self.ndof, dtype=bool)
        for k in range(len(model.nodes)):
            if not connected[k]:
                fixed[6 * k : 6 * k + 6] = True
            elif not has_beam[k]:
                fixed[6 * k + 3 : 6 * k + 6] = True
        self.inactive = fixed.copy()
        self.support_dofs: dict[int, set[int]] = {}
        for sup in model.supports:
            k = self.node_index[sup.node]
            for dof in sup.fixed:
                fixed[6 * k + _DOF_INDEX[dof]] = True
                self.support_dofs.setdefault(sup.node, set()).add(_DOF_INDEX[dof])
        self.free = np.flatnonzero(~fixed)
        self._cases: dict[int, tuple[Vec, dict[int, Vec]]] = {}

    def _case_loads(self, case_id: int) -> tuple[Vec, dict[int, Vec]]:
        if case_id not in self._cases:
            case = next(c for c in self.model.load_cases if c.id == case_id)
            p = np.zeros(self.ndof)
            for nl in case.nodal_loads:
                k = self.node_index[nl.node]
                p[6 * k : 6 * k + 6] += (nl.fx, nl.fy, nl.fz, nl.mx, nl.my, nl.mz)
            bars = {b.id: n for n, b in enumerate(self.bars)}
            fe: dict[int, Vec] = {}
            for ll in case.line_loads:
                n = bars[ll.element]
                f = self.bars[n].line_load_vector(ll.q_start, ll.q_end, ll.direction, ll.coords)
                fe[n] = fe.get(n, np.zeros(12)) + f
            self._cases[case_id] = (p, fe)
        return self._cases[case_id]

    def load(self, load_id: int) -> tuple[Vec, dict[int, Vec]]:
        if load_id in {c.id for c in self.model.load_cases}:
            return self._case_loads(load_id)
        combo = next(c for c in self.model.combinations if c.id == load_id)
        p = np.zeros(self.ndof)
        fe: dict[int, Vec] = {}
        for term in combo.terms:
            pc, fc = self._case_loads(term.load_case)
            p += term.factor * pc
            for n, f in fc.items():
                fe[n] = fe.get(n, np.zeros(12)) + term.factor * f
        return p, fe

    def stiffness(self) -> Mat:
        K = np.zeros((self.ndof, self.ndof))
        for bar in self.bars:
            K[np.ix_(bar.dofs, bar.dofs)] += bar.T.T @ bar.k_local() @ bar.T
        return K

    def solve(self, K: Mat, p: Vec) -> Vec:
        u = np.zeros(self.ndof)
        if self.free.size == 0:
            return u
        kff = K[np.ix_(self.free, self.free)]
        if np.linalg.cond(kff) > _COND_LIMIT:
            raise FEMSolverError(
                "stiffness matrix is singular: the structure is a mechanism "
                "or insufficiently supported"
            )
        u[self.free] = np.linalg.solve(kff, p[self.free])
        return u

    def result(self, load_id: int, K: Mat, p0: Vec, fe: dict[int, Vec]) -> LoadResult:
        p = p0.copy()
        zero = np.zeros(12)
        for n, bar in enumerate(self.bars):
            p[bar.dofs] += bar.T.T @ fe.get(n, zero)
        u = self.solve(K, p)
        disp = {
            n.id: Displacement(
                ux=u[6 * k],
                uy=u[6 * k + 1],
                uz=u[6 * k + 2],
                rx=u[6 * k + 3],
                ry=u[6 * k + 4],
                rz=u[6 * k + 5],
            )
            for k, n in enumerate(self.model.nodes)
        }
        r = K @ u - p
        reactions = {}
        for node_id, dofs in self.support_dofs.items():
            k = self.node_index[node_id]
            c = [
                r[6 * k + d] if d in dofs and not self.inactive[6 * k + d] else 0.0
                for d in range(6)
            ]
            reactions[node_id] = Reaction(fx=c[0], fy=c[1], fz=c[2], mx=c[3], my=c[4], mz=c[5])
        members = {}
        for n, bar in enumerate(self.bars):
            f = bar.k_local() @ (bar.T @ u[bar.dofs]) - fe.get(n, zero)
            members[bar.id] = MemberForces(
                N=(-f[0], f[6]),
                V=(f[1], -f[7]),
                M=(-f[5], f[11]),
                Vz=(f[2], -f[8]),
                T=(-f[3], f[9]),
                My=(-f[4], f[10]),
            )
        return LoadResult(
            load_id=load_id, displacements=disp, reactions=reactions, member_forces=members
        )


def solve_linear_3d(model: FEMModel, load_ids: Sequence[int]) -> FEMResults:
    """First-order linear analysis of a 3D model for the given (valid) load ids."""
    system = _System3D(model)
    K = system.stiffness()
    results = {}
    for load_id in load_ids:
        p0, fe = system.load(load_id)
        results[load_id] = system.result(load_id, K, p0, fe)
    return FEMResults(analysis=AnalysisType.LINEAR, results=results)
