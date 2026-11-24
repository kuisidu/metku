"""Native 3D system (Euler-Bernoulli beams and truss bars, 6 DOF per node).

Counterpart of the 2D ``_System`` in :mod:`metku.framefem.native` with the same
interface, so that linear, second-order and buckling algorithms are shared. See
:mod:`metku.framefem.interface` for axes and sign conventions.

Rotations without stiffness (truss nodes, hinged beam ends, unconnected nodes) are
removed automatically. Beam end springs/releases are handled by static condensation.
The geometric stiffness accounts for the axial force only (bending in both planes and
uniform torsion), i.e. no lateral-torsional coupling from bending moments.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from .interface import (
    CoordinateSystem,
    Displacement,
    Dof,
    ElementKind,
    FEMModel,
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


def _bending(L: float, sign: float) -> Mat:
    """Cubic Hermite bending stiffness pattern (x EI/L^3); sign = -1 for the x-z plane."""
    s = sign
    return np.array(
        [
            [12, 6 * s * L, -12, 6 * s * L],
            [6 * s * L, 4 * L**2, -6 * s * L, 2 * L**2],
            [-12, -6 * s * L, 12, -6 * s * L],
            [6 * s * L, 2 * L**2, -6 * s * L, 4 * L**2],
        ]
    )


def _geometric(L: float, sign: float) -> Mat:
    """Consistent geometric stiffness pattern (x N/(30 L)); sign = -1 for the x-z plane."""
    s = sign
    return np.array(
        [
            [36, 3 * s * L, -36, 3 * s * L],
            [3 * s * L, 4 * L**2, -3 * s * L, -(L**2)],
            [-36, -3 * s * L, 36, -3 * s * L],
            [3 * s * L, -(L**2), -3 * s * L, 4 * L**2],
        ]
    )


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
    springs: list[tuple[int, int, float]] = field(default_factory=list)  # (end, axis, k)

    def _matrix(self, N: float) -> Mat:
        L = self.L
        k = np.zeros((12, 12))
        k[np.ix_([0, 6], [0, 6])] = self.E * self.A / L * np.array([[1.0, -1.0], [-1.0, 1.0]])
        pair = np.array([[1.0, -1.0], [-1.0, 1.0]])
        if self.kind is ElementKind.TRUSS:
            g = N / L * pair
            k[np.ix_([1, 7], [1, 7])] = g
            k[np.ix_([2, 8], [2, 8])] = g
            return k
        k[np.ix_([3, 9], [3, 9])] = (
            self.G * self.J / L + N * (self.Iy + self.Iz) / (self.A * L)
        ) * pair
        z_idx, y_idx = [1, 5, 7, 11], [2, 4, 8, 10]
        k[np.ix_(z_idx, z_idx)] = self.E * self.Iz / L**3 * _bending(L, 1.0) + N / (
            30 * L
        ) * _geometric(L, 1.0)
        k[np.ix_(y_idx, y_idx)] = self.E * self.Iy / L**3 * _bending(L, -1.0) + N / (
            30 * L
        ) * _geometric(L, -1.0)
        return k

    def reduce(self, N: float, f12: Vec) -> tuple[Mat, Vec]:
        """Local 12x12 stiffness (with geometric part for axial force N) and load vector."""
        kb = self._matrix(N)
        if not self.springs:
            return kb, f12
        m = len(self.springs)
        sel = np.zeros((12, 12 + m))
        sel[:, :12] = np.eye(12)
        rows = [6 * end + 3 + axis for end, axis, _ in self.springs]
        for a, row in enumerate(rows):
            sel[row, row] = 0.0
            sel[row, 12 + a] = 1.0
        K = sel.T @ kb @ sel
        for a, (row, (_, _, k)) in enumerate(zip(rows, self.springs)):
            d = np.zeros(12 + m)
            d[row] = 1.0
            d[12 + a] = -1.0
            K += k * np.outer(d, d)
        f = sel.T @ f12
        kaa, kab, kbb = K[:12, :12], K[:12, 12:], K[12:, 12:]
        return (
            kaa - kab @ np.linalg.solve(kbb, kab.T),
            f[:12] - kab @ np.linalg.solve(kbb, f[12:]),
        )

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


class System3D:
    """Assembled 3D model: DOF numbering, bars, loads, assembly and results."""

    def __init__(self, model: FEMModel):
        self.model = model
        self.node_index = {n.id: k for k, n in enumerate(model.nodes)}
        self.ndof = 6 * len(model.nodes)
        mats = {m.id: m for m in model.materials}
        secs = {s.id: s for s in model.sections}
        pos = {n.id: np.array([n.x, n.y, n.z]) for n in model.nodes}
        self.bars: list[_Bar] = []
        has_rot = np.zeros((len(model.nodes), 3), dtype=bool)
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
            springs: list[tuple[int, int, float]] = []
            if el.kind is ElementKind.BEAM:
                for end, node in enumerate((i, j)):
                    for axis, k in enumerate(el.springs()[end]):
                        has_rot[node, axis] |= k is None or k > 0.0
                        if k is not None:
                            springs.append((end, axis, k))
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
                    springs,
                )
            )
        fixed = np.zeros(self.ndof, dtype=bool)
        for k in range(len(model.nodes)):
            if not connected[k]:
                fixed[6 * k : 6 * k + 6] = True
            else:
                fixed[6 * k + 3 : 6 * k + 6] = ~has_rot[k]
        self.inactive = fixed.copy()
        self.support_dofs: dict[int, set[int]] = {}
        for sup in model.supports:
            k = self.node_index[sup.node]
            for dof in sup.fixed:
                fixed[6 * k + _DOF_INDEX[dof]] = True
                self.support_dofs.setdefault(sup.node, set()).add(_DOF_INDEX[dof])
        self.free = np.flatnonzero(~fixed)
        self._cases: dict[int, tuple[Vec, dict[int, Vec]]] = {}

    # ---------------------------------------------------------------- loads
    def _case_loads(self, case_id: int) -> tuple[Vec, dict[int, Vec]]:
        if case_id not in self._cases:
            case = next(c for c in self.model.load_cases if c.id == case_id)
            p = np.zeros(self.ndof)
            for nl in case.nodal_loads:
                k = self.node_index[nl.node]
                p[6 * k : 6 * k + 6] += (nl.fx, nl.fy, nl.fz, nl.mx, nl.my, nl.mz)
            if np.any(p[self.inactive]):
                raise FEMSolverError(
                    "nodal load on a DOF without stiffness (hinged end, truss node rotation "
                    "or unconnected node)"
                )
            bars = {b.id: n for n, b in enumerate(self.bars)}
            fe: dict[int, Vec] = {}
            for ll in case.line_loads:
                n = bars[ll.element]
                f = self.bars[n].line_load_vector(ll.q_start, ll.q_end, ll.direction, ll.coords)
                fe[n] = fe.get(n, np.zeros(12)) + f
            self._cases[case_id] = (p, fe)
        return self._cases[case_id]

    def load(self, load_id: int) -> tuple[Vec, dict[int, Vec]]:
        """Nodal load vector and local equivalent element loads of a case or combination."""
        if load_id in {c.id for c in self.model.load_cases}:
            return self._case_loads(load_id)
        combo = next((c for c in self.model.combinations if c.id == load_id), None)
        if combo is None:
            raise FEMSolverError(f"unknown load id {load_id}")
        p = np.zeros(self.ndof)
        fe: dict[int, Vec] = {}
        for term in combo.terms:
            pc, fc = self._case_loads(term.load_case)
            p += term.factor * pc
            for n, f in fc.items():
                fe[n] = fe.get(n, np.zeros(12)) + term.factor * f
        return p, fe

    # ------------------------------------------------------------- assembly
    def assemble(self, N: Vec, p_nodal: Vec, fe: dict[int, Vec]) -> tuple[Mat, Vec]:
        """Global tangent stiffness for axial forces N and the total load vector."""
        K = np.zeros((self.ndof, self.ndof))
        p = p_nodal.copy()
        zero = np.zeros(12)
        for n, bar in enumerate(self.bars):
            kc, fc = bar.reduce(N[n], fe.get(n, zero))
            K[np.ix_(bar.dofs, bar.dofs)] += bar.T.T @ kc @ bar.T
            p[bar.dofs] += bar.T.T @ fc
        return K, p

    def solve(self, K: Mat, p: Vec) -> Vec:
        u = np.zeros(self.ndof)
        if self.free.size == 0:
            return u
        kff = K[np.ix_(self.free, self.free)]
        if not np.all(np.isfinite(kff)) or np.linalg.cond(kff) > _COND_LIMIT:
            raise FEMSolverError(
                "stiffness matrix is singular: the structure is a mechanism "
                "or insufficiently supported"
            )
        u[self.free] = np.linalg.solve(kff, p[self.free])
        return u

    def check_stable(self, K: Mat) -> None:
        if self.free.size == 0:
            return
        try:
            np.linalg.cholesky(K[np.ix_(self.free, self.free)])
        except np.linalg.LinAlgError:
            raise FEMSolverError(
                "structure is unstable under the given load "
                "(axial load at or above the critical load)"
            ) from None

    def end_forces(self, N: Vec, u: Vec, fe: dict[int, Vec]) -> tuple[Vec, list[Vec]]:
        """Local end force vectors per bar and the axial force (mean of both ends)."""
        zero = np.zeros(12)
        forces, axial = [], np.zeros(len(self.bars))
        for n, bar in enumerate(self.bars):
            kc, fc = bar.reduce(N[n], fe.get(n, zero))
            r = kc @ (bar.T @ u[bar.dofs]) - fc
            forces.append(r)
            axial[n] = 0.5 * (-r[0] + r[6])
        return axial, forces

    # -------------------------------------------------------------- results
    @staticmethod
    def _displacement(u: Vec, k: int) -> Displacement:
        return Displacement(
            ux=u[6 * k],
            uy=u[6 * k + 1],
            uz=u[6 * k + 2],
            rx=u[6 * k + 3],
            ry=u[6 * k + 4],
            rz=u[6 * k + 5],
        )

    def result(self, load_id: int, u: Vec, K: Mat, p: Vec, forces: list[Vec]) -> LoadResult:
        disp = {n.id: self._displacement(u, k) for k, n in enumerate(self.model.nodes)}
        r = K @ u - p
        reactions = {}
        for node_id, dofs in self.support_dofs.items():
            k = self.node_index[node_id]
            c = [
                r[6 * k + d] if d in dofs and not self.inactive[6 * k + d] else 0.0
                for d in range(6)
            ]
            reactions[node_id] = Reaction(fx=c[0], fy=c[1], fz=c[2], mx=c[3], my=c[4], mz=c[5])
        members = {
            bar.id: MemberForces(
                N=(-f[0], f[6]),
                V=(f[1], -f[7]),
                M=(-f[5], f[11]),
                Vz=(f[2], -f[8]),
                T=(-f[3], f[9]),
                My=(-f[4], f[10]),
            )
            for bar, f in zip(self.bars, forces)
        }
        return LoadResult(
            load_id=load_id, displacements=disp, reactions=reactions, member_forces=members
        )

    def mode(self, vec: Vec) -> dict[int, Displacement]:
        """Mode shape scaled to a peak translation of 1 (peak rotation for pure torsion modes)."""
        u = np.zeros(self.ndof)
        u[self.free] = vec
        nodal = u.reshape(-1, 6)
        peak_t = float(np.max(np.abs(nodal[:, :3])))
        peak_r = float(np.max(np.abs(nodal[:, 3:])))
        pivot = nodal[:, :3] if peak_t > 1e-6 * peak_r else nodal[:, 3:]
        idx = np.unravel_index(np.argmax(np.abs(pivot)), pivot.shape)
        scale = pivot[idx]
        u = u / scale if scale != 0.0 else u
        return {n.id: self._displacement(u, k) for k, n in enumerate(self.model.nodes)}
