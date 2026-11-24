"""Native solver backend: dense 2D frame/truss analysis behind :class:`FEMSolver`.

Independent of the legacy ``FrameFEM`` classes; it only consumes a declarative
:class:`~metku.framefem.interface.FEMModel`. Euler-Bernoulli beam-columns with
optional rotational end springs (static condensation), pin-jointed truss bars,
first-order, second-order (P-delta with the consistent geometric stiffness
matrix, fixed-point iteration on the axial forces) and linear buckling.

Nodes that carry no beam element have their rotation DOF removed automatically
(truss nodes); nodes without any element are fully inactive.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Sequence

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh

from .native3d import solve_linear_3d
from .interface import (
    AnalysisType,
    BucklingResult,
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
    SecondOrderOptions,
)

_COND_LIMIT = 1e15
_DOF_INDEX = {Dof.UX: 0, Dof.UY: 1, Dof.RZ: 2}

Vec = NDArray[np.float64]
Mat = NDArray[np.float64]


@dataclass(slots=True)
class _Bar:
    id: int
    i: int
    j: int
    kind: ElementKind
    E: float
    A: float
    I: float  # noqa: E741
    L: float
    T: Mat
    dofs: NDArray[np.int64]
    springs: list[tuple[int, float]] = field(default_factory=list)  # (end 0/1, stiffness)

    def _beam_matrix(self, N: float) -> Mat:
        L, EI = self.L, self.E * self.I
        k = np.zeros((6, 6))
        ea = self.E * self.A / L
        k[np.ix_([0, 3], [0, 3])] = ea * np.array([[1.0, -1.0], [-1.0, 1.0]])
        if self.kind is ElementKind.BEAM:
            b = (
                EI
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
            g = (
                N
                / (30 * L)
                * np.array(
                    [
                        [36, 3 * L, -36, 3 * L],
                        [3 * L, 4 * L**2, -3 * L, -(L**2)],
                        [-36, -3 * L, 36, -3 * L],
                        [3 * L, -(L**2), -3 * L, 4 * L**2],
                    ]
                )
            )
            k[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = b + g
        else:
            gt = N / L
            k[np.ix_([1, 4], [1, 4])] = gt * np.array([[1.0, -1.0], [-1.0, 1.0]])
        return k

    def reduce(self, N: float, f6: Vec) -> tuple[Mat, Vec]:
        """Local stiffness (incl. geometric part for axial force N) and load vector at the 6 end DOFs."""
        kb = self._beam_matrix(N)
        if not self.springs:
            return kb, f6
        m = len(self.springs)
        sel = np.zeros((6, 6 + m))
        sel[:, :6] = np.eye(6)
        for a, (end, _) in enumerate(self.springs):
            sel[3 * end + 2, 3 * end + 2] = 0.0
            sel[3 * end + 2, 6 + a] = 1.0
        K = sel.T @ kb @ sel
        for a, (end, k) in enumerate(self.springs):
            d = np.zeros(6 + m)
            d[3 * end + 2] = 1.0
            d[6 + a] = -1.0
            K += k * np.outer(d, d)
        f = sel.T @ f6
        kaa, kab, kbb = K[:6, :6], K[:6, 6:], K[6:, 6:]
        kbb_inv_kba = np.linalg.solve(kbb, kab.T)
        return kaa - kab @ kbb_inv_kba, f[:6] - kab @ np.linalg.solve(kbb, f[6:])

    def line_load_vector(
        self, q1: float, q2: float, direction: LoadDirection, coords: CoordinateSystem
    ) -> Vec:
        """Equivalent local nodal loads of a linearly varying line load over the full length."""
        if coords is CoordinateSystem.LOCAL:
            ax, ay = (1.0, 0.0) if direction is LoadDirection.X else (0.0, 1.0)
        else:
            gx, gy = (1.0, 0.0) if direction is LoadDirection.X else (0.0, 1.0)
            c, s = self.T[0, 0], self.T[0, 1]
            ax, ay = c * gx + s * gy, -s * gx + c * gy
        L = self.L
        f = np.zeros(6)
        qy1, qy2, qx1, qx2 = q1 * ay, q2 * ay, q1 * ax, q2 * ax
        f[0] = L * (qx1 / 3 + qx2 / 6)
        f[3] = L * (qx1 / 6 + qx2 / 3)
        f[1] = 7 / 20 * qy1 * L + 3 / 20 * qy2 * L
        f[4] = 3 / 20 * qy1 * L + 7 / 20 * qy2 * L
        f[2] = L**2 * (qy1 / 20 + qy2 / 30)
        f[5] = -(L**2) * (qy1 / 30 + qy2 / 20)
        return f


class _System:
    """Assembled description of a model: DOF numbering, bars, load vectors."""

    def __init__(self, model: FEMModel):
        self.model = model
        self.node_index = {n.id: k for k, n in enumerate(model.nodes)}
        self.ndof = 3 * len(model.nodes)
        mats = {m.id: m for m in model.materials}
        secs = {s.id: s for s in model.sections}
        coords = {n.id: (n.x, n.y) for n in model.nodes}
        self.bars: list[_Bar] = []
        has_beam = np.zeros(len(model.nodes), dtype=bool)
        connected = np.zeros(len(model.nodes), dtype=bool)
        for el in model.elements:
            (x1, y1), (x2, y2) = coords[el.node_i], coords[el.node_j]
            length = math.hypot(x2 - x1, y2 - y1)
            if length <= 0.0:
                raise FEMSolverError(f"element {el.id} has zero length")
            c, s = (x2 - x1) / length, (y2 - y1) / length
            r = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
            T = np.zeros((6, 6))
            T[:3, :3] = T[3:, 3:] = r
            i, j = self.node_index[el.node_i], self.node_index[el.node_j]
            connected[[i, j]] = True
            springs: list[tuple[int, float]] = []
            if el.kind is ElementKind.BEAM:
                for end, node in enumerate((i, j)):
                    spring = (
                        el.end_rotational_stiffness[end] if el.end_rotational_stiffness else None
                    )
                    has_beam[node] |= spring is None or spring > 0.0
                if el.end_rotational_stiffness is not None:
                    springs = [
                        (end, k)
                        for end, k in enumerate(el.end_rotational_stiffness)
                        if k is not None
                    ]
                if secs[el.section].inertia <= 0.0:
                    raise FEMSolverError(f"beam element {el.id} needs a positive section inertia")
            mat, sec = mats[el.material], secs[el.section]
            self.bars.append(
                _Bar(
                    el.id,
                    i,
                    j,
                    el.kind,
                    mat.youngs_modulus,
                    sec.area,
                    sec.inertia,
                    length,
                    T,
                    np.r_[3 * i + np.arange(3), 3 * j + np.arange(3)],
                    springs,
                )
            )
        fixed = np.zeros(self.ndof, dtype=bool)
        for k in range(len(model.nodes)):
            if not connected[k]:
                fixed[3 * k : 3 * k + 3] = True
            elif not has_beam[k]:
                fixed[3 * k + 2] = True
        self.inactive = fixed.copy()
        self.support_dofs: dict[int, set[int]] = {}
        for sup in model.supports:
            k = self.node_index[sup.node]
            for dof in sup.fixed:
                fixed[3 * k + _DOF_INDEX[dof]] = True
                self.support_dofs.setdefault(sup.node, set()).add(_DOF_INDEX[dof])
        self.fixed = fixed
        self.free = np.flatnonzero(~fixed)
        self._cases: dict[int, tuple[Vec, dict[int, Vec]]] = {}

    # ---------------------------------------------------------------- loads
    def _case_loads(self, case_id: int) -> tuple[Vec, dict[int, Vec]]:
        if case_id not in self._cases:
            case = next(c for c in self.model.load_cases if c.id == case_id)
            p = np.zeros(self.ndof)
            for nl in case.nodal_loads:
                k = self.node_index[nl.node]
                p[3 * k : 3 * k + 3] += (nl.fx, nl.fy, nl.mz)
            fe: dict[int, Vec] = {}
            bars = {b.id: n for n, b in enumerate(self.bars)}
            for ll in case.line_loads:
                n = bars[ll.element]
                f = self.bars[n].line_load_vector(ll.q_start, ll.q_end, ll.direction, ll.coords)
                fe[n] = fe.get(n, np.zeros(6)) + f
            self._cases[case_id] = (p, fe)
        return self._cases[case_id]

    def load(self, load_id: int) -> tuple[Vec, dict[int, Vec]]:
        """Nodal load vector and local equivalent element loads of a case or combination."""
        case_ids = {c.id for c in self.model.load_cases}
        if load_id in case_ids:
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
                fe[n] = fe.get(n, np.zeros(6)) + term.factor * f
        return p, fe

    # ------------------------------------------------------------- assembly
    def assemble(self, N: Vec, p_nodal: Vec, fe: dict[int, Vec]) -> tuple[Mat, Vec]:
        """Global tangent stiffness for axial forces N and the total load vector."""
        K = np.zeros((self.ndof, self.ndof))
        p = p_nodal.copy()
        zero = np.zeros(6)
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
        zero = np.zeros(6)
        forces, axial = [], np.zeros(len(self.bars))
        for n, bar in enumerate(self.bars):
            kc, fc = bar.reduce(N[n], fe.get(n, zero))
            r = kc @ (bar.T @ u[bar.dofs]) - fc
            forces.append(r)
            axial[n] = 0.5 * (-r[0] + r[3])
        return axial, forces

    # -------------------------------------------------------------- results
    def result(self, load_id: int, u: Vec, K: Mat, p: Vec, forces: list[Vec]) -> LoadResult:
        disp = {
            n.id: Displacement(ux=u[3 * k], uy=u[3 * k + 1], rz=u[3 * k + 2])
            for k, n in enumerate(self.model.nodes)
        }
        r = K @ u - p
        reactions = {}
        for node_id, dofs in self.support_dofs.items():
            k = self.node_index[node_id]
            comp = [
                r[3 * k + d] if d in dofs and not self.inactive[3 * k + d] else 0.0
                for d in range(3)
            ]
            reactions[node_id] = Reaction(fx=comp[0], fy=comp[1], mz=comp[2])
        members = {
            bar.id: MemberForces(N=(-f[0], f[3]), V=(f[1], -f[4]), M=(-f[2], f[5]))
            for bar, f in zip(self.bars, forces)
        }
        return LoadResult(
            load_id=load_id, displacements=disp, reactions=reactions, member_forces=members
        )

    def mode(self, vec: Vec) -> dict[int, Displacement]:
        u = np.zeros(self.ndof)
        u[self.free] = vec
        trans = np.abs(u.reshape(-1, 3)[:, :2])
        peak_idx = np.unravel_index(np.argmax(trans), trans.shape)
        scale = u.reshape(-1, 3)[peak_idx]
        u = u / scale if scale != 0.0 else u
        return {
            n.id: Displacement(ux=u[3 * k], uy=u[3 * k + 1], rz=u[3 * k + 2])
            for k, n in enumerate(self.model.nodes)
        }


def _require_2d(model: FEMModel, what: str) -> None:
    if model.dimension != 2:
        raise FEMSolverError(f"{what} is not yet available for 3D models in the native solver")


def _resolve(model: FEMModel, load_ids: Sequence[int] | None) -> list[int]:
    ids = list(model.load_ids if load_ids is None else load_ids)
    unknown = [i for i in ids if i not in model.load_ids]
    if unknown:
        raise FEMSolverError(f"unknown load ids: {unknown}")
    return ids


class NativeSolver:
    """Default backend implementing :class:`~metku.framefem.interface.FEMSolver`."""

    def solve_linear(self, model: FEMModel, load_ids: Sequence[int] | None = None) -> FEMResults:
        ids = _resolve(model, load_ids)
        if model.dimension == 3:
            return solve_linear_3d(model, ids)
        system = _System(model)
        zeros = np.zeros(len(system.bars))
        results = {}
        for load_id in ids:
            p0, fe = system.load(load_id)
            K, p = system.assemble(zeros, p0, fe)
            u = system.solve(K, p)
            _, forces = system.end_forces(zeros, u, fe)
            results[load_id] = system.result(load_id, u, K, p, forces)
        return FEMResults(analysis=AnalysisType.LINEAR, results=results)

    def solve_second_order(
        self,
        model: FEMModel,
        load_ids: Sequence[int] | None = None,
        options: SecondOrderOptions | None = None,
    ) -> FEMResults:
        opts = options or SecondOrderOptions()
        _require_2d(model, "second-order analysis")
        ids = _resolve(model, load_ids)
        system = _System(model)
        zeros = np.zeros(len(system.bars))
        results = {}
        for load_id in ids:
            p0, fe = system.load(load_id)
            K, p = system.assemble(zeros, p0, fe)
            u = system.solve(K, p)
            N, _ = system.end_forces(zeros, u, fe)
            for _ in range(opts.max_iterations):
                K, p = system.assemble(N, p0, fe)
                system.check_stable(K)
                u_new = system.solve(K, p)
                N_new, forces = system.end_forces(N, u_new, fe)
                change = np.linalg.norm(u_new - u)
                u, N_used, N = u_new, N, N_new
                if change <= opts.tolerance * max(float(np.linalg.norm(u)), 1e-300):
                    break
            else:
                raise FEMSolverError(
                    f"second-order analysis of load {load_id} did not converge in "
                    f"{opts.max_iterations} iterations"
                )
            _, forces = system.end_forces(N_used, u, fe)
            K, p = system.assemble(N_used, p0, fe)
            results[load_id] = system.result(load_id, u, K, p, forces)
        return FEMResults(analysis=AnalysisType.SECOND_ORDER, results=results)

    def buckling(self, model: FEMModel, load_id: int, n_modes: int = 4) -> BucklingResult:
        if n_modes < 1:
            raise ValueError("n_modes must be at least 1")
        _require_2d(model, "buckling analysis")
        _resolve(model, [load_id])
        system = _System(model)
        zeros = np.zeros(len(system.bars))
        p0, fe = system.load(load_id)
        K, p = system.assemble(zeros, p0, fe)
        u = system.solve(K, p)
        N, _ = system.end_forces(zeros, u, fe)
        K1, _ = system.assemble(N, p0, fe)
        kg = (K1 - K)[np.ix_(system.free, system.free)]
        kff = K[np.ix_(system.free, system.free)]
        if system.free.size == 0 or not np.any(kg):
            return BucklingResult(load_id=load_id, critical_factors=(), modes=())
        mu, vecs = eigh(-kg, kff)
        order = np.argsort(mu)[::-1]
        mu, vecs = mu[order], vecs[:, order]
        keep = mu > 1e-10 * np.max(np.abs(mu))
        mu, vecs = mu[keep][:n_modes], vecs[:, keep][:, :n_modes]
        return BucklingResult(
            load_id=load_id,
            critical_factors=tuple(float(1.0 / m) for m in mu),
            modes=tuple(system.mode(vecs[:, k]) for k in range(mu.size)),
        )
