"""Optional OpenSees backend implementing :class:`~metku.framefem.interface.FEMSolver`.

Requires ``openseespy`` (extra ``metku[opensees]``; wheels exist only for some Python
versions/platforms) and is imported lazily, so importing this module never fails.
It is mainly used to cross-check :class:`~metku.framefem.native.NativeSolver`.

Differences from the native solver:

* Second-order analysis uses OpenSees' ``PDelta`` geometric transformation, i.e. the
  chord (P-Delta only) geometric stiffness instead of the consistent one: with
  fine meshing both converge to the same answer, coarse meshes differ.
* Buckling is found by searching the load factor at which the tangent stiffness of the
  P-Delta model loses positive definiteness (first mode only).
* Not supported (raises ``NotImplementedError``): beam end springs/releases and line
  loads that vary along the element.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from scipy.optimize import brentq

from .interface import (
    AnalysisType,
    BucklingResult,
    CombinationTerm,
    CoordinateSystem,
    Displacement,
    ElementKind,
    FEMModel,
    FEMResults,
    FEMSolverError,
    LoadCombination,
    LoadResult,
    MemberForces,
    Reaction,
    SecondOrderOptions,
)
from .native3d import _local_axes


def _import_ops() -> Any:
    try:
        import openseespy.opensees as ops
    except Exception as exc:  # the wheel raises RuntimeError on unsupported interpreters
        raise ImportError(
            "openseespy is not available for this Python (install it with "
            "'pip install metku[opensees]')"
        ) from exc
    return ops


def opensees_available() -> bool:
    """True if openseespy can be imported in this interpreter."""
    try:
        _import_ops()
    except ImportError:
        return False
    return True


class _Context:
    """A built OpenSees model plus the bookkeeping needed to read results back."""

    def __init__(self, ops: Any, model: FEMModel, load_id: int, pdelta: bool, mass: bool = False):
        self.ops, self.model = ops, model
        self.pdelta = pdelta
        self.ndm = model.dimension
        self.ndf = 3 if self.ndm == 2 else 6
        self.node_tag = {n.id: k + 1 for k, n in enumerate(model.nodes)}
        self.beam_ids = [e.id for e in model.elements if e.kind is ElementKind.BEAM]
        ops.wipe()
        ops.model("basic", "-ndm", self.ndm, "-ndf", self.ndf)
        for n in model.nodes:
            ops.node(self.node_tag[n.id], *([n.x, n.y] if self.ndm == 2 else [n.x, n.y, n.z]))
        fixed = self._fixity()
        for node_id, flags in fixed.items():
            ops.fix(self.node_tag[node_id], *flags)
        self.inactive = self._inactive
        self._elements(pdelta)
        self._loads(load_id)
        if mass:
            for n in model.nodes:
                ops.mass(self.node_tag[n.id], *([1.0] * self.ndm + [0.0] * (self.ndf - self.ndm)))

    def _fixity(self) -> dict[int, list[int]]:
        order = ("ux", "uy", "rz") if self.ndm == 2 else ("ux", "uy", "uz", "rx", "ry", "rz")
        has_beam: dict[int, bool] = {n.id: False for n in self.model.nodes}
        connected: dict[int, bool] = {n.id: False for n in self.model.nodes}
        for e in self.model.elements:
            for nid in (e.node_i, e.node_j):
                connected[nid] = True
                has_beam[nid] |= e.kind is ElementKind.BEAM
            if e.kind is ElementKind.BEAM and any(
                k is not None for end in e.springs() for k in end
            ):
                raise NotImplementedError("end springs/releases are not supported by this backend")
        flags = {n.id: [0] * self.ndf for n in self.model.nodes}
        self._inactive: dict[int, set[int]] = {}
        for nid in flags:
            if not connected[nid]:
                flags[nid] = [1] * self.ndf
                self._inactive[nid] = set(range(self.ndf))
            elif not has_beam[nid]:
                rot = range(self.ndm, self.ndf)
                for d in rot:
                    flags[nid][d] = 1
                self._inactive[nid] = set(rot)
        self.support_dofs: dict[int, set[int]] = {}
        for s in self.model.supports:
            for dof in s.fixed:
                d = order.index(dof.value)
                flags[s.node][d] = 1
                self.support_dofs.setdefault(s.node, set()).add(d)
        return flags

    def _elements(self, pdelta: bool) -> None:
        ops, model = self.ops, self.model
        mats = {m.id: m for m in model.materials}
        secs = {s.id: s for s in model.sections}
        pos = {n.id: np.array([n.x, n.y, n.z or 0.0]) for n in model.nodes}
        self.axes: dict[int, np.ndarray] = {}
        self.ele_tag = {e.id: k + 1 for k, e in enumerate(model.elements)}
        transf = "PDelta" if pdelta else "Linear"
        for e in model.elements:
            mat, sec = mats[e.material], secs[e.section]
            i, j = self.node_tag[e.node_i], self.node_tag[e.node_j]
            d = pos[e.node_j] - pos[e.node_i]
            if e.kind is ElementKind.TRUSS:
                ops.uniaxialMaterial("Elastic", e.id, mat.youngs_modulus)
                ops.element("Truss", self.ele_tag[e.id], i, j, sec.area, e.id)
                continue
            tag = e.id
            if self.ndm == 2:
                ops.geomTransf(transf, tag)
                c = d[:2] / np.linalg.norm(d[:2])
                self.axes[e.id] = np.array([[c[0], c[1]], [-c[1], c[0]]])
                ops.element(
                    "elasticBeamColumn", self.ele_tag[e.id], i, j, sec.area,
                    mat.youngs_modulus, sec.inertia, tag,
                )  # fmt: skip
            else:
                axes = _local_axes(d, e.orientation)
                self.axes[e.id] = axes
                ops.geomTransf(transf, tag, *axes[2].tolist())
                shear = mat.youngs_modulus / (2 * (1 + mat.poisson_ratio))
                ops.element(
                    "elasticBeamColumn", self.ele_tag[e.id], i, j, sec.area,
                    mat.youngs_modulus, shear, sec.torsion_constant,
                    sec.inertia_y, sec.inertia, tag,
                )  # fmt: skip

    def _loads(self, load_id: int) -> None:
        ops, model = self.ops, self.model
        cases = {c.id: c for c in model.load_cases}
        combo = next((c for c in model.combinations if c.id == load_id), None)
        terms = (
            [(load_id, 1.0)] if combo is None else [(t.load_case, t.factor) for t in combo.terms]
        )
        nodal: dict[int, np.ndarray] = {}
        local: dict[int, np.ndarray] = {}
        for case_id, factor in terms:
            for nl in cases[case_id].nodal_loads:
                v = (
                    [nl.fx, nl.fy, nl.mz]
                    if self.ndm == 2
                    else [nl.fx, nl.fy, nl.fz, nl.mx, nl.my, nl.mz]
                )
                nodal[nl.node] = nodal.get(nl.node, np.zeros(self.ndf)) + factor * np.array(v)
            for ll in cases[case_id].line_loads:
                if not math.isclose(ll.q_start, ll.q_end, rel_tol=0.0, abs_tol=1e-12):
                    raise NotImplementedError("linearly varying line loads are not supported")
                unit = np.zeros(self.ndm)
                unit["xyz".index(ll.direction.value)] = 1.0
                comp = unit if ll.coords is CoordinateSystem.LOCAL else self.axes[ll.element] @ unit
                q = factor * ll.q_start * comp
                local[ll.element] = local.get(ll.element, np.zeros(self.ndm)) + q
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for node_id, v in nodal.items():
            for d in self.inactive.get(node_id, set()):
                if v[d]:
                    raise FEMSolverError("nodal load on a DOF without stiffness")
            ops.load(self.node_tag[node_id], *v.tolist())
        for el_id, q in local.items():
            # OpenSees order: 2D (Wy, Wx); 3D (Wy, Wz, Wx), all in local axes
            w = [q[1], q[0]] if self.ndm == 2 else [q[1], q[2], q[0]]
            ops.eleLoad("-ele", self.ele_tag[el_id], "-type", "-beamUniform", *w)

    # ----------------------------------------------------------------- analysis
    def run_static(self, steps: int = 1, newton: bool = False) -> None:
        ops = self.ops
        ops.system("BandGeneral")
        ops.numberer("RCM")
        ops.constraints("Plain")
        ops.integrator("LoadControl", 1.0 / steps)
        if newton:
            ops.test("NormDispIncr", 1e-12, 100)
            ops.algorithm("Newton")
        else:
            ops.algorithm("Linear")
        ops.analysis("Static")
        if ops.analyze(steps) != 0:
            raise FEMSolverError("OpenSees static analysis failed (singular or not converged)")

    def _displacement(self, node_id: int) -> Displacement:
        u = self.ops.nodeDisp(self.node_tag[node_id])
        if self.ndm == 2:
            return Displacement(ux=u[0], uy=u[1], rz=u[2])
        return Displacement(ux=u[0], uy=u[1], uz=u[2], rx=u[3], ry=u[4], rz=u[5])

    def _to_undeformed_axes(self, e: Any, f: list[float]) -> list[float]:
        """OpenSees' PDelta transformation reports end forces in the rotated chord axes;
        the interface convention is the undeformed local axes: V_u = V_chord + N * phi."""
        ops = self.ops
        ua = np.array(ops.nodeDisp(self.node_tag[e.node_i]))[: self.ndm]
        ub = np.array(ops.nodeDisp(self.node_tag[e.node_j]))[: self.ndm]
        axes = self.axes[e.id]
        d = axes @ (ub - ua)
        length = float(
            np.linalg.norm(
                np.array(ops.nodeCoord(self.node_tag[e.node_j]))
                - np.array(ops.nodeCoord(self.node_tag[e.node_i]))
            )
        )
        out = list(f)
        n = 3 if self.ndm == 2 else 6
        for comp in range(1, self.ndm):  # transverse local directions (y, then z)
            phi = d[comp] / length
            out[comp] += f[0] * phi
            out[n + comp] += f[n] * phi
        return out

    def result(self, load_id: int) -> LoadResult:
        ops = self.ops
        ops.reactions()
        disp = {n.id: self._displacement(n.id) for n in self.model.nodes}
        reactions = {}
        for node_id, dofs in self.support_dofs.items():
            r = ops.nodeReaction(self.node_tag[node_id])
            c = [
                r[d] if d in dofs and d not in self.inactive.get(node_id, set()) else 0.0
                for d in range(self.ndf)
            ]
            reactions[node_id] = (
                Reaction(fx=c[0], fy=c[1], mz=c[2])
                if self.ndm == 2
                else Reaction(fx=c[0], fy=c[1], fz=c[2], mx=c[3], my=c[4], mz=c[5])
            )
        members = {}
        for e in self.model.elements:
            tag = self.ele_tag[e.id]
            if e.kind is ElementKind.TRUSS:
                n = float(ops.eleResponse(tag, "axialForce")[0])
                members[e.id] = (
                    MemberForces(N=(n, n), V=(0.0, 0.0), M=(0.0, 0.0))
                    if self.ndm == 2
                    else MemberForces(
                        N=(n, n),
                        V=(0.0, 0.0),
                        M=(0.0, 0.0),
                        Vz=(0.0, 0.0),
                        T=(0.0, 0.0),
                        My=(0.0, 0.0),
                    )  # fmt: skip
                )
                continue
            f = list(ops.eleResponse(tag, "localForce"))
            if self.pdelta:
                f = self._to_undeformed_axes(e, f)
            if self.ndm == 2:
                members[e.id] = MemberForces(N=(-f[0], f[3]), V=(f[1], -f[4]), M=(-f[2], f[5]))
            else:
                members[e.id] = MemberForces(
                    N=(-f[0], f[6]), V=(f[1], -f[7]), M=(-f[5], f[11]),
                    Vz=(f[2], -f[8]), T=(-f[3], f[9]), My=(-f[4], f[10]),
                )  # fmt: skip
        return LoadResult(
            load_id=load_id, displacements=disp, reactions=reactions, member_forces=members
        )


def _resolve(model: FEMModel, load_ids: Sequence[int] | None) -> list[int]:
    ids = list(model.load_ids if load_ids is None else load_ids)
    unknown = [i for i in ids if i not in model.load_ids]
    if unknown:
        raise FEMSolverError(f"unknown load ids: {unknown}")
    return ids


class OpenSeesSolver:
    """FEMSolver backed by OpenSeesPy (see module docstring for limitations)."""

    def solve_linear(self, model: FEMModel, load_ids: Sequence[int] | None = None) -> FEMResults:
        ops = _import_ops()
        results = {}
        for load_id in _resolve(model, load_ids):
            ctx = _Context(ops, model, load_id, pdelta=False)
            ctx.run_static()
            results[load_id] = ctx.result(load_id)
        return FEMResults(analysis=AnalysisType.LINEAR, results=results)

    def solve_second_order(
        self,
        model: FEMModel,
        load_ids: Sequence[int] | None = None,
        options: SecondOrderOptions | None = None,
    ) -> FEMResults:
        ops = _import_ops()
        opts = options or SecondOrderOptions()
        results = {}
        for load_id in _resolve(model, load_ids):
            ctx = _Context(ops, model, load_id, pdelta=True)
            ctx.run_static(steps=max(1, min(opts.max_iterations, 10)), newton=True)
            results[load_id] = ctx.result(load_id)
        return FEMResults(analysis=AnalysisType.SECOND_ORDER, results=results)

    def buckling(self, model: FEMModel, load_id: int, n_modes: int = 4) -> BucklingResult:
        if n_modes != 1:
            raise NotImplementedError("the OpenSees backend computes only the first buckling mode")
        ops = _import_ops()
        _resolve(model, [load_id])

        def tangent_state(lam: float) -> tuple[_Context, float]:
            """Apply lam x load, then return the lowest eigenvalue of the tangent stiffness."""
            scaled, combo_id = _scaled_model(model, load_id, lam)
            ctx = _Context(ops, scaled, combo_id, pdelta=True, mass=True)
            ctx.run_static(steps=1)
            ops.wipeAnalysis()
            ops.system("FullGeneral")
            ops.numberer("RCM")
            ops.constraints("Plain")
            ops.integrator("LoadControl", 0.0)
            ops.algorithm("Linear")
            ops.analysis("Static")
            return ctx, float(ops.eigen("-fullGenLapack", 1)[0])

        def lowest(lam: float) -> float:
            return tangent_state(lam)[1]

        if lowest(1e-9) <= 0.0:
            raise FEMSolverError("structure has no positive definite stiffness at zero load")
        lo, hi = 1e-9, 1.0
        while lowest(hi) > 0.0:
            lo, hi = hi, hi * 2.0
            if hi > 1e15:
                return BucklingResult(load_id=load_id, critical_factors=(), modes=())
        lam = float(brentq(lowest, lo, hi, rtol=1e-10))
        ctx, _ = tangent_state(lam)
        vec = {n.id: np.array(ops.nodeEigenvector(ctx.node_tag[n.id], 1)) for n in model.nodes}
        return BucklingResult(
            load_id=load_id, critical_factors=(lam,), modes=(_normalise(vec, ctx.ndm),)
        )


def _scaled_model(model: FEMModel, load_id: int, factor: float) -> tuple[FEMModel, int]:
    """Model extended by a combination equal to ``factor`` x the given load; returns its id."""
    ids = {c.id for c in model.load_cases}
    if load_id in ids:
        terms = (CombinationTerm(load_case=load_id, factor=factor),)
    else:
        combo = next(c for c in model.combinations if c.id == load_id)
        terms = tuple(
            CombinationTerm(load_case=t.load_case, factor=t.factor * factor) for t in combo.terms
        )
    new_id = max(model.load_ids) + 1
    extra = LoadCombination(id=new_id, terms=terms)
    return model.model_copy(update={"combinations": (*model.combinations, extra)}), new_id


def _normalise(vec: dict[int, np.ndarray], ndm: int) -> dict[int, Displacement]:
    peak_t = max(float(np.max(np.abs(v[:ndm]))) for v in vec.values())
    peak_r = max(float(np.max(np.abs(v[ndm:]))) for v in vec.values())
    use_t = peak_t > 1e-6 * peak_r
    best = max(
        (v[:ndm] if use_t else v[ndm:] for v in vec.values()),
        key=lambda a: float(np.max(np.abs(a))),
    )
    scale = float(best[int(np.argmax(np.abs(best)))])
    out = {}
    for nid, v in vec.items():
        u = v / scale if scale else v
        out[nid] = (
            Displacement(ux=u[0], uy=u[1], rz=u[2])
            if ndm == 2
            else Displacement(ux=u[0], uy=u[1], uz=u[2], rx=u[3], ry=u[4], rz=u[5])
        )
    return out
