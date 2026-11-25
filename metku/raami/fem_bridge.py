"""Raami's connection to the FEM layer.

Raami describes its structure with light-weight records (nodes, beam/rod elements, supports,
loads) in raami units (mm, N, MPa; N/mm line loads; N*mm moments). :class:`FEMModelBuilder`
converts the records to an immutable SI :class:`~metku.framefem.interface.FEMModel`, solves it
through any object implementing the :class:`~metku.framefem.interface.FEMSolver` Protocol
(``NativeSolver`` by default) and writes the results back to the records in raami units, so
that the rest of raami can read ``node.u[load_id]``, ``element.fint[load_id]`` and
``fem.reactions(load_id)`` as before. No legacy ``framefem`` mutation classes are used.

Result conventions (raami units): ``node.u[lid]`` = (ux, uy, rz) in mm/rad, 3D (ux, uy, uz,
rx, ry, rz); ``element.fint[lid]`` keys ``fx`` (axial), ``fz``/``my`` (2D shear/moment),
3D: ``fy``/``fz`` shear along local y/z, ``mx`` torsion, ``my``/``mz`` bending, each as
[start, end] in N and N*mm.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

import numpy as np

from metku.framefem.interface import (
    CoordinateSystem,
    Dof,
    Element,
    ElementKind,
    EndSprings,
    FEMModel,
    FEMResults,
    FEMSolver,
    LoadDirection,
    LoadResult,
    Material,
    NodalLoad,
    Node,
    SecondOrderOptions,
    Section,
    Support,
)
from metku.framefem.interface import LineLoad as ModelLineLoad
from metku.framefem.interface import LoadCase as ModelLoadCase
from metku.framefem.native import NativeSolver

# raami units (mm, N, MPa) -> SI (m, N, Pa)
_LENGTH = 1e-3
_AREA = 1e-6
_INERTIA = 1e-12
_STRESS = 1e6
_DENSITY = 1e9
_MOMENT = 1e-3
_LINE_LOAD = 1e3
_DOFS_2D = (Dof.UX, Dof.UY, Dof.RZ)
_DOFS_3D = (Dof.UX, Dof.UY, Dof.UZ, Dof.RX, Dof.RY, Dof.RZ)
# local element DOF index -> (end, spring axis) for hinge releases
_RELEASES_2D = {2: (0, "rz"), 5: (1, "rz")}
_RELEASES_3D = {
    3: (0, "rx"), 4: (0, "ry"), 5: (0, "rz"), 9: (1, "rx"), 10: (1, "ry"), 11: (1, "rz"),
}  # fmt: skip


class _Defaulting(dict):
    """Dict that creates missing entries (zero results for load cases not solved yet)."""

    def __init__(self, factory: Callable[[], Any]):
        super().__init__()
        self._factory = factory

    def __missing__(self, key: Any) -> Any:
        value = self[key] = self._factory()
        return value


def _zero_forces() -> dict[str, list[float]]:
    return {k: [0, 0] for k in ("fx", "fy", "fz", "mx", "my", "mz")}


class FEMNode:
    """FE node record. ``u``/``u2`` hold first/second-order displacements per load id."""

    def __init__(self, nid: int, x: float, y: float, z: float | None = None):
        self.nid = nid
        self.coord = np.array([x, y] if z is None else [x, y, z], dtype=float)
        self.u = _Defaulting(lambda: np.zeros(len(self.coord) * 3 - 3))
        self.u2 = _Defaulting(lambda: np.zeros(len(self.coord) * 3 - 3))
        self.v: np.ndarray = np.zeros((0, len(self.coord) * 3 - 3))  # buckling modes

    @property
    def coords(self) -> np.ndarray:
        return self.coord

    @property
    def x(self) -> float:
        return float(self.coord[0])

    @x.setter
    def x(self, val: float) -> None:
        self.coord[0] = val

    @property
    def y(self) -> float:
        return float(self.coord[1])

    @y.setter
    def y(self, val: float) -> None:
        self.coord[1] = val

    @property
    def z(self) -> float:
        return float(self.coord[2])

    @z.setter
    def z(self, val: float) -> None:
        self.coord[2] = val

    def __repr__(self) -> str:
        return f"FEMNode({self.nid}, {self.coord.tolist()})"


class _Element:
    kind: ElementKind

    def __init__(self, n1: FEMNode, n2: FEMNode, section: Any, material: Any):
        self.nodes = [n1, n2]
        self.section = section
        self.material = material
        self.releases: list[int] = []
        self.rot_stiff = [np.inf, np.inf]  # end connection stiffness [N*mm/rad]; inf = rigid
        self.fint = _Defaulting(_zero_forces)
        self.fint2 = _Defaulting(_zero_forces)

    def length(self) -> float:
        return float(np.linalg.norm(self.nodes[1].coord - self.nodes[0].coord))


class BeamElement(_Element):
    """Euler-Bernoulli beam in a 2D model."""

    kind = ElementKind.BEAM


class BeamElement3D(_Element):
    """Euler-Bernoulli beam in a 3D model; ``nref`` (FEMNode) orients the local axes."""

    kind = ElementKind.BEAM

    def __init__(
        self, n1: FEMNode, n2: FEMNode, section: Any, material: Any, nref: FEMNode | None = None
    ):
        super().__init__(n1, n2, section, material)
        self.nref = nref


class RodElement(_Element):
    """Pin-jointed bar carrying axial force only."""

    kind = ElementKind.TRUSS


class PointLoad:
    """Nodal load: ``v`` = (fx, fy, mz) [N, N*mm] (3D: fx, fy, fz, mx, my, mz) times ``f``."""

    def __init__(self, sid: Any, node: FEMNode, v: Sequence[float], f: float = 1.0):
        self.sid, self.node, self.v, self.f = sid, node, np.asarray(v, dtype=float), f


class LineLoad:
    """Line load [N/mm] over the whole ``elem``, varying linearly from ``qval[0]`` to ``qval[1]``."""

    def __init__(
        self,
        sid: Any,
        elem: _Element,
        xloc: Sequence[float],
        qval: Sequence[float],
        direction: str,
        coords: str = "global",
    ):
        self.sid, self.elem, self.xloc, self.qval = sid, elem, tuple(xloc), tuple(qval)
        self.dir, self.coords, self.f = direction, coords, 1.0


class LoadCase:
    def __init__(self, support: Any, load: Any):
        self.support, self.load = support, load


def _section_properties(sec: Any, three_d: bool, beam: bool) -> tuple[float, ...]:
    area = float(sec.A)
    if not beam:
        return (area,)
    inertias = list(getattr(sec, "I", [0.0, 0.0]))
    iy = float(inertias[0])
    if not three_d:
        return (area, iy)
    iz = float(inertias[1]) if len(inertias) > 1 else iy
    torsion = next(
        (float(getattr(sec, a)) for a in ("It", "J") if getattr(sec, a, None)),
        None,
    )
    if torsion is None:
        raise ValueError("3D beam sections need a torsion constant (attribute 'It' or 'J')")
    return (area, iy, iz, torsion)


class FEMModelBuilder:
    """Collects raami's FE records and solves them through a ``FEMSolver``."""

    def __init__(self, solver: FEMSolver | None = None):
        self.solver: FEMSolver = solver if solver is not None else NativeSolver()
        self.nodes: list[FEMNode] = []
        self.elements: list[_Element] = []
        self.supports: list[tuple[Any, int, list[int]]] = []
        self.loads: list[PointLoad | LineLoad] = []
        self.loadcases: dict[Any, LoadCase] = {}
        self._reactions: dict[Any, dict[int, np.ndarray]] = {}
        self._reactions2: dict[Any, dict[int, np.ndarray]] = {}
        self._lid: dict[Any, int] = {}
        self.last_results: FEMResults | None = None

    @property
    def dim(self) -> int:
        return 3 if self.nodes and len(self.nodes[0].coord) == 3 else 2

    # ------------------------------------------------------------- model input
    def add_node(self, x: float, y: float, z: float | None = None) -> FEMNode:
        node = FEMNode(len(self.nodes), x, y, z)
        self.nodes.append(node)
        return node

    def add_element(self, element: _Element) -> None:
        self.elements.append(element)

    def add_support(self, sid: Any, nid: int, dof: Sequence[int], val: float = 0) -> None:
        self.supports.append((sid, nid, list(dof)))

    def add_load(self, load: PointLoad | LineLoad) -> None:
        self.loads.append(load)

    def add_loadcase(self, supp_id: Any = 1, load_id: Any = 2) -> None:
        self.loadcases[load_id] = LoadCase(supp_id, load_id)

    def nodal_dofs(self) -> None:
        """Kept for API compatibility: the solver numbers its own DOFs."""

    # ------------------------------------------------------------ FEMModel
    def to_model(self, support_id: Any = None) -> FEMModel:
        """Immutable SI model of the current records (load ids are mapped to 0, 1, ...)."""
        three_d = self.dim == 3
        node_idx = {id(n): k for k, n in enumerate(self.nodes)}
        elem_idx = {id(e): k for k, e in enumerate(self.elements)}
        nodes = tuple(
            Node(
                id=k,
                x=n.coord[0] * _LENGTH,
                y=n.coord[1] * _LENGTH,
                z=n.coord[2] * _LENGTH if three_d else None,
            )
            for k, n in enumerate(self.nodes)
        )
        materials: dict[tuple, int] = {}
        sections: dict[tuple, int] = {}
        elements = []
        for k, el in enumerate(self.elements):
            beam = el.kind is ElementKind.BEAM
            props = _section_properties(el.section, three_d, beam)
            sec_id = sections.setdefault((beam, *props), len(sections))
            mat = el.material
            nu = getattr(mat, "nu", None)
            mkey = (
                float(mat.young),
                0.3 if nu is None else float(nu),
                float(getattr(mat, "density", 0.0) or 0.0),
            )
            mat_id = materials.setdefault(mkey, len(materials))
            kwargs: dict[str, Any] = {}
            if beam and (el.releases or not np.isinf(el.rot_stiff).all()):
                kwargs.update(self._springs(el.releases, three_d, el.rot_stiff))
            if beam and three_d and getattr(el, "nref", None) is not None:
                ref = (el.nref.coord - el.nodes[0].coord) * _LENGTH
                kwargs["orientation"] = tuple(float(v) for v in ref)
            elements.append(
                Element(
                    id=k,
                    kind=el.kind,
                    node_i=node_idx[id(el.nodes[0])],
                    node_j=node_idx[id(el.nodes[1])],
                    section=sec_id,
                    material=mat_id,
                    **kwargs,
                )
            )
        section_models = tuple(
            self._section_model(i, key, three_d)
            for key, i in sorted(sections.items(), key=lambda kv: kv[1])
        )
        material_models = tuple(
            Material(id=i, youngs_modulus=e * _STRESS, poisson_ratio=nu, density=rho * _DENSITY)
            for (e, nu, rho), i in sorted(materials.items(), key=lambda kv: kv[1])
        )
        cases = self._load_cases(node_idx, elem_idx, three_d)
        return FEMModel(
            nodes=nodes,
            materials=material_models,
            sections=section_models,
            elements=tuple(elements),
            supports=self._support_models(support_id, three_d),
            load_cases=cases,
        )

    @staticmethod
    def _section_model(sec_id: int, key: tuple, three_d: bool) -> Section:
        beam, props = key[0], key[1:]
        if not beam:
            return Section(id=sec_id, area=props[0] * _AREA)
        if not three_d:
            return Section(id=sec_id, area=props[0] * _AREA, inertia=props[1] * _INERTIA)
        area, iy, iz, torsion = props
        return Section(
            id=sec_id,
            area=area * _AREA,
            inertia=iz * _INERTIA,
            inertia_y=iy * _INERTIA,
            torsion_constant=torsion * _INERTIA,
        )

    @staticmethod
    def _springs(
        releases: Sequence[int], three_d: bool, rot_stiff: Sequence[float] = (np.inf, np.inf)
    ) -> dict[str, Any]:
        table = _RELEASES_3D if three_d else _RELEASES_2D
        ends: list[dict[str, float]] = [{}, {}]
        for end, k in enumerate(rot_stiff):
            if np.isfinite(k):  # semi-rigid connection: N*mm/rad -> N*m/rad
                for axis in (("ry", "rz") if three_d else ("rz",)):
                    ends[end][axis] = float(k) * _MOMENT
        for dof in releases:
            if dof not in table:
                raise ValueError(f"unsupported element release {dof}")
            end, axis = table[dof]
            ends[end][axis] = 0.0
        if not three_d:
            return {
                "end_rotational_stiffness": (ends[0].get("rz"), ends[1].get("rz"))
            }
        return {"end_springs": (EndSprings(**ends[0]), EndSprings(**ends[1]))}

    def _support_models(self, support_id: Any, three_d: bool) -> tuple[Support, ...]:
        dofs = _DOFS_3D if three_d else _DOFS_2D
        if support_id is None:
            used = {lc.support for lc in self.loadcases.values()}
            if len(used) > 1:
                raise ValueError(f"load cases use several support ids {sorted(map(str, used))}")
            support_id = used.pop() if used else 1
        out = []
        for sid, nid, dof in self.supports:
            if sid != support_id:
                continue
            if not dof or any(not 0 <= d < len(dofs) for d in dof):
                raise ValueError(f"invalid support degrees of freedom {dof}")
            out.append(Support(node=nid, fixed=tuple(dofs[d] for d in dof)))
        return tuple(out)

    def _load_cases(
        self, node_idx: dict[int, int], elem_idx: dict[int, int], three_d: bool
    ) -> tuple[ModelLoadCase, ...]:
        ids = list(self.loadcases)
        ids += [ld.sid for ld in self.loads if ld.sid not in ids]
        ids = list(dict.fromkeys(ids))
        # integer load ids are kept as they are; others are numbered
        ints = all(isinstance(lid, (int, np.integer)) and not isinstance(lid, bool) for lid in ids)
        self._lid = {lid: int(lid) if ints else k for k, lid in enumerate(ids)}
        nodal: dict[Any, list[NodalLoad]] = {lid: [] for lid in ids}
        lines: dict[Any, list[ModelLineLoad]] = {lid: [] for lid in ids}
        for ld in self.loads:
            if isinstance(ld, PointLoad):
                v = np.zeros(6 if three_d else 3)
                v[: len(ld.v)] = ld.v * ld.f
                comps = (
                    dict(fx=v[0], fy=v[1], fz=v[2], mx=v[3] * _MOMENT, my=v[4] * _MOMENT,
                         mz=v[5] * _MOMENT)
                    if three_d
                    else dict(fx=v[0], fy=v[1], mz=v[2] * _MOMENT)
                )  # fmt: skip
                nodal[ld.sid].append(NodalLoad(node=node_idx[id(ld.node)], **comps))
            else:
                if ld.xloc != (0, 1) and ld.xloc != (0.0, 1.0):
                    raise ValueError("only line loads over the full element length are supported")
                lines[ld.sid].append(
                    ModelLineLoad(
                        element=elem_idx[id(ld.elem)],
                        q_start=ld.qval[0] * ld.f * _LINE_LOAD,
                        q_end=ld.qval[1] * ld.f * _LINE_LOAD,
                        direction=LoadDirection.coerce(ld.dir),
                        coords=CoordinateSystem.coerce(ld.coords),
                    )
                )
        return tuple(
            ModelLoadCase(
                id=self._lid[lid], nodal_loads=tuple(nodal[lid]), line_loads=tuple(lines[lid])
            )
            for lid in ids
        )

    # ---------------------------------------------------------------- analysis
    def _prepare(self, lcase: Any) -> tuple[FEMModel, list[Any]]:
        model = self.to_model()
        ids = list(lcase) if isinstance(lcase, (list, tuple)) else [lcase]
        unknown = [i for i in ids if i not in self._lid]
        if unknown:
            raise ValueError(f"unknown load case(s): {unknown}")
        return model, ids

    def linear_statics(self, lcase: Any = 0, support_method: Any = None) -> FEMResults:
        """First-order analysis of one or several load cases (``support_method`` is ignored)."""
        model, ids = self._prepare(lcase)
        results = self.solver.solve_linear(model, [self._lid[i] for i in ids])
        self._store(results, ids, second_order=False)
        return results

    def second_order_analysis(
        self, lcase: Any = 0, support_method: Any = None, options: SecondOrderOptions | None = None
    ) -> FEMResults:
        """Second-order (P-delta) analysis; results go to ``node.u2`` and ``element.fint2``."""
        model, ids = self._prepare(lcase)
        results = self.solver.solve_second_order(model, [self._lid[i] for i in ids], options)
        self._store(results, ids, second_order=True)
        return results

    def linear_buckling(
        self, lcase: Any = 0, k: int = 4
    ) -> tuple[np.ndarray, list[dict[int, np.ndarray]]]:
        """Critical load factors and mode shapes (node index -> displacement vector)."""
        model, ids = self._prepare(lcase)
        out = self.solver.buckling(model, self._lid[ids[0]], k)
        modes = [{idx: self._vector(d) for idx, d in mode.items()} for mode in out.modes]
        for idx, node in enumerate(self.nodes):
            node.v = np.array([m[idx] for m in modes]).reshape(len(modes), -1)
        return np.array(out.critical_factors), modes

    def reactions(self, load_id: Any, second_order: bool = False) -> dict[int, np.ndarray]:
        """Support reactions of a solved load case: node index -> (Fx, Fy, M) [N, N*mm]."""
        store = self._reactions2 if second_order else self._reactions
        return store[load_id]

    # ----------------------------------------------------------------- results
    def _vector(self, d: Any) -> np.ndarray:
        if self.dim == 2:
            return np.array([d.ux, d.uy, d.rz])
        return np.array([d.ux, d.uy, d.uz, d.rx, d.ry, d.rz])

    def _store(self, results: FEMResults, ids: list[Any], second_order: bool) -> None:
        self.last_results = results
        three_d = self.dim == 3
        per_moment = 1.0 / _MOMENT
        zero = (0.0, 0.0)
        for lid in ids:
            res: LoadResult = results[self._lid[lid]]
            for idx, node in enumerate(self.nodes):
                u = self._vector(res.displacements[idx])
                u[: self.dim] /= _LENGTH  # m -> mm
                (node.u2 if second_order else node.u)[lid] = u
            reactions = {}
            for idx, r in res.reactions.items():
                vec = (
                    np.array([r.fx, r.fy, r.fz, r.mx, r.my, r.mz])
                    if three_d
                    else np.array([r.fx, r.fy, r.mz])
                )
                vec[self.dim :] *= per_moment  # N*m -> N*mm
                reactions[idx] = vec
            (self._reactions2 if second_order else self._reactions)[lid] = reactions
            for el_idx, el in enumerate(self.elements):
                mf = res.member_forces[el_idx]
                if three_d:
                    f = {
                        "fx": list(mf.N), "fy": list(mf.V), "fz": list(mf.Vz or zero),
                        "mx": [q * per_moment for q in (mf.T or zero)],
                        "my": [q * per_moment for q in (mf.My or zero)],
                        "mz": [q * per_moment for q in mf.M],
                    }  # fmt: skip
                else:
                    f = {
                        "fx": list(mf.N), "fy": [0, 0], "fz": list(mf.V), "mx": [0, 0],
                        "my": [q * per_moment for q in mf.M], "mz": [0, 0],
                    }  # fmt: skip
                (el.fint2 if second_order else el.fint)[lid] = f

    # ---------------------------------------------------------------- plotting
    def draw(self, axes: Any = None, nodes: bool = True, **kwargs: Any) -> None:
        """Plots the model; ``deformed=load_id`` and ``scale`` draw the deformed shape,
        ``buckling_mode=index`` the buckling mode shape (after ``linear_buckling``)."""
        import matplotlib.pyplot as plt

        three_d = self.dim == 3
        if axes is None:
            fig = plt.figure()
            ax = fig.add_subplot(projection="3d") if three_d else fig.add_subplot()
        else:
            ax = axes
        scale = kwargs.get("scale", 1.0)

        def line(points: np.ndarray, style: str) -> None:
            ax.plot(*points.T, style)

        for el in self.elements:
            line(np.array([n.coord for n in el.nodes]), "-k")
        if nodes and not three_d:
            for i, n in enumerate(self.nodes):
                ax.text(n.coord[0], n.coord[1], str(i))
        if "deformed" in kwargs:
            for el in self.elements:
                shape = [n.coord + scale * n.u[kwargs["deformed"]][: self.dim] for n in el.nodes]
                line(np.array(shape), "--b")
        if "buckling_mode" in kwargs:
            mode = kwargs["buckling_mode"]
            for el in self.elements:
                shape = [n.coord + scale * n.v[mode][: self.dim] for n in el.nodes]
                line(np.array(shape), "--r")
        if not three_d:
            ax.set_aspect("equal")
        else:
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            ax.set_zlabel("z")
