"""Adapter between the legacy mutable ``FrameFEM`` classes and the declarative ``FEMModel``.

``model_from_framefem`` snapshots a legacy model (no unit conversion: the legacy
model must already use SI-consistent values for the result to be SI);
``framefem_from_model`` builds a legacy ``FrameFEM`` for one load id (2D only: the
legacy 3D elements cannot be analysed, so a 3D legacy model is converted one way).
Legacy 3D conventions: ``BeamSection.I = [Iy, Iz]`` map to ``inertia_y``/``inertia``;
the reference node ``nref`` becomes ``Element.orientation = nref - node_i``.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .elements.eb_semi_rigid_beam import EBSemiRigidBeam, kRigid
from .elements.ebbeam import EBBeam, EBBeam3D
from .elements.rod import Rod
from .framefem import BeamSection, FrameFEM
from .framefem import LineLoad as LegacyLineLoad
from .framefem import PointLoad as LegacyPointLoad
from .interface import (
    CombinationTerm,
    Dof,
    Element,
    ElementKind,
    FEMModel,
    LineLoad,
    LoadCase,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)

_DOFS = (Dof.UX, Dof.UY, Dof.RZ)
_DOFS_3D = (Dof.UX, Dof.UY, Dof.UZ, Dof.RX, Dof.RY, Dof.RZ)


def _section(k: int, s: Any, three_d: bool) -> Section:
    """Legacy ``BeamSection``: I[0] = Iy (major axis), I[1] = Iz, J = torsion constant."""
    if not isinstance(s, BeamSection):
        return Section(id=k, area=s.A)
    if not three_d:
        return Section(id=k, area=s.A, inertia=float(s.I[0]))
    iy, iz = float(s.I[0]), float(s.I[1])
    return Section(
        id=k,
        area=s.A,
        inertia=iz,
        inertia_y=iy or None,
        torsion_constant=float(s.J) if s.J else None,
    )


def model_from_framefem(fem: FrameFEM, support_id: int | None = None) -> FEMModel:
    """Snapshot a legacy model as an immutable :class:`FEMModel`.

    Legacy load ids become load case ids. ``support_id`` selects the support set
    (default: the one used by the load cases, which must all agree).
    """
    if fem.dim not in (2, 3):
        raise ValueError("unsupported legacy model dimension")
    three_d = fem.dim == 3
    dofs = _DOFS_3D if three_d else _DOFS
    if support_id is None:
        used = {lc.support for lc in fem.loadcases.values()} or {s.sid for s in fem.supports}
        if len(used) != 1:
            raise ValueError(f"load cases use several support ids {sorted(used)}; pass support_id")
        support_id = used.pop()

    sec_idx = {id(s): k for k, s in enumerate(fem.sections)}
    mat_idx = {id(m): k for k, m in enumerate(fem.materials)}
    node_idx = {id(n): k for k, n in enumerate(fem.nodes)}
    elem_idx = {id(e): k for k, e in enumerate(fem.elements)}

    materials = tuple(
        Material(id=k, youngs_modulus=m.young, poisson_ratio=m.nu or 0.0, density=m.density)
        for k, m in enumerate(fem.materials)
    )
    sections = tuple(_section(k, s, three_d) for k, s in enumerate(fem.sections))
    nodes = tuple(
        Node(
            id=k,
            x=float(n.coord[0]),
            y=float(n.coord[1]),
            z=float(n.coord[2]) if three_d else None,
        )
        for k, n in enumerate(fem.nodes)
    )

    elements = []
    for k, el in enumerate(fem.elements):
        springs: tuple[float | None, float | None] | None = None
        orientation: tuple[float, float, float] | None = None
        if isinstance(el, Rod):
            kind = ElementKind.TRUSS
        elif isinstance(el, EBBeam3D):
            kind = ElementKind.BEAM
            ref = np.asarray(el.nref.coord, dtype=float) - np.asarray(
                el.nodes[0].coord, dtype=float
            )
            orientation = (float(ref[0]), float(ref[1]), float(ref[2]))
        elif isinstance(el, EBSemiRigidBeam):
            if three_d:
                raise ValueError("semi-rigid legacy beams are 2D only")
            kind = ElementKind.BEAM
            springs = (
                None if el.rot_stiff[0] >= kRigid else float(el.rot_stiff[0]),
                None if el.rot_stiff[1] >= kRigid else float(el.rot_stiff[1]),
            )
        elif isinstance(el, EBBeam):
            kind = ElementKind.BEAM
        else:
            raise ValueError(f"element type {type(el).__name__} has no FEMModel equivalent")
        elements.append(
            Element(
                id=k,
                kind=kind,
                node_i=node_idx[id(el.nodes[0])],
                node_j=node_idx[id(el.nodes[1])],
                section=sec_idx[id(el.section)],
                material=mat_idx[id(el.material)],
                end_rotational_stiffness=springs,
                orientation=orientation,
            )
        )

    supports = []
    for s in fem.supports:
        if s.sid == support_id:
            supports.append(
                Support(node=node_idx[id(s.node)], fixed=tuple(dofs[int(d)] for d in s.dof))
            )

    nodal: dict[int, list[NodalLoad]] = {}
    lines: dict[int, list[LineLoad]] = {}
    for load in fem.loads:
        if isinstance(load, LegacyPointLoad):
            v = np.zeros(6 if three_d else 3)
            v[: len(load.v)] = np.asarray(load.v, dtype=float) * load.f
            components = (
                dict(fx=v[0], fy=v[1], fz=v[2], mx=v[3], my=v[4], mz=v[5])
                if three_d
                else dict(fx=v[0], fy=v[1], mz=v[2])
            )
            nodal.setdefault(load.sid, []).append(
                NodalLoad(node=node_idx[id(load.node)], **components)
            )
        elif isinstance(load, LegacyLineLoad):
            if tuple(load.xloc) != (0, 1):
                raise ValueError("only line loads over the full element length can be converted")
            lines.setdefault(load.sid, []).append(
                LineLoad(
                    element=elem_idx[id(load.elem)],
                    q_start=load.f * load.qval[0],
                    q_end=load.f * load.qval[1],
                    direction=load.dir,
                    coords=load.coords,
                )
            )
        else:
            raise ValueError(f"load type {type(load).__name__} has no FEMModel equivalent")
    case_ids = sorted(set(fem.loadcases) | set(nodal) | set(lines))
    cases = tuple(
        LoadCase(id=i, nodal_loads=tuple(nodal.get(i, ())), line_loads=tuple(lines.get(i, ())))
        for i in case_ids
    )
    return FEMModel(
        nodes=nodes,
        materials=materials,
        sections=sections,
        elements=tuple(elements),
        supports=tuple(supports),
        load_cases=cases,
    )


def framefem_from_model(model: FEMModel, load_id: int) -> tuple[FrameFEM, dict[int, int]]:
    """Build a legacy ``FrameFEM`` for one load case or combination.

    Returns the model (load case registered under ``load_id``, DOFs numbered) and
    a map from node id to index in ``fem.nodes``.
    """
    if load_id not in model.load_ids:
        raise ValueError(f"unknown load id {load_id}")
    if model.dimension == 3:
        raise NotImplementedError(
            "building a legacy FrameFEM from a 3D model is not supported: the legacy 3D "
            "elements cannot be analysed (use NativeSolver)"
        )
    fem = FrameFEM()
    node_index = {}
    for n in model.nodes:
        fem.add_node(n.x, n.y)
        node_index[n.id] = len(fem.nodes) - 1
    mats, secs = {}, {}
    for m in model.materials:
        mats[m.id] = fem.add_material(m.youngs_modulus, m.poisson_ratio, m.density)
    for s in model.sections:
        fem.add_section(BeamSection(s.area, s.inertia))
        secs[s.id] = fem.sections[-1]
    elem_index: dict[int, Any] = {}
    for e in model.elements:
        n1, n2 = fem.nodes[node_index[e.node_i]], fem.nodes[node_index[e.node_j]]
        el: Any
        if e.kind is ElementKind.TRUSS:
            el = Rod(n1, n2, secs[e.section], mats[e.material])
        elif e.end_rotational_stiffness is not None:
            el = EBSemiRigidBeam(
                n1,
                n2,
                secs[e.section],
                mats[e.material],
                rot_stiff=[kRigid if k is None else k for k in e.end_rotational_stiffness],
            )
        else:
            el = EBBeam(n1, n2, secs[e.section], mats[e.material])
        fem.add_element(el)
        elem_index[e.id] = el
    for sup in model.supports:
        fem.add_support(1, node_index[sup.node], [_DOFS.index(d) for d in sup.fixed])

    combo = next((c for c in model.combinations if c.id == load_id), None)
    terms = [CombinationTerm(load_case=load_id, factor=1.0)] if combo is None else list(combo.terms)
    cases = {c.id: c for c in model.load_cases}
    for term in terms:
        case = cases[term.load_case]
        for nl in case.nodal_loads:
            fem.add_load(
                LegacyPointLoad(
                    load_id, fem.nodes[node_index[nl.node]], [nl.fx, nl.fy, nl.mz], term.factor
                )
            )
        for ll in case.line_loads:
            load = LegacyLineLoad(
                load_id,
                elem_index[ll.element],
                [0, 1],
                [ll.q_start, ll.q_end],
                ll.direction,
                ll.coords,
            )
            load.f = term.factor
            fem.add_load(load)
    fem.add_loadcase(supp_id=1, load_id=load_id)
    fem.nodal_dofs()
    return fem, node_index
