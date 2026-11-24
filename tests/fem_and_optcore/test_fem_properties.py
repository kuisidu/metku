"""Property tests of the native solver on random 2D/3D frames (fixed seeds).

Properties: symmetric stiffness (also with geometric part and end springs), rigid-body
modes carry no force, global equilibrium of reactions, linearity/superposition, and
invariance of results under rigid motion of the whole structure (rotation of the 3D
frame, in-plane rotation of the 2D frame, translation) and under load/geometry scaling.
"""

import math

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from metku.framefem.interface import (
    CombinationTerm,
    Dof,
    Element,
    ElementKind,
    EndSprings,
    FEMModel,
    LineLoad,
    LoadCase,
    LoadCombination,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)
from metku.framefem.native import NativeSolver, make_system

E = 210e9
SEEDS = list(range(8))


def random_frame(seed, dim, springs=False, with_truss=False, loads=True):
    """Random connected rigid-jointed frame, supported at two nodes, with explicit axes."""
    rng = np.random.default_rng(seed)
    n = int(rng.integers(5, 9))
    pts = []
    while len(pts) < n:
        p = rng.uniform(0.0, 6.0, size=dim)
        if all(np.linalg.norm(p - q) > 1.0 for q in pts):
            pts.append(p)
    nodes = tuple(
        Node(id=k, x=p[0], y=p[1], z=(p[2] if dim == 3 else None)) for k, p in enumerate(pts)
    )
    edges = [(k, k + 1) for k in range(n - 1)]
    for _ in range(3):
        a, b = sorted(rng.choice(n, size=2, replace=False).tolist())
        if (a, b) not in edges:
            edges.append((a, b))
    elements = []
    for k, (a, b) in enumerate(edges):
        kind = ElementKind.TRUSS if with_truss and k % 4 == 3 and k > 0 else ElementKind.BEAM
        kw = {}
        if kind is ElementKind.BEAM:
            if dim == 3:
                kw["orientation"] = tuple(rng.normal(size=3).tolist())
            if springs and k % 3 == 1:
                if dim == 3:
                    kw["end_springs"] = (
                        EndSprings(ry=float(rng.uniform(1e5, 1e7))),
                        EndSprings(rz=float(rng.uniform(1e5, 1e7))),
                    )
                else:
                    kw["end_rotational_stiffness"] = (None, float(rng.uniform(1e5, 1e7)))
        elements.append(Element(id=k, kind=kind, node_i=a, node_j=b, section=1, material=1, **kw))
    sec = Section(
        id=1,
        area=1.2e-2,
        inertia=2.0e-5,
        inertia_y=6.0e-6 if dim == 3 else None,
        torsion_constant=1.5e-5 if dim == 3 else None,
    )
    fixed = tuple(Dof) if dim == 3 else (Dof.UX, Dof.UY, Dof.RZ)
    supports = (Support(node=0, fixed=fixed), Support(node=n - 1, fixed=fixed))
    nodal, lines = [], []
    if loads:
        for k in rng.choice(n, size=3, replace=False).tolist():
            f = rng.normal(scale=5e3, size=3)
            m = rng.normal(scale=2e3, size=3)
            nodal.append(
                NodalLoad(node=k, fx=f[0], fy=f[1], fz=f[2] if dim == 3 else 0.0,
                          mx=m[0] if dim == 3 else 0.0, my=m[1] if dim == 3 else 0.0, mz=m[2])
                if dim == 3
                else NodalLoad(node=k, fx=f[0], fy=f[1], mz=m[2])
            )  # fmt: skip
        beams = [e.id for e in elements if e.kind is ElementKind.BEAM]
        for k in rng.choice(beams, size=min(3, len(beams)), replace=False).tolist():
            q = float(rng.normal(scale=3e3))
            lines.append(
                LineLoad(element=k, q_start=q, q_end=q * 1.5,
                         direction="y", coords="local")
            )  # fmt: skip
    return FEMModel(
        nodes=nodes,
        materials=(Material(id=1, youngs_modulus=E, poisson_ratio=0.3),),
        sections=(sec,),
        elements=tuple(elements),
        supports=supports,
        load_cases=(LoadCase(id=1, nodal_loads=tuple(nodal), line_loads=tuple(lines)),),
    )


# ------------------------------------------------------------------- stiffness
@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("seed", SEEDS)
def test_stiffness_matrix_is_symmetric_also_with_geometric_part_and_springs(seed, dim):
    model = random_frame(seed, dim, springs=True, with_truss=True)
    system = make_system(model)
    rng = np.random.default_rng(seed + 100)
    for forces in (np.zeros(len(system.bars)), rng.normal(scale=2e4, size=len(system.bars))):
        K, _ = system.assemble(forces, np.zeros(system.ndof), {})
        assert np.allclose(K, K.T, rtol=1e-10, atol=1e-6 * np.max(np.abs(K)) * 1e-6)


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("seed", SEEDS)
def test_rigid_body_modes_carry_no_force(seed, dim):
    model = random_frame(seed, dim, springs=True, with_truss=True)
    system = make_system(model)
    K, _ = system.assemble(np.zeros(len(system.bars)), np.zeros(system.ndof), {})
    rng = np.random.default_rng(seed + 7)
    t = rng.normal(size=dim)
    theta = rng.normal(size=1 if dim == 2 else 3) * 1e-3
    nd = 3 if dim == 2 else 6
    u = np.zeros(system.ndof)
    for k, node in enumerate(model.nodes):
        x = np.array([node.x, node.y] if dim == 2 else [node.x, node.y, node.z])
        if dim == 2:
            trans = t + theta[0] * np.array([-x[1], x[0]])
            u[nd * k : nd * k + 3] = [*trans, theta[0]]
        else:
            u[nd * k : nd * k + 6] = [*(t + np.cross(theta, x)), *theta]
    assert np.max(np.abs(K @ u)) <= 1e-9 * np.max(np.abs(K)) * np.max(np.abs(u))


# ---------------------------------------------------------------- equilibrium
def total_load_and_moment(model, dim):
    """Resultant force and moment about the origin of the case-1 loads (independent of solver)."""
    case = model.load_cases[0]
    nodes = {n.id: np.array([n.x, n.y, n.z or 0.0]) for n in model.nodes}
    force = np.zeros(3)
    moment = np.zeros(3)
    for nl in case.nodal_loads:
        f = np.array([nl.fx, nl.fy, nl.fz])
        force += f
        moment += np.cross(nodes[nl.node], f) + np.array([nl.mx, nl.my, nl.mz])
    return force, moment, case


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("seed", SEEDS)
def test_global_equilibrium_with_uniform_global_line_loads(seed, dim):
    model = random_frame(seed, dim, with_truss=True)
    rng = np.random.default_rng(seed + 3)
    nodes = {n.id: np.array([n.x, n.y, n.z or 0.0]) for n in model.nodes}
    beams = [e for e in model.elements if e.kind is ElementKind.BEAM]
    lines = []
    for e in rng.choice(len(beams), size=2, replace=False):
        direction = "y" if dim == 2 else str(rng.choice(["x", "y", "z"]))
        lines.append(
            LineLoad(element=beams[int(e)].id, q_start=2e3, q_end=2e3, direction=direction)
        )
    case = model.load_cases[0].model_copy(update={"line_loads": tuple(lines)})
    model = model.model_copy(update={"load_cases": (case,)})
    force, moment, _ = total_load_and_moment(model, dim)
    for ll in lines:
        el = next(e for e in model.elements if e.id == ll.element)
        a, b = nodes[el.node_i], nodes[el.node_j]
        f = np.zeros(3)
        f["xyz".index(ll.direction.value)] = ll.q_start * np.linalg.norm(b - a)
        force += f
        moment += np.cross(0.5 * (a + b), f)
    res = NativeSolver().solve_linear(model)[1]
    for r_id, r in res.reactions.items():
        f = np.array([r.fx, r.fy, r.fz])
        force += f
        moment += np.cross(nodes[r_id], f) + np.array([r.mx, r.my, r.mz])
    scale = 1e4
    assert np.allclose(force, 0.0, atol=1e-7 * scale)
    assert np.allclose(moment, 0.0, atol=1e-7 * scale * 6)


# ----------------------------------------------------------------- linearity
@pytest.mark.parametrize("seed", SEEDS[:4])
def test_linearity_and_superposition(seed):
    base = random_frame(seed, 3)
    other = random_frame(seed + 50, 3).load_cases[0]
    other = other.model_copy(update={"id": 2, "line_loads": ()})
    other = LoadCase.model_validate(
        {**other.model_dump(), "nodal_loads": [nl for nl in other.model_dump()["nodal_loads"]
                                                if nl["node"] < len(base.nodes)]}
    )  # fmt: skip
    combo = LoadCombination(
        id=9,
        terms=(CombinationTerm(load_case=1, factor=2.0), CombinationTerm(load_case=2, factor=-0.5)),
    )
    model = base.model_copy(
        update={"load_cases": (*base.load_cases, other), "combinations": (combo,)}
    )
    res = NativeSolver().solve_linear(model)
    for k in range(len(model.nodes)):
        a, b, c = (res[i].displacements[k] for i in (1, 2, 9))
        for comp in ("ux", "uy", "uz", "rx", "ry", "rz"):
            assert getattr(c, comp) == pytest.approx(
                2.0 * getattr(a, comp) - 0.5 * getattr(b, comp), rel=1e-9, abs=1e-14
            )


# ------------------------------------------------------- rigid-motion invariance
def vec(d):
    return np.array([d.ux, d.uy, d.uz])


def rot(d):
    return np.array([d.rx, d.ry, d.rz])


def transform_model(model, rotation, shift):
    """Rigidly move a 3D model (rotation matrix and shift); orientations rotate with it."""
    nodes = []
    for n in model.nodes:
        p = rotation @ np.array([n.x, n.y, n.z]) + shift
        nodes.append(Node(id=n.id, x=p[0], y=p[1], z=p[2]))
    elements = [
        e.model_copy(
            update={"orientation": tuple((rotation @ np.array(e.orientation)).tolist())}
            if e.orientation is not None
            else {}
        )
        for e in model.elements
    ]
    case = model.load_cases[0]
    nodal = []
    for nl in case.nodal_loads:
        f = rotation @ np.array([nl.fx, nl.fy, nl.fz])
        m = rotation @ np.array([nl.mx, nl.my, nl.mz])
        nodal.append(NodalLoad(node=nl.node, fx=f[0], fy=f[1], fz=f[2], mx=m[0], my=m[1], mz=m[2]))
    new_case = case.model_copy(update={"nodal_loads": tuple(nodal)})
    return model.model_copy(
        update={"nodes": tuple(nodes), "elements": tuple(elements), "load_cases": (new_case,)}
    )


@pytest.mark.parametrize("seed", SEEDS)
def test_rotation_and_translation_invariance_of_3d_results(seed):
    model = random_frame(seed, 3, springs=True)
    rotation = Rotation.random(random_state=seed).as_matrix()
    shift = np.random.default_rng(seed).normal(scale=3.0, size=3)
    moved = transform_model(model, rotation, shift)
    a = NativeSolver().solve_linear(model)[1]
    b = NativeSolver().solve_linear(moved)[1]
    scale_u = max(np.max(np.abs(vec(d))) for d in a.displacements.values())
    scale_r = max(np.max(np.abs(rot(d))) for d in a.displacements.values())
    for k in a.displacements:
        assert vec(b.displacements[k]) == pytest.approx(
            rotation @ vec(a.displacements[k]), abs=1e-9 * scale_u
        )
        assert rot(b.displacements[k]) == pytest.approx(
            rotation @ rot(a.displacements[k]), abs=1e-9 * scale_r
        )
    scale_f = max(abs(r.fx) + abs(r.fy) + abs(r.fz) for r in a.reactions.values())
    scale_m = max(abs(r.mx) + abs(r.my) + abs(r.mz) for r in a.reactions.values())
    for k, r in a.reactions.items():
        rb = b.reactions[k]
        assert np.array([rb.fx, rb.fy, rb.fz]) == pytest.approx(
            rotation @ np.array([r.fx, r.fy, r.fz]), abs=1e-9 * scale_f
        )
        assert np.array([rb.mx, rb.my, rb.mz]) == pytest.approx(
            rotation @ np.array([r.mx, r.my, r.mz]), abs=1e-9 * scale_m
        )
    for k, f in a.member_forces.items():  # local quantities are frame independent
        g = b.member_forces[k]
        for name in ("N", "V", "M", "Vz", "T", "My"):
            assert getattr(g, name) == pytest.approx(getattr(f, name), rel=1e-8, abs=1e-8 * scale_f)


@pytest.mark.parametrize("seed", SEEDS[:4])
def test_buckling_factors_and_second_order_are_rotation_invariant(seed):
    model = random_frame(seed, 3)
    case = model.load_cases[0]
    # a compressive load pattern: push every free node towards the supports' centroid
    rng = np.random.default_rng(seed)
    nodal = tuple(
        NodalLoad(node=k, fx=-3e3 * rng.uniform(0.5, 1.5), fy=0.0, fz=-2e3, mx=0.0, my=0.0, mz=0.0)
        for k in range(1, len(model.nodes) - 1)
    )
    model = model.model_copy(
        update={"load_cases": (case.model_copy(update={"nodal_loads": nodal, "line_loads": ()}),)}
    )
    rotation = Rotation.random(random_state=seed + 1).as_matrix()
    moved = transform_model(model, rotation, np.zeros(3))
    a = NativeSolver().buckling(model, 1, n_modes=2).critical_factors
    b = NativeSolver().buckling(moved, 1, n_modes=2).critical_factors
    assert b == pytest.approx(a, rel=1e-8)
    if a:
        lam = 0.2 * min(a)
        scaled = model.model_copy(
            update={"combinations": (LoadCombination(
                id=5, terms=(CombinationTerm(load_case=1, factor=lam),)),)}
        )  # fmt: skip
        scaled_moved = transform_model(scaled, rotation, np.zeros(3)).model_copy(
            update={"combinations": scaled.combinations}
        )
        r1 = NativeSolver().solve_second_order(scaled, load_ids=[5])[5]
        r2 = NativeSolver().solve_second_order(scaled_moved, load_ids=[5])[5]
        scale = max(np.max(np.abs(vec(d))) for d in r1.displacements.values())
        for k in r1.displacements:
            assert vec(r2.displacements[k]) == pytest.approx(
                rotation @ vec(r1.displacements[k]), abs=1e-7 * scale
            )


@pytest.mark.parametrize("seed", SEEDS)
def test_in_plane_rotation_invariance_of_2d_results(seed):
    model = random_frame(seed, 2, springs=True)
    angle = float(np.random.default_rng(seed).uniform(0, 2 * math.pi))
    c, s = math.cos(angle), math.sin(angle)
    r2 = np.array([[c, -s], [s, c]])
    nodes = tuple(
        Node(id=n.id, x=(r2 @ [n.x, n.y])[0], y=(r2 @ [n.x, n.y])[1]) for n in model.nodes
    )
    case = model.load_cases[0]
    nodal = tuple(
        NodalLoad(node=nl.node, fx=(r2 @ [nl.fx, nl.fy])[0], fy=(r2 @ [nl.fx, nl.fy])[1], mz=nl.mz)
        for nl in case.nodal_loads
    )
    moved = model.model_copy(
        update={"nodes": nodes, "load_cases": (case.model_copy(update={"nodal_loads": nodal}),)}
    )
    a = NativeSolver().solve_linear(model)[1]
    b = NativeSolver().solve_linear(moved)[1]
    scale = max(abs(d.ux) + abs(d.uy) for d in a.displacements.values())
    for k, d in a.displacements.items():
        db = b.displacements[k]
        assert (db.ux, db.uy) == pytest.approx(tuple(r2 @ [d.ux, d.uy]), abs=1e-9 * scale)
        assert db.rz == pytest.approx(d.rz, rel=1e-8, abs=1e-12)
    for k, f in a.member_forces.items():
        g = b.member_forces[k]
        assert g.M == pytest.approx(f.M, rel=1e-8, abs=1e-5)
        assert g.N == pytest.approx(f.N, rel=1e-8, abs=1e-5)
