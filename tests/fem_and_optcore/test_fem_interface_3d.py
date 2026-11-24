"""3D extension of the declarative FEM interface: validation and analytic benchmarks.

References (SI units): beam tables (Gere & Goodno, App. G); torsion phi = T L / (G J);
L-shaped cantilever by superposition of bending and torsion; symmetric three-bar
tripod by statics (N = P / (3 sin(alpha))).
"""

import math

import pytest
from pydantic import ValidationError

from metku.framefem.interface import (
    CombinationTerm,
    Dof,
    Element,
    ElementKind,
    FEMModel,
    FEMResults,
    FEMSolverError,
    LineLoad,
    LoadCase,
    LoadCombination,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)
from metku.framefem.native import NativeSolver

E = 210e9
NU = 0.3
G = E / (2 * (1 + NU))
A = 1.0e-2
IZ = 2.0e-5  # noqa: E741
IY = 5.0e-6
J = 3.0e-6
L = 4.0
P = 10e3
FIXED3 = tuple(Dof)


def model3d(nodes, elements, supports, loads=(), lines=(), sections=None, **kw):
    sections = sections or (Section(id=1, area=A, inertia=IZ, inertia_y=IY, torsion_constant=J),)
    case = LoadCase(id=1, nodal_loads=tuple(loads), line_loads=tuple(lines))
    return FEMModel(
        nodes=tuple(nodes),
        materials=(Material(id=1, youngs_modulus=E, poisson_ratio=NU),),
        sections=tuple(sections),
        elements=tuple(elements),
        supports=tuple(supports),
        load_cases=(case,),
        **kw,
    )


def beam3d(i, j, **kw):
    return Element(id=i, kind=ElementKind.BEAM, node_i=i, node_j=j, section=1, material=1, **kw)


def cantilever_x(length=L, **kw):
    nodes = [Node(id=0, x=0, y=0, z=0), Node(id=1, x=length, y=0, z=0)]
    return model3d(nodes, [beam3d(0, 1, **kw.pop("el", {}))], [Support(node=0, fixed=FIXED3)], **kw)


def solve(model, load_id=1):
    return NativeSolver().solve_linear(model)[load_id]


# ------------------------------------------------------------------ validation
def test_dimension_is_derived_from_z():
    assert cantilever_x(loads=[NodalLoad(node=1, fz=-P)]).dimension == 3
    two_d = FEMModel(
        nodes=(Node(id=0, x=0, y=0),),
        materials=(),
        sections=(),
        elements=(),
        supports=(),
    )
    assert two_d.dimension == 2


def test_mixed_z_rejected():
    with pytest.raises(ValidationError):
        model3d(
            [Node(id=0, x=0, y=0, z=0), Node(id=1, x=1, y=0)],
            [beam3d(0, 1)],
            [Support(node=0, fixed=FIXED3)],
        )


def test_2d_model_rejects_3d_dofs_and_loads():
    base = dict(
        nodes=(Node(id=0, x=0, y=0), Node(id=1, x=1, y=0)),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A, inertia=IZ),),
        elements=(beam3d(0, 1),),
    )
    with pytest.raises(ValidationError):
        FEMModel(**base, supports=(Support(node=0, fixed=(Dof.UZ,)),))
    with pytest.raises(ValidationError):
        FEMModel(
            **base,
            supports=(Support(node=0, fixed=(Dof.UX,)),),
            load_cases=(LoadCase(id=1, nodal_loads=(NodalLoad(node=1, fz=1.0),)),),
        )


def test_3d_beam_needs_full_section_data():
    with pytest.raises(ValidationError):
        cantilever_x(sections=(Section(id=1, area=A, inertia=IZ),))


def test_3d_rejects_end_springs_and_bad_orientation():
    with pytest.raises(ValidationError):
        cantilever_x(el=dict(end_rotational_stiffness=(1e6, None)))
    with pytest.raises(ValidationError):
        cantilever_x(el=dict(orientation=(1.0, 0.0, 0.0)))  # parallel to member axis
    with pytest.raises(ValidationError):
        cantilever_x(el=dict(orientation=(0.0, 0.0, 0.0)))


def test_2d_line_load_in_z_still_rejected():
    with pytest.raises(ValidationError):
        FEMModel(
            nodes=(Node(id=0, x=0, y=0), Node(id=1, x=1, y=0)),
            materials=(Material(id=1, youngs_modulus=E),),
            sections=(Section(id=1, area=A, inertia=IZ),),
            elements=(beam3d(0, 1),),
            supports=(Support(node=0, fixed=(Dof.UX,)),),
            load_cases=(
                LoadCase(
                    id=1, line_loads=(LineLoad(element=0, q_start=1, q_end=1, direction="z"),)
                ),
            ),
        )


# ---------------------------------------------------------- linear benchmarks
def test_cantilever_tip_load_z_uses_inertia_y():
    r = solve(cantilever_x(loads=[NodalLoad(node=1, fz=-P)]))
    assert r.displacements[1].uz == pytest.approx(-P * L**3 / (3 * E * IY), rel=1e-9)
    assert r.displacements[1].ry == pytest.approx(P * L**2 / (2 * E * IY), rel=1e-9)
    assert r.reactions[0].fz == pytest.approx(P, rel=1e-9)
    assert r.reactions[0].my == pytest.approx(-P * L, rel=1e-9)  # load moment about y is +P L
    mf = r.member_forces[0]
    assert mf.Vz == pytest.approx((P, P), rel=1e-9)
    assert abs(mf.My[0]) == pytest.approx(P * L, rel=1e-9)
    assert mf.My[1] == pytest.approx(0.0, abs=1e-6)
    assert mf.V == pytest.approx((0.0, 0.0), abs=1e-6)


def test_cantilever_tip_load_y_uses_inertia_z_and_matches_2d_signs():
    r = solve(cantilever_x(loads=[NodalLoad(node=1, fy=-P)]))
    assert r.displacements[1].uy == pytest.approx(-P * L**3 / (3 * E * IZ), rel=1e-9)
    assert r.reactions[0].fy == pytest.approx(P, rel=1e-9)
    assert r.reactions[0].mz == pytest.approx(P * L, rel=1e-9)
    mf = r.member_forces[0]
    assert mf.V == pytest.approx((P, P), rel=1e-9)
    assert mf.M[0] == pytest.approx(-P * L, rel=1e-9)  # hogging at the root, as in 2D
    assert mf.Vz == pytest.approx((0.0, 0.0), abs=1e-6)


def test_axial_and_torsion():
    r = solve(cantilever_x(loads=[NodalLoad(node=1, fx=P, mx=2e3)]))
    assert r.displacements[1].ux == pytest.approx(P * L / (E * A), rel=1e-9)
    assert r.displacements[1].rx == pytest.approx(2e3 * L / (G * J), rel=1e-9)
    assert r.reactions[0].fx == pytest.approx(-P, rel=1e-9)
    assert r.reactions[0].mx == pytest.approx(-2e3, rel=1e-9)
    mf = r.member_forces[0]
    assert mf.N == pytest.approx((P, P), rel=1e-9)
    assert mf.T == pytest.approx((2e3, 2e3), rel=1e-9)


def test_udl_global_and_local_z():
    q = 3e3
    for coords in ("global", "local"):
        line = LineLoad(element=0, q_start=-q, q_end=-q, direction="z", coords=coords)
        r = solve(cantilever_x(lines=[line]))
        assert r.displacements[1].uz == pytest.approx(-q * L**4 / (8 * E * IY), rel=1e-9)
        assert r.reactions[0].fz == pytest.approx(q * L, rel=1e-9)
        assert r.reactions[0].my == pytest.approx(-q * L**2 / 2, rel=1e-9)


def test_fixed_fixed_beam_udl_z_midspan():
    q = 3e3
    nodes = [Node(id=k, x=L * k / 2, y=0, z=0) for k in range(3)]
    m = model3d(
        nodes,
        [beam3d(0, 1), beam3d(1, 2)],
        [Support(node=0, fixed=FIXED3), Support(node=2, fixed=FIXED3)],
        lines=[LineLoad(element=k, q_start=-q, q_end=-q, direction="z") for k in range(2)],
    )
    r = solve(m)
    assert r.displacements[1].uz == pytest.approx(-q * L**4 / (384 * E * IY), rel=1e-9)
    assert abs(r.reactions[0].my) == pytest.approx(q * L**2 / 12, rel=1e-9)


def test_explicit_orientation_swaps_bending_axes():
    m = cantilever_x(loads=[NodalLoad(node=1, fz=-P)], el=dict(orientation=(0.0, 1.0, 0.0)))
    r = solve(m)  # local y = -Z, so a -Z load bends the member about local z
    assert r.displacements[1].uz == pytest.approx(-P * L**3 / (3 * E * IZ), rel=1e-9)


def test_vertical_member_default_axes():
    nodes = [Node(id=0, x=0, y=0, z=0), Node(id=1, x=0, y=0, z=L)]
    m = model3d(nodes, [beam3d(0, 1)], [Support(node=0, fixed=FIXED3)], [NodalLoad(node=1, fx=P)])
    r = solve(m)
    # default reference for vertical members is global X: local z = X, so an x load uses I_y
    assert r.displacements[1].ux == pytest.approx(P * L**3 / (3 * E * IY), rel=1e-9)


def test_l_shaped_cantilever_bending_plus_torsion():
    a, b = 3.0, 2.0
    nodes = [Node(id=0, x=0, y=0, z=0), Node(id=1, x=a, y=0, z=0), Node(id=2, x=a, y=b, z=0)]
    m = model3d(
        nodes,
        [beam3d(0, 1), beam3d(1, 2)],
        [Support(node=0, fixed=FIXED3)],
        [NodalLoad(node=2, fz=-P)],
    )
    r = solve(m)
    expected = -(P * b**3 / (3 * E * IY) + P * a**3 / (3 * E * IY) + P * b**2 * a / (G * J))
    assert r.displacements[2].uz == pytest.approx(expected, rel=1e-9)
    assert r.reactions[0].fz == pytest.approx(P, rel=1e-9)
    assert r.reactions[0].mx == pytest.approx(P * b, rel=1e-9)
    assert r.reactions[0].my == pytest.approx(-P * a, rel=1e-9)


def test_inclined_member_full_load_equilibrium():
    tip = (1.0, 2.0, 2.0)
    nodes = [Node(id=0, x=0, y=0, z=0), Node(id=1, x=tip[0], y=tip[1], z=tip[2])]
    f = (3e3, -7e3, 5e3)
    mom = (1e3, -2e3, 4e3)
    m = model3d(
        nodes,
        [beam3d(0, 1)],
        [Support(node=0, fixed=FIXED3)],
        [NodalLoad(node=1, fx=f[0], fy=f[1], fz=f[2], mx=mom[0], my=mom[1], mz=mom[2])],
    )
    rx = solve(m).reactions[0]
    assert (rx.fx, rx.fy, rx.fz) == pytest.approx(tuple(-v for v in f), rel=1e-9)
    rxf = (
        tip[1] * f[2] - tip[2] * f[1],
        tip[2] * f[0] - tip[0] * f[2],
        tip[0] * f[1] - tip[1] * f[0],
    )
    assert (rx.mx, rx.my, rx.mz) == pytest.approx(
        tuple(-(mom[k] + rxf[k]) for k in range(3)), rel=1e-9
    )


def test_three_bar_tripod():
    r0, h = 2.0, 3.0
    base = [
        (r0 * math.cos(t), r0 * math.sin(t), 0.0) for t in (0.0, 2 * math.pi / 3, 4 * math.pi / 3)
    ]
    nodes = [Node(id=k, x=p[0], y=p[1], z=p[2]) for k, p in enumerate(base)]
    nodes.append(Node(id=3, x=0, y=0, z=h))
    els = [
        Element(id=k, kind=ElementKind.TRUSS, node_i=k, node_j=3, section=1, material=1)
        for k in range(3)
    ]
    sup = [Support(node=k, fixed=(Dof.UX, Dof.UY, Dof.UZ)) for k in range(3)]
    m = model3d(nodes, els, sup, [NodalLoad(node=3, fz=-P)])
    r = solve(m)
    bar = math.hypot(r0, h)
    n_bar = -P / (3 * (h / bar))
    assert r.member_forces[0].N == pytest.approx((n_bar, n_bar), rel=1e-9)
    assert r.displacements[3].uz == pytest.approx(n_bar * bar / (E * A) / (h / bar), rel=1e-9)
    assert r.displacements[3].ux == pytest.approx(0.0, abs=1e-12)
    assert sum(r.reactions[k].fz for k in range(3)) == pytest.approx(P, rel=1e-9)


def test_2d_is_a_clean_subset_of_3d():
    """A planar frame solved by the 2D engine equals its 3D lift (z=0, out-of-plane DOFs fixed)."""
    pts = [(0.0, 0.0), (0.0, 3.0), (5.0, 3.0), (5.0, 0.0)]
    conn = [(0, 1), (1, 2), (3, 2)]
    loads = (NodalLoad(node=1, fx=8e3, mz=1e3),)
    lines = tuple(
        LineLoad(element=k, q_start=-3e3, q_end=-1e3, direction="y", coords=c)
        for k, c in ((1, "global"), (0, "local"))
    )
    two_d = FEMModel(
        nodes=tuple(Node(id=k, x=x, y=y) for k, (x, y) in enumerate(pts)),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A, inertia=IZ),),
        elements=tuple(
            Element(id=k, kind="beam", node_i=i, node_j=j, section=1, material=1)
            for k, (i, j) in enumerate(conn)
        ),
        supports=(
            Support(node=0, fixed=(Dof.UX, Dof.UY, Dof.RZ)),
            Support(node=3, fixed=(Dof.UX, Dof.UY)),
        ),
        load_cases=(LoadCase(id=1, nodal_loads=loads, line_loads=lines),),
    )
    three_d = FEMModel(
        nodes=tuple(Node(id=k, x=x, y=y, z=0.0) for k, (x, y) in enumerate(pts)),
        materials=two_d.materials,
        sections=(Section(id=1, area=A, inertia=IZ, inertia_y=IY, torsion_constant=J),),
        elements=two_d.elements,
        supports=tuple(Support(node=k, fixed=(Dof.UZ, Dof.RX, Dof.RY)) for k in range(4))
        + (
            Support(node=0, fixed=(Dof.UX, Dof.UY, Dof.RZ)),
            Support(node=3, fixed=(Dof.UX, Dof.UY)),
        ),
        load_cases=two_d.load_cases,
    )
    a = NativeSolver().solve_linear(two_d)[1]
    b = NativeSolver().solve_linear(three_d)[1]
    for k in range(4):
        da, db = a.displacements[k], b.displacements[k]
        assert (db.ux, db.uy, db.rz) == pytest.approx((da.ux, da.uy, da.rz), rel=1e-9, abs=1e-14)
        assert (db.uz, db.rx, db.ry) == pytest.approx((0.0, 0.0, 0.0), abs=1e-14)
    for k in (0, 3):
        ra, rb = a.reactions[k], b.reactions[k]
        assert (rb.fx, rb.fy, rb.mz) == pytest.approx((ra.fx, ra.fy, ra.mz), rel=1e-9, abs=1e-6)
    for k in range(3):
        fa, fb = a.member_forces[k], b.member_forces[k]
        assert fb.N == pytest.approx(fa.N, rel=1e-9, abs=1e-6)
        assert fb.V == pytest.approx(fa.V, rel=1e-9, abs=1e-6)
        assert fb.M == pytest.approx(fa.M, rel=1e-9, abs=1e-6)
        assert fa.Vz is None and fa.T is None and fa.My is None


def test_3d_combination_and_load_ids():
    m = cantilever_x(loads=[NodalLoad(node=1, fz=-P)])
    case2 = LoadCase(id=2, nodal_loads=(NodalLoad(node=1, fy=P),))
    combo = LoadCombination(
        id=9,
        terms=(CombinationTerm(load_case=1, factor=1.5), CombinationTerm(load_case=2, factor=0.5)),
    )
    m = m.model_copy(update={"load_cases": (*m.load_cases, case2), "combinations": (combo,)})
    m = FEMModel.model_validate(m.model_dump())
    res = NativeSolver().solve_linear(m, load_ids=[9])
    expect_z = 1.5 * -P * L**3 / (3 * E * IY)
    assert res[9].displacements[1].uz == pytest.approx(expect_z, rel=1e-9)
    assert res[9].displacements[1].uy == pytest.approx(0.5 * P * L**3 / (3 * E * IZ), rel=1e-9)


def test_3d_unsupported_structure_raises():
    nodes = [Node(id=0, x=0, y=0, z=0), Node(id=1, x=1, y=0, z=0)]
    m = model3d(
        nodes,
        [beam3d(0, 1)],
        [Support(node=0, fixed=(Dof.UX, Dof.UY, Dof.UZ))],
        [NodalLoad(node=1, fz=-P)],
    )
    with pytest.raises(FEMSolverError):  # free to rotate about its own axis and ends
        solve(m)


def test_second_order_and_buckling_not_available_in_3d():
    m = cantilever_x(loads=[NodalLoad(node=1, fz=-P)])
    with pytest.raises(FEMSolverError, match="3D"):
        NativeSolver().solve_second_order(m)
    with pytest.raises(FEMSolverError, match="3D"):
        NativeSolver().buckling(m, 1)


def test_3d_json_round_trip():
    m = cantilever_x(
        loads=[NodalLoad(node=1, fz=-P, mx=1.0)],
        lines=[LineLoad(element=0, q_start=-1, q_end=-2, direction="z", coords="local")],
        el=dict(orientation=(0.0, 1.0, 0.0)),
    )
    assert FEMModel.model_validate_json(m.model_dump_json()) == m
    res = NativeSolver().solve_linear(m)
    assert FEMResults.model_validate_json(res.model_dump_json()) == res
