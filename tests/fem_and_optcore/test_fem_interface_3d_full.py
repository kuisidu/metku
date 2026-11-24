"""3D end springs/releases, 3D second-order (P-delta) and 3D buckling.

References (SI): Euler load P = pi^2 E I / (K L)^2; beam-column tip deflection
delta = H L^3 / (3 E I) * 3 (tan(kL) - kL) / (kL)^3 with k = sqrt(P / E I); series
rotational spring: delta = P L^3 / (3 E I) + P L^2 / k; torsional spring:
phi = T L / (G J) + T / k; uniform-torsion buckling of a non-warping bar:
P_T = G J A / (I_y + I_z).
"""

import math

import pytest
from pydantic import ValidationError

from metku.framefem.interface import (
    Dof,
    Element,
    ElementKind,
    EndSprings,
    FEMModel,
    FEMSolverError,
    LineLoad,
    LoadCase,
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
J_STIFF = 1.0e-3  # keeps torsional buckling far above flexural buckling
L = 4.0
FIXED3 = tuple(Dof)
PIN_XYZ = (Dof.UX, Dof.UY, Dof.UZ)


def build(nodes, elements, supports, loads=(), lines=(), section=None):
    section = section or Section(id=1, area=A, inertia=IZ, inertia_y=IY, torsion_constant=J_STIFF)
    return FEMModel(
        nodes=tuple(nodes),
        materials=(Material(id=1, youngs_modulus=E, poisson_ratio=NU),),
        sections=(section,),
        elements=tuple(elements),
        supports=tuple(supports),
        load_cases=(LoadCase(id=1, nodal_loads=tuple(loads), line_loads=tuple(lines)),),
    )


def member(ne, axis, supports, loads=(), lines=(), length=L, section=None, **el):
    """Straight member split into ne elements along global x or z; nodes 0..ne."""
    direction = {"x": (1, 0, 0), "z": (0, 0, 1)}[axis]
    nodes = [
        Node(id=k, x=length * k / ne * direction[0], y=0.0, z=length * k / ne * direction[2])
        for k in range(ne + 1)
    ]
    elements = [
        Element(id=k, kind=ElementKind.BEAM, node_i=k, node_j=k + 1, section=1, material=1, **el)
        for k in range(ne)
    ]
    full_lines = [LineLoad(element=k, **ll) for k in range(ne) for ll in lines]
    return build(nodes, elements, supports, loads, full_lines, section)


def solve(model):
    return NativeSolver().solve_linear(model)[1]


def pcr(inertia, k_eff):
    return math.pi**2 * E * inertia / (k_eff * L) ** 2


# ----------------------------------------------------------------- validation
def test_end_spring_validation():
    base = dict(kind=ElementKind.BEAM, node_i=0, node_j=1, section=1, material=1)
    nodes2d = (Node(id=0, x=0, y=0), Node(id=1, x=1, y=0))
    common = dict(
        nodes=nodes2d,
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A, inertia=IZ),),
        supports=(Support(node=0, fixed=(Dof.UX, Dof.UY, Dof.RZ)),),
    )
    with pytest.raises(ValidationError):  # rx/ry springs in a 2D model
        FEMModel(
            **common,
            elements=(Element(id=0, end_springs=(EndSprings(ry=0.0), EndSprings()), **base),),
        )
    with pytest.raises(ValidationError):  # both forms at once
        FEMModel(
            **common,
            elements=(
                Element(
                    id=0,
                    end_rotational_stiffness=(0.0, None),
                    end_springs=(EndSprings(rz=0.0), EndSprings()),
                    **base,
                ),
            ),
        )
    with pytest.raises(ValidationError):  # negative stiffness
        EndSprings(rz=-1.0)
    with pytest.raises(ValidationError):  # springs on a truss bar
        FEMModel(
            **common,
            elements=(
                Element(
                    id=0,
                    kind=ElementKind.TRUSS,
                    node_i=0,
                    node_j=1,
                    section=1,
                    material=1,
                    end_rotational_stiffness=(0.0, None),
                ),
            ),
        )


def test_springs_accessor_normalises_both_forms():
    a = Element(
        id=0,
        kind="beam",
        node_i=0,
        node_j=1,
        section=1,
        material=1,
        end_rotational_stiffness=(None, 0.0),
    )
    b = Element(
        id=0,
        kind="beam",
        node_i=0,
        node_j=1,
        section=1,
        material=1,
        end_springs=(EndSprings(), EndSprings(rz=0.0)),
    )
    assert a.springs() == b.springs() == ((None, None, None), (None, None, 0.0))


def test_load_on_dof_without_stiffness_is_an_error():
    model = member(
        1,
        "x",
        [Support(node=0, fixed=FIXED3)],
        loads=[NodalLoad(node=1, mx=1e3)],
        end_springs=(EndSprings(), EndSprings(rx=0.0)),
    )
    with pytest.raises(FEMSolverError, match="stiffness"):
        solve(model)


# -------------------------------------------------------- 3D springs / releases
def test_hinge_about_z_gives_propped_cantilever():
    q = 3e3
    m = member(
        1,
        "x",
        [Support(node=0, fixed=FIXED3), Support(node=1, fixed=PIN_XYZ)],
        lines=[dict(q_start=-q, q_end=-q, direction="y")],
        end_springs=(EndSprings(), EndSprings(rz=0.0)),
    )
    r = solve(m)
    assert r.member_forces[0].M[1] == pytest.approx(0.0, abs=1e-6)
    assert r.reactions[0].mz == pytest.approx(q * L**2 / 8, rel=1e-9)
    assert r.reactions[1].fy == pytest.approx(3 * q * L / 8, rel=1e-9)


def test_hinge_about_y_gives_propped_cantilever_in_xz():
    q = 3e3
    m = member(
        1,
        "x",
        [Support(node=0, fixed=FIXED3), Support(node=1, fixed=PIN_XYZ)],
        lines=[dict(q_start=-q, q_end=-q, direction="z")],
        end_springs=(EndSprings(), EndSprings(ry=0.0)),
    )
    r = solve(m)
    assert r.member_forces[0].My[1] == pytest.approx(0.0, abs=1e-6)
    assert abs(r.reactions[0].my) == pytest.approx(q * L**2 / 8, rel=1e-9)
    assert r.reactions[1].fz == pytest.approx(3 * q * L / 8, rel=1e-9)


def test_bending_spring_about_y_and_z_at_root():
    k = 5e6
    p = 10e3
    for dof, fkey, ukey, inertia, sign in (("ry", "fz", "uz", IY, -1), ("rz", "fy", "uy", IZ, -1)):
        m = member(
            1,
            "x",
            [Support(node=0, fixed=FIXED3)],
            loads=[NodalLoad(node=1, **{fkey: -p})],
            end_springs=(EndSprings(**{dof: k}), EndSprings()),
        )
        d = getattr(solve(m).displacements[1], ukey)
        assert d == pytest.approx(sign * (p * L**3 / (3 * E * inertia) + p * L**2 / k), rel=1e-9)


def test_torsional_spring_at_root():
    k, t = 2e6, 4e3
    m = member(
        1,
        "x",
        [Support(node=0, fixed=FIXED3)],
        loads=[NodalLoad(node=1, mx=t)],
        end_springs=(EndSprings(rx=k), EndSprings()),
    )
    r = solve(m)
    assert r.displacements[1].rx == pytest.approx(t * L / (G * J_STIFF) + t / k, rel=1e-9)
    assert r.reactions[0].mx == pytest.approx(-t, rel=1e-9)


def test_z_shorthand_equals_end_springs_rz():
    k = 5e6
    loads = [NodalLoad(node=1, fy=-10e3)]
    sup = [Support(node=0, fixed=FIXED3)]
    a = solve(member(1, "x", sup, loads, end_rotational_stiffness=(k, None)))
    b = solve(member(1, "x", sup, loads, end_springs=(EndSprings(rz=k), EndSprings())))
    assert a.displacements[1].uy == pytest.approx(b.displacements[1].uy, rel=1e-12)


# ---------------------------------------------------------------- 3D buckling
def column(ne, supports, loads=None, **kw):
    loads = loads or [NodalLoad(node=ne, fz=-1.0)]
    return member(ne, "z", supports, loads=loads, **kw)


PINNED_COLUMN = [
    Support(node=0, fixed=(*PIN_XYZ, Dof.RZ)),  # RZ = torsion of a z-axis column
    Support(node=8, fixed=(Dof.UX, Dof.UY)),
]


def test_euler_buckling_cantilever_about_both_axes():
    out = NativeSolver().buckling(column(8, [Support(node=0, fixed=FIXED3)]), 1, n_modes=3)
    f = out.critical_factors
    assert f[0] == pytest.approx(pcr(IY, 2.0), rel=2e-3)  # weak axis (deflection along x)
    assert f[1] == pytest.approx(pcr(IZ, 2.0), rel=2e-3)  # strong axis (deflection along y)
    assert f[2] == pytest.approx(9 * pcr(IY, 2.0), rel=5e-3)
    first, second = out.modes[0], out.modes[1]
    assert max(abs(d.ux) for d in first.values()) == pytest.approx(1.0)
    assert max(abs(d.uy) for d in first.values()) < 1e-8
    assert max(abs(d.uy) for d in second.values()) == pytest.approx(1.0)


def test_euler_buckling_pinned_about_both_axes():
    out = NativeSolver().buckling(column(8, PINNED_COLUMN), 1, n_modes=2)
    assert out.critical_factors[0] == pytest.approx(pcr(IY, 1.0), rel=2e-3)
    assert out.critical_factors[1] == pytest.approx(pcr(IZ, 1.0), rel=2e-3)


def test_torsional_buckling_of_non_warping_bar():
    sec = Section(id=1, area=A, inertia=IZ, inertia_y=IY, torsion_constant=2e-9)
    out = NativeSolver().buckling(
        column(4, [Support(node=0, fixed=FIXED3)], section=sec), 1, n_modes=1
    )
    assert out.critical_factors[0] == pytest.approx(G * 2e-9 * A / (IY + IZ), rel=1e-6)
    top = out.modes[0][4]
    assert abs(top.rx) == pytest.approx(max(abs(d.rx) for d in out.modes[0].values()))


def test_buckling_fixed_pinned_about_weak_axis():
    m = column(8, [Support(node=0, fixed=FIXED3), Support(node=8, fixed=(Dof.UX, Dof.UY))])
    out = NativeSolver().buckling(m, 1, n_modes=1)
    assert out.critical_factors[0] == pytest.approx(pcr(IY, 0.69922), rel=2e-3)


def _with_first_element_springs(model, springs):
    first = model.elements[0].model_copy(update={"end_springs": springs})
    sprung = model.model_copy(update={"elements": (first, *model.elements[1:])})
    return FEMModel.model_validate(sprung.model_dump())


def test_buckling_with_end_release_turns_fixed_base_into_pinned_about_y():
    base = column(8, [Support(node=0, fixed=FIXED3), Support(node=8, fixed=(Dof.UX, Dof.UY))])
    m = _with_first_element_springs(base, (EndSprings(ry=0.0), EndSprings()))
    out = NativeSolver().buckling(m, 1, n_modes=1)
    assert out.critical_factors[0] == pytest.approx(pcr(IY, 1.0), rel=2e-3)


def test_buckling_with_stiff_spring_approaches_rigid_base():
    base = column(8, [Support(node=0, fixed=FIXED3), Support(node=8, fixed=(Dof.UX, Dof.UY))])
    rigid = NativeSolver().buckling(base, 1, n_modes=1).critical_factors[0]
    m = _with_first_element_springs(base, (EndSprings(ry=1e12), EndSprings()))
    out = NativeSolver().buckling(m, 1, n_modes=1)
    assert out.critical_factors[0] == pytest.approx(rigid, rel=1e-6)


def test_buckling_tension_has_no_modes_3d():
    m = column(4, [Support(node=0, fixed=FIXED3)], loads=[NodalLoad(node=4, fz=+1e3)])
    out = NativeSolver().buckling(m, 1)
    assert out.critical_factors == () and out.modes == ()


# --------------------------------------------------------------------- P-delta
def beam_column_tip(H, P, inertia):
    kl = L * math.sqrt(P / (E * inertia))
    return H * L**3 / (3 * E * inertia) * 3 * (math.tan(kl) - kl) / kl**3


@pytest.mark.parametrize("ratio", [0.3, 0.7])
def test_p_delta_cantilever_column_both_axes(ratio):
    H = 1e3
    for load, ukey, inertia in (("fx", "ux", IY), ("fy", "uy", IZ)):
        p_ax = ratio * pcr(IY, 2.0)  # the weak axis governs stability for both loads
        m = column(
            16,
            [Support(node=0, fixed=FIXED3)],
            loads=[NodalLoad(node=16, fz=-p_ax, **{load: H})],
        )
        r = NativeSolver().solve_second_order(m)[1]
        delta = getattr(r.displacements[16], ukey)
        assert delta == pytest.approx(beam_column_tip(H, p_ax, inertia), rel=2e-3)
        assert r.reactions[0].fz == pytest.approx(p_ax, rel=1e-9)
        moment = abs(r.reactions[0].my if ukey == "ux" else r.reactions[0].mx)
        assert moment == pytest.approx(H * L + p_ax * delta, rel=2e-3)


def test_p_delta_biaxial_axes_are_independent():
    p_ax = 0.5 * pcr(IY, 2.0)
    loads = [NodalLoad(node=16, fz=-p_ax, fx=1e3, fy=2e3)]
    both = NativeSolver().solve_second_order(
        column(16, [Support(node=0, fixed=FIXED3)], loads=loads)
    )[1]
    assert both.displacements[16].ux == pytest.approx(beam_column_tip(1e3, p_ax, IY), rel=2e-3)
    assert both.displacements[16].uy == pytest.approx(beam_column_tip(2e3, p_ax, IZ), rel=2e-3)


def test_p_delta_3d_without_axial_load_equals_linear():
    m = column(4, [Support(node=0, fixed=FIXED3)], loads=[NodalLoad(node=4, fx=1e3)])
    a = NativeSolver().solve_second_order(m)[1]
    b = solve(m)
    assert a.displacements[4].ux == pytest.approx(b.displacements[4].ux, rel=1e-12)


def test_p_delta_3d_beyond_critical_raises():
    p_ax = 1.2 * pcr(IY, 2.0)
    m = column(8, [Support(node=0, fixed=FIXED3)], loads=[NodalLoad(node=8, fz=-p_ax, fx=1e3)])
    with pytest.raises(FEMSolverError):
        NativeSolver().solve_second_order(m)


# ------------------------------------------------------------ 2D in 3D (lifted)
def planar_column_2d(ne, p_ax, h):
    nodes = tuple(Node(id=k, x=0.0, y=L * k / ne) for k in range(ne + 1))
    return FEMModel(
        nodes=nodes,
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A, inertia=IZ),),
        elements=tuple(
            Element(
                id=k,
                kind="beam",
                node_i=k,
                node_j=k + 1,
                section=1,
                material=1,
                end_rotational_stiffness=(None, 3e7) if k == ne - 1 else None,
            )
            for k in range(ne)
        ),
        supports=(Support(node=0, fixed=(Dof.UX, Dof.UY, Dof.RZ)),),
        load_cases=(LoadCase(id=1, nodal_loads=(NodalLoad(node=ne, fx=h, fy=-p_ax),)),),
    )


def lift(model2d):
    nodes = tuple(Node(id=n.id, x=n.x, y=n.y, z=0.0) for n in model2d.nodes)
    sec = Section(id=1, area=A, inertia=IZ, inertia_y=1.0e-3, torsion_constant=1.0e-3)
    out_of_plane = tuple(Support(node=n.id, fixed=(Dof.UZ, Dof.RX, Dof.RY)) for n in model2d.nodes)
    return model2d.model_copy(
        update={
            "nodes": nodes,
            "sections": (sec,),
            "supports": model2d.supports + out_of_plane,
        }
    )


def test_second_order_2d_equals_3d_lift_including_end_spring():
    m2 = planar_column_2d(8, 0.4 * pcr(IZ, 2.0), 2e3)
    m3 = FEMModel.model_validate(lift(m2).model_dump())
    a = NativeSolver().solve_second_order(m2)[1]
    b = NativeSolver().solve_second_order(m3)[1]
    for k in range(9):
        da, db = a.displacements[k], b.displacements[k]
        assert (db.ux, db.uy, db.rz) == pytest.approx((da.ux, da.uy, da.rz), rel=1e-8, abs=1e-14)
    for k in range(8):
        assert b.member_forces[k].N == pytest.approx(a.member_forces[k].N, rel=1e-8, abs=1e-6)
        assert b.member_forces[k].V == pytest.approx(a.member_forces[k].V, rel=1e-8, abs=1e-6)
        assert b.member_forces[k].M == pytest.approx(a.member_forces[k].M, rel=1e-8, abs=1e-6)
    assert b.reactions[0].mz == pytest.approx(a.reactions[0].mz, rel=1e-8)


def test_buckling_2d_equals_3d_lift():
    m2 = planar_column_2d(8, 1.0, 0.0)
    m3 = FEMModel.model_validate(lift(m2).model_dump())
    a = NativeSolver().buckling(m2, 1, n_modes=2).critical_factors
    b = NativeSolver().buckling(m3, 1, n_modes=2).critical_factors
    assert b == pytest.approx(a, rel=1e-8)


# --------------------------------------------------------- legacy 3D adapter
def legacy_cantilever_3d(nref=None):
    import metku.framefem as ff
    from metku.framefem.elements.ebbeam import EBBeam3D

    fem = ff.FrameFEM()
    n0, n1 = fem.add_node(0, 0, 0), fem.add_node(L, 0, 0)
    fem.add_section(ff.BeamSection(A, IY, IZ, J_STIFF))
    fem.add_material(E, NU, 7850.0)
    kw = {} if nref is None else {"nref": ff.FEMNode(-1, *nref)}
    fem.add_element(EBBeam3D(n0, n1, fem.sections[0], fem.materials[0], **kw))
    fem.add_support(1, 0, [0, 1, 2, 3, 4, 5])
    fem.add_load(ff.PointLoad(1, n1, [0, 1, -1, 0, 0, 0], 2e3))
    fem.add_load(ff.LineLoad(1, fem.elements[0], [0, 1], [-1e3, -1e3], "z", "local"))
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    return fem


def test_legacy_3d_framefem_snapshot_solves_like_the_model():
    from metku.framefem.adapter import model_from_framefem

    model = model_from_framefem(legacy_cantilever_3d())
    assert model.dimension == 3
    sec = model.sections[0]
    assert (sec.inertia, sec.inertia_y, sec.torsion_constant) == (IZ, IY, J_STIFF)
    assert FEMModel.model_validate_json(model.model_dump_json()) == model
    r = NativeSolver().solve_linear(model)[1]
    p, q = 2e3, 1e3
    assert r.displacements[1].uz == pytest.approx(
        -(p * L**3 / (3 * E * IY) + q * L**4 / (8 * E * IY)), rel=1e-9
    )
    assert r.displacements[1].uy == pytest.approx(p * L**3 / (3 * E * IZ), rel=1e-9)


def test_legacy_3d_reference_node_becomes_orientation():
    from metku.framefem.adapter import model_from_framefem

    # reference node on the +Y side: local z points to global +Y, local y to -Z
    model = model_from_framefem(legacy_cantilever_3d(nref=(0.0, 1.0, 0.0)))
    r = NativeSolver().solve_linear(model)[1]
    # the local-z line load acts along -Y and the point load's +Y force along local +z (both
    # resisted by I_y); the point load's -Z force acts along local +y (strong axis, I_z)
    assert r.displacements[1].uy == pytest.approx(
        (2e3 * L**3 / 3 - 1e3 * L**4 / 8) / (E * IY), rel=1e-9
    )
    assert r.displacements[1].uz == pytest.approx(-2e3 * L**3 / (3 * E * IZ), rel=1e-9)


def test_model_to_legacy_3d_is_not_supported():
    from metku.framefem.adapter import framefem_from_model

    m = column(2, [Support(node=0, fixed=FIXED3)])
    with pytest.raises(NotImplementedError, match="3D"):
        framefem_from_model(m, 1)
