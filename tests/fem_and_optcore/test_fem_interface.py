"""Tests of the declarative FEM interface (``FEMModel`` in, typed results out).

Analytic references (SI units):

* Beam tables, e.g. Gere & Goodno, Mechanics of Materials, App. G.
* Euler buckling: P_cr = pi^2 E I / (K L)^2, K = 2 (cantilever), 1 (pinned),
  ~0.699 (fixed-pinned) (https://en.wikipedia.org/wiki/Buckling).
* P-delta: cantilever column with axial P and tip load H,
  delta = H L^3 / (3 E I) * 3 (tan(kL) - kL) / (kL)^3, k = sqrt(P / E I)
  (Timoshenko & Gere, Theory of Elastic Stability, beam-column tables).
"""

import ast
import math
from pathlib import Path

import pytest
from pydantic import ValidationError

import metku.framefem as ff
from metku.framefem import interface as api
from metku.framefem.adapter import framefem_from_model, model_from_framefem
from metku.framefem.elements.ebbeam import EBBeam
from metku.framefem.interface import (
    AnalysisType,
    BucklingResult,
    CombinationTerm,
    Displacement,
    Dof,
    Element,
    ElementKind,
    FEMModel,
    FEMResults,
    FEMSolver,
    FEMSolverError,
    LineLoad,
    LoadCase,
    LoadCombination,
    LoadResult,
    Material,
    MemberForces,
    NodalLoad,
    Node,
    Reaction,
    Section,
    SecondOrderOptions,
    Support,
)
from metku.framefem.native import NativeSolver

E = 210e9
A = 1.0e-2
I = 2.0e-5  # noqa: E741
L = 4.0
P = 10e3
Q = 5e3  # N/m

FIXED = (Dof.UX, Dof.UY, Dof.RZ)


def beam_line(
    ne=1,
    supports=(),
    nodal=(),
    lines=(),
    kind=ElementKind.BEAM,
    springs=None,
    axis="x",
    length=L,
    cases=None,
    combos=(),
):
    """Straight member split into ``ne`` elements, nodes 0..ne, case id 1 by default."""
    nodes = []
    for k in range(ne + 1):
        s = length * k / ne
        nodes.append(Node(id=k, x=s if axis == "x" else 0.0, y=s if axis == "y" else 0.0))
    elements = [
        Element(
            id=k,
            kind=kind,
            node_i=k,
            node_j=k + 1,
            section=1,
            material=1,
            end_rotational_stiffness=springs,
        )
        for k in range(ne)
    ]
    if cases is None:
        cases = (
            LoadCase(
                id=1,
                nodal_loads=tuple(nodal),
                line_loads=tuple(LineLoad(element=k, **ll) for k in range(ne) for ll in lines),
            ),
        )
    return FEMModel(
        nodes=tuple(nodes),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A, inertia=I),),
        elements=tuple(elements),
        supports=tuple(supports),
        load_cases=tuple(cases),
        combinations=tuple(combos),
    )


def cantilever(ne=1, **kw):
    return beam_line(ne, supports=(Support(node=0, fixed=FIXED),), **kw)


# ----------------------------------------------------------------- fake backend
class ClosedFormCantileverSolver:
    """Minimal backend: only a single fixed-free beam with a tip load, closed form.

    It exists to prove that anything implementing the Protocol can be swapped in.
    """

    def solve_linear(self, model, load_ids=None):
        (el,) = model.elements
        (case,) = model.load_cases
        (nl,) = case.nodal_loads
        mat, sec = model.materials[0], model.sections[0]
        n1, n2 = model.nodes
        length = math.hypot(n2.x - n1.x, n2.y - n1.y)
        EI = mat.youngs_modulus * sec.inertia
        uy = nl.fy * length**3 / (3 * EI)
        rz = nl.fy * length**2 / (2 * EI)
        res = LoadResult(
            load_id=case.id,
            displacements={n1.id: Displacement(), n2.id: Displacement(uy=uy, rz=rz)},
            reactions={n1.id: Reaction(fy=-nl.fy, mz=-nl.fy * length)},
            member_forces={
                el.id: MemberForces(N=(0.0, 0.0), V=(-nl.fy, -nl.fy), M=(nl.fy * length, 0.0))
            },
        )
        return FEMResults(analysis=AnalysisType.LINEAR, results={case.id: res})

    def solve_second_order(self, model, load_ids=None, options=None):
        raise FEMSolverError("not supported")

    def buckling(self, model, load_id, n_modes=4):
        raise FEMSolverError("not supported")


def check_cantilever_tip_load(solver):
    """Contract test every backend must pass."""
    model = cantilever(nodal=[NodalLoad(node=1, fy=-P)])
    res = solver.solve_linear(model)[1]
    assert res.displacements[1].uy == pytest.approx(-P * L**3 / (3 * E * I), rel=1e-9)
    assert res.displacements[1].rz == pytest.approx(-P * L**2 / (2 * E * I), rel=1e-9)
    assert res.reactions[0].fy == pytest.approx(P, rel=1e-9)
    assert res.reactions[0].mz == pytest.approx(P * L, rel=1e-9)
    assert res.member_forces[0].M[0] == pytest.approx(-P * L, rel=1e-9)  # hogging at the root


@pytest.mark.parametrize(
    "solver", [NativeSolver(), ClosedFormCantileverSolver()], ids=["native", "fake"]
)
def test_backends_satisfy_protocol_and_contract(solver):
    assert isinstance(solver, FEMSolver)
    check_cantilever_tip_load(solver)


def test_protocol_has_no_mutation_api():
    public = {n for n in vars(FEMSolver) if not n.startswith("_")}
    assert public == {"solve_linear", "solve_second_order", "buckling"}


def test_interface_imports_no_backend():
    src = Path(api.__file__).read_text()
    imported = [n.module or "" for n in ast.walk(ast.parse(src)) if isinstance(n, ast.ImportFrom)]
    assert not [m for m in imported if "framefem" in m or "native" in m or "openseespy" in m]


# --------------------------------------------------------------- linear benchmarks
def test_cantilever_udl_global_y():
    res = NativeSolver().solve_linear(cantilever(2, lines=[dict(q_start=-Q, q_end=-Q)]))[1]
    assert res.displacements[2].uy == pytest.approx(-Q * L**4 / (8 * E * I), rel=1e-9)
    assert res.reactions[0].fy == pytest.approx(Q * L, rel=1e-9)
    assert res.reactions[0].mz == pytest.approx(Q * L**2 / 2, rel=1e-9)


def test_fixed_fixed_beam_udl_end_moments_and_midspan():
    model = beam_line(
        2,
        supports=(Support(node=0, fixed=FIXED), Support(node=2, fixed=FIXED)),
        lines=[dict(q_start=-Q, q_end=-Q)],
    )
    res = NativeSolver().solve_linear(model)[1]
    assert res.displacements[1].uy == pytest.approx(-Q * L**4 / (384 * E * I), rel=1e-9)
    assert res.reactions[0].mz == pytest.approx(Q * L**2 / 12, rel=1e-9)
    assert res.reactions[2].mz == pytest.approx(-Q * L**2 / 12, rel=1e-9)
    assert res.member_forces[0].M[0] == pytest.approx(-Q * L**2 / 12, rel=1e-9)
    assert res.member_forces[1].M[1] == pytest.approx(-Q * L**2 / 12, rel=1e-9)


def test_several_line_loads_on_one_element_superpose():
    both = cantilever(1, lines=[dict(q_start=-Q, q_end=-Q), dict(q_start=-Q, q_end=-Q)])
    single = cantilever(1, lines=[dict(q_start=-2 * Q, q_end=-2 * Q)])
    a = NativeSolver().solve_linear(both)[1]
    b = NativeSolver().solve_linear(single)[1]
    assert a.displacements[1].uy == pytest.approx(b.displacements[1].uy, rel=1e-12)
    assert a.member_forces[0].M[0] == pytest.approx(b.member_forces[0].M[0], rel=1e-12)


def test_local_axial_and_triangular_line_loads():
    axial = cantilever(1, lines=[dict(q_start=Q, q_end=Q, direction="x", coords="local")])
    r = NativeSolver().solve_linear(axial)[1]
    assert r.displacements[1].ux == pytest.approx(Q * L**2 / (2 * E * A), rel=1e-9)
    assert r.member_forces[0].N[0] == pytest.approx(Q * L, rel=1e-9)
    tri = cantilever(1, lines=[dict(q_start=0.0, q_end=-Q, direction="y", coords="local")])
    r = NativeSolver().solve_linear(tri)[1]
    assert r.reactions[0].fy == pytest.approx(0.5 * Q * L, rel=1e-9)
    assert r.reactions[0].mz == pytest.approx(Q * L**2 / 3, rel=1e-9)


def test_inclined_member_global_load_equilibrium():
    nodes = (Node(id=0, x=0, y=0), Node(id=1, x=3, y=4))
    model = FEMModel(
        nodes=nodes,
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A, inertia=I),),
        elements=(Element(id=0, kind="beam", node_i=0, node_j=1, section=1, material=1),),
        supports=(Support(node=0, fixed=FIXED),),
        load_cases=(LoadCase(id=1, nodal_loads=(NodalLoad(node=1, fx=7e3, fy=-9e3, mz=2e3),)),),
    )
    res = NativeSolver().solve_linear(model)[1]
    rx = res.reactions[0]
    assert (rx.fx, rx.fy) == pytest.approx((-7e3, 9e3), rel=1e-9)
    # moment equilibrium about the root: mz + M_load + x*Fy - y*Fx = 0
    assert rx.mz + 2e3 + 3 * (-9e3) - 4 * 7e3 == pytest.approx(0.0, abs=1e-6)


def test_two_bar_truss():
    h, half = 3.0, 4.0
    model = FEMModel(
        nodes=(Node(id=0, x=0, y=0), Node(id=1, x=2 * half, y=0), Node(id=2, x=half, y=h)),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A),),
        elements=(
            Element(id=0, kind="truss", node_i=0, node_j=2, section=1, material=1),
            Element(id=1, kind="truss", node_i=1, node_j=2, section=1, material=1),
        ),
        supports=(Support(node=0, fixed=(Dof.UX, Dof.UY)), Support(node=1, fixed=(Dof.UX, Dof.UY))),
        load_cases=(LoadCase(id=1, nodal_loads=(NodalLoad(node=2, fy=-P),)),),
    )
    res = NativeSolver().solve_linear(model)[1]
    sin_a = h / math.hypot(half, h)
    assert res.member_forces[0].N[0] == pytest.approx(-P / (2 * sin_a), rel=1e-9)
    assert res.member_forces[1].N[1] == pytest.approx(-P / (2 * sin_a), rel=1e-9)
    assert res.reactions[0].fy == pytest.approx(P / 2, rel=1e-9)
    assert res.reactions[0].fx + res.reactions[1].fx == pytest.approx(0.0, abs=1e-6)
    assert res.reactions[0].fx == pytest.approx(P * half / (2 * h), rel=1e-9)
    assert res.displacements[2].uy < 0


def test_semi_rigid_root_spring_cantilever():
    k = 5e6
    model = cantilever(1, springs=(k, None), nodal=[NodalLoad(node=1, fy=-P)])
    res = NativeSolver().solve_linear(model)[1]
    expected = -(P * L**3 / (3 * E * I) + P * L**2 / k)
    assert res.displacements[1].uy == pytest.approx(expected, rel=1e-9)


def test_hinged_end_beam_has_zero_end_moment():
    model = beam_line(
        1,
        supports=(Support(node=0, fixed=FIXED), Support(node=1, fixed=(Dof.UY,))),
        springs=(None, 0.0),
        lines=[dict(q_start=-Q, q_end=-Q)],
    )
    res = NativeSolver().solve_linear(model)[1]
    assert res.member_forces[0].M[1] == pytest.approx(0.0, abs=1e-6)
    assert res.reactions[0].mz == pytest.approx(Q * L**2 / 8, rel=1e-9)  # propped cantilever
    assert res.reactions[1].fy == pytest.approx(3 * Q * L / 8, rel=1e-9)


def test_load_combination_is_factored_superposition():
    cases = (
        LoadCase(id=1, nodal_loads=(NodalLoad(node=1, fy=-P),)),
        LoadCase(id=2, nodal_loads=(NodalLoad(node=1, fx=P),)),
    )
    combo = LoadCombination(
        id=10,
        terms=(CombinationTerm(load_case=1, factor=1.35), CombinationTerm(load_case=2, factor=0.5)),
    )
    res = NativeSolver().solve_linear(cantilever(1, cases=cases, combos=(combo,)))
    assert set(res.results) == {1, 2, 10}
    expect = 1.35 * res[1].displacements[1].uy + 0.5 * res[2].displacements[1].uy
    assert res[10].displacements[1].uy == pytest.approx(expect, rel=1e-12)
    expect = 1.35 * res[1].member_forces[0].M[0] + 0.5 * res[2].member_forces[0].M[0]
    assert res[10].member_forces[0].M[0] == pytest.approx(expect, rel=1e-12)


def test_load_ids_subset():
    cases = (
        LoadCase(id=1, nodal_loads=(NodalLoad(node=1, fy=-P),)),
        LoadCase(id=2, nodal_loads=(NodalLoad(node=1, fx=P),)),
    )
    res = NativeSolver().solve_linear(cantilever(1, cases=cases), load_ids=[2])
    assert set(res.results) == {2}
    with pytest.raises(FEMSolverError):
        NativeSolver().solve_linear(cantilever(1, cases=cases), load_ids=[99])


def test_unsupported_structure_raises():
    model = beam_line(1, supports=(), nodal=[NodalLoad(node=1, fy=-P)])
    with pytest.raises(FEMSolverError):
        NativeSolver().solve_linear(model)


# ------------------------------------------------------------------ second order
def column(ne=16, P_axial=0.0, H=1e3):
    return cantilever(ne, axis="y", nodal=[NodalLoad(node=ne, fx=H, fy=-P_axial)])


@pytest.mark.parametrize("ratio", [0.2, 0.5, 0.8])
def test_p_delta_cantilever_column_matches_beam_column_theory(ratio):
    pcr = math.pi**2 * E * I / (4 * L**2)
    Pax, H = ratio * pcr, 1e3
    res = NativeSolver().solve_second_order(column(16, Pax, H))
    assert res.analysis is AnalysisType.SECOND_ORDER
    r = res[1]
    kL = L * math.sqrt(Pax / (E * I))
    delta = H * L**3 / (3 * E * I) * 3 * (math.tan(kL) - kL) / kL**3
    top = r.displacements[16]
    assert -top.ux == pytest.approx(-delta, rel=2e-3)  # load +x on a y-column: ux = delta
    first = NativeSolver().solve_linear(column(16, Pax, H))[1].displacements[16].ux
    assert top.ux > first
    assert top.ux / first == pytest.approx(delta / (H * L**3 / (3 * E * I)), rel=2e-3)
    # root moment includes the P-delta part: M = H L + P delta
    assert abs(r.reactions[0].mz) == pytest.approx(H * L + Pax * top.ux, rel=2e-3)
    assert r.reactions[0].fy == pytest.approx(Pax, rel=1e-9)


def test_p_delta_without_axial_load_equals_linear():
    a = NativeSolver().solve_second_order(column(4, 0.0, 1e3))[1]
    b = NativeSolver().solve_linear(column(4, 0.0, 1e3))[1]
    assert a.displacements[4].ux == pytest.approx(b.displacements[4].ux, rel=1e-12)


def test_p_delta_beyond_critical_load_raises():
    pcr = math.pi**2 * E * I / (4 * L**2)
    with pytest.raises(FEMSolverError):
        NativeSolver().solve_second_order(column(8, 1.2 * pcr, 1e3))


def test_second_order_options_limit_iterations():
    pcr = math.pi**2 * E * I / (4 * L**2)
    with pytest.raises(FEMSolverError):
        NativeSolver().solve_second_order(
            column(8, 0.95 * pcr, 1e3),
            options=SecondOrderOptions(max_iterations=1, tolerance=1e-14),
        )


# ----------------------------------------------------------------------- buckling
@pytest.mark.parametrize(
    "supports, k_eff",
    [
        ((Support(node=0, fixed=FIXED),), 2.0),
        ((Support(node=0, fixed=(Dof.UX, Dof.UY)), Support(node=8, fixed=(Dof.UX,))), 1.0),
        ((Support(node=0, fixed=FIXED), Support(node=8, fixed=(Dof.UX,))), 0.69922),
    ],
    ids=["cantilever", "pinned-pinned", "fixed-pinned"],
)
def test_euler_buckling_factors(supports, k_eff):
    nodal = [NodalLoad(node=8, fy=-1.0)]
    model = beam_line(8, supports=supports, nodal=nodal, axis="y")
    out = NativeSolver().buckling(model, load_id=1, n_modes=2)
    assert isinstance(out, BucklingResult)
    pcr = math.pi**2 * E * I / (k_eff * L) ** 2
    assert out.critical_factors[0] == pytest.approx(pcr, rel=2e-3)
    assert out.critical_factors == tuple(sorted(out.critical_factors))
    assert len(out.modes) == len(out.critical_factors) == 2
    peak = max(max(abs(d.ux), abs(d.uy)) for d in out.modes[0].values())
    assert peak == pytest.approx(1.0)


def test_buckling_tension_only_has_no_modes():
    model = cantilever(4, axis="y", nodal=[NodalLoad(node=4, fy=+P)])
    out = NativeSolver().buckling(model, 1)
    assert out.critical_factors == () and out.modes == ()


# ------------------------------------------------------------ validation and JSON
def test_model_is_immutable():
    model = cantilever(1)
    with pytest.raises(ValidationError):
        model.nodes[0].x = 5.0


@pytest.mark.parametrize(
    "mutate",
    [
        lambda m: m.model_copy(update={"nodes": m.nodes + (m.nodes[0],)}),
        lambda m: m.model_copy(update={"supports": (Support(node=99, fixed=FIXED),)}),
        lambda m: m.model_copy(
            update={"elements": (m.elements[0].model_copy(update={"section": 9}),)}
        ),
        lambda m: m.model_copy(
            update={
                "combinations": (
                    LoadCombination(id=1, terms=(CombinationTerm(load_case=1, factor=1.0),)),
                )
            }
        ),
        lambda m: m.model_copy(
            update={
                "combinations": (
                    LoadCombination(id=5, terms=(CombinationTerm(load_case=7, factor=1.0),)),
                )
            }
        ),
    ],
)
def test_invalid_models_rejected(mutate):
    bad = mutate(cantilever(1, nodal=[NodalLoad(node=1, fy=-1.0)]))
    with pytest.raises(ValidationError):
        FEMModel.model_validate(bad.model_dump())


def test_line_load_on_truss_rejected():
    with pytest.raises(ValidationError):
        beam_line(
            1,
            kind=ElementKind.TRUSS,
            lines=[dict(q_start=1.0, q_end=1.0)],
            supports=(Support(node=0, fixed=FIXED),),
        )


def test_model_and_results_json_round_trip():
    model = cantilever(
        2,
        nodal=[NodalLoad(node=2, fy=-P)],
        springs=(1e6, None),
        lines=[dict(q_start=-Q, q_end=-Q, direction="y", coords="local")],
    )
    assert FEMModel.model_validate_json(model.model_dump_json()) == model
    results = NativeSolver().solve_linear(model)
    assert FEMResults.model_validate_json(results.model_dump_json()) == results
    b = NativeSolver().buckling(cantilever(2, nodal=[NodalLoad(node=2, fy=-1.0)], axis="y"), 1, 2)
    assert BucklingResult.model_validate_json(b.model_dump_json()) == b
    assert model.metku_version


# ------------------------------------------------------------------ legacy adapter
def legacy_portal():
    """Legacy FrameFEM portal frame in SI units: fixed bases, vertical + horizontal loads."""
    fem = ff.FrameFEM()
    fem.add_section(ff.BeamSection(A, I))
    fem.add_material(E, 0.3, 7850.0)
    for x, y in [(0, 0), (0, 3), (5, 3), (5, 0)]:
        fem.add_node(x, y)
    for i, j in [(0, 1), (1, 2), (3, 2)]:
        fem.add_element(EBBeam(fem.nodes[i], fem.nodes[j], fem.sections[0], fem.materials[0]))
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_support(1, 3, [0, 1, 2])
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [1, 0, 0], 8e3))
    fem.add_load(ff.LineLoad(1, fem.elements[1], [0, 1], [-Q, -Q], "y"))
    fem.add_loadcase(supp_id=1, load_id=1)
    fem.nodal_dofs()
    return fem


def test_legacy_framefem_adapter_matches_legacy_results():
    fem = legacy_portal()
    model = model_from_framefem(fem)
    assert FEMModel.model_validate_json(model.model_dump_json()) == model
    assert [e.kind for e in model.elements] == [ElementKind.BEAM] * 3
    new = NativeSolver().solve_linear(model)[1]
    fem.linear_statics(lcase=1, support_method="REM")
    for i, node in enumerate(fem.nodes):
        d = new.displacements[i]
        assert (d.ux, d.uy, d.rz) == pytest.approx(tuple(node.u[1]), rel=1e-8, abs=1e-14)
    for i, el in enumerate(fem.elements):
        f = el.fint[1]
        mf = new.member_forces[i]
        assert mf.N == pytest.approx(tuple(f["fx"]), rel=1e-8, abs=1e-6)
        assert mf.V == pytest.approx(tuple(f["fz"]), rel=1e-8, abs=1e-6)
        assert mf.M == pytest.approx(tuple(f["my"]), rel=1e-8, abs=1e-6)
    assert sum(r.fx for r in new.reactions.values()) == pytest.approx(-8e3, rel=1e-9)
    assert sum(r.fy for r in new.reactions.values()) == pytest.approx(Q * 5.0, rel=1e-9)


def test_model_to_legacy_framefem_round_trip():
    model = model_from_framefem(legacy_portal())
    fem, node_index = framefem_from_model(model, load_id=1)
    fem.linear_statics(lcase=1, support_method="REM")
    new = NativeSolver().solve_linear(model)[1]
    for nid, idx in node_index.items():
        assert new.displacements[nid].ux == pytest.approx(
            fem.nodes[idx].u[1][0], rel=1e-8, abs=1e-14
        )


def test_adapter_rejects_partial_line_loads():
    fem = legacy_portal()
    fem.add_load(ff.LineLoad(1, fem.elements[0], [0.2, 0.6], [-1.0, -1.0], "y"))
    with pytest.raises(ValueError):
        model_from_framefem(fem)
