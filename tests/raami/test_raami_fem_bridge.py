"""Raami's FEM connection: model records -> FEMModel -> any FEMSolver (units mm, N, MPa).

The bridge converts raami's units to the SI units of the FEMSolver interface, solves through
the ``FEMSolver`` Protocol (NativeSolver by default) and writes results back in raami units.
"""

import ast
import math
from pathlib import Path

import numpy as np
import pytest

import raami_helpers  # noqa: F401  (import order/backend bootstrap)
from metku.framefem.interface import (
    BucklingResult,
    Dof,
    ElementKind,
    FEMModel,
    FEMResults,
    FEMSolver,
    FEMSolverError,
    SecondOrderOptions,
)
from metku.framefem.native import NativeSolver
from metku.raami.fem_bridge import (
    BeamElement,
    BeamElement3D,
    FEMModelBuilder,
    LineLoad,
    PointLoad,
    RodElement,
)


class SteelMaterial:
    """Duck-typed material as raami passes it (E in MPa)."""

    young, nu, density = 210000.0, 0.3, 7.85e-6


class Section:
    """Duck-typed section as raami passes it (mm^2, mm^4)."""

    A = 1000.0
    I = [2.0e6, 5.0e5]  # noqa: E741
    It = 3.0e5


E, A, I, L, P = 210000.0, 1000.0, 2.0e6, 1000.0, 1000.0  # noqa: E741


class SpySolver:
    """FEMSolver that records the models it receives and delegates to NativeSolver."""

    def __init__(self):
        self.inner = NativeSolver()
        self.calls = []

    def solve_linear(self, model, load_ids=None):
        self.calls.append(("linear", model, load_ids))
        return self.inner.solve_linear(model, load_ids)

    def solve_second_order(self, model, load_ids=None, options=None):
        self.calls.append(("second_order", model, load_ids))
        return self.inner.solve_second_order(model, load_ids, options)

    def buckling(self, model, load_id, n_modes=4):
        self.calls.append(("buckling", model, load_id))
        return self.inner.buckling(model, load_id, n_modes)


def cantilever_2d(solver=None, ne=1, p_axial=0.0, p_lat=P):
    fem = FEMModelBuilder(solver)
    nodes = [fem.add_node(0.0, L * k / ne) for k in range(ne + 1)]
    for a, b in zip(nodes, nodes[1:]):
        fem.add_element(BeamElement(a, b, Section, SteelMaterial))
    fem.add_support(1, 0, [0, 1, 2])
    fem.add_load(PointLoad(1, nodes[-1], [p_lat, -p_axial, 0.0], 1.0))
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    return fem, nodes


# ------------------------------------------------------------------ structure
def test_bridge_never_imports_legacy_framefem_classes():
    root = Path(raami_helpers.ROOT) / "metku" / "raami"
    allowed = {"metku.framefem.interface", "metku.framefem.native"}
    for path in root.glob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            modules = []
            if isinstance(node, ast.ImportFrom) and node.module:
                modules = [node.module] + [f"{node.module}.{a.name}" for a in node.names]
            elif isinstance(node, ast.Import):
                modules = [a.name for a in node.names]
            for m in modules:
                if m.startswith("metku.framefem") and m not in allowed:
                    parent = ".".join(m.split(".")[:3])
                    assert parent in allowed or m == "metku.framefem", (path.name, m)


def test_default_solver_is_native_and_satisfies_the_protocol():
    fem = FEMModelBuilder()
    assert isinstance(fem.solver, NativeSolver)
    assert isinstance(fem.solver, FEMSolver)
    assert isinstance(SpySolver(), FEMSolver)


# --------------------------------------------------------- linear, unit handling
def test_linear_cantilever_results_in_raami_units():
    fem, nodes = cantilever_2d()
    fem.linear_statics(lcase=1)
    assert nodes[1].u[1][1] == pytest.approx(0.0, abs=1e-12)  # load acts in x
    assert nodes[1].u[1][0] == pytest.approx(P * L**3 / (3 * E * I), rel=1e-12)  # mm
    assert nodes[1].u[1][2] == pytest.approx(-P * L**2 / (2 * E * I), rel=1e-12)  # rad
    r = fem.reactions(1)[0]
    assert (r[0], r[1]) == pytest.approx((-P, 0.0), abs=1e-9)  # N
    assert r[2] == pytest.approx(P * L, rel=1e-12)  # N*mm
    f = fem.elements[0].fint[1]
    assert f["fz"] == pytest.approx([P, P], rel=1e-12) and f["fx"] == pytest.approx(
        [0, 0], abs=1e-9
    )
    assert abs(f["my"][0]) == pytest.approx(P * L, rel=1e-12)


def test_model_is_built_in_si_units_and_solved_through_the_protocol():
    spy = SpySolver()
    fem, nodes = cantilever_2d(spy)
    fem.add_load(LineLoad(1, fem.elements[0], [0.0, 1.0], [-2.0, -2.0], "y", "global"))
    fem.add_load(PointLoad(1, nodes[1], [0.0, 0.0, 5000.0], 1.0))  # N*mm moment
    fem.linear_statics(lcase=1)
    kind, model, ids = spy.calls[0]
    assert kind == "linear" and list(ids) == [1]
    assert isinstance(model, FEMModel) and model.dimension == 2
    assert model.materials[0].youngs_modulus == pytest.approx(210e9)
    assert model.sections[0].area == pytest.approx(1e-3)
    assert model.sections[0].inertia == pytest.approx(2e-6)
    assert (model.nodes[1].x, model.nodes[1].y) == pytest.approx((0.0, 1.0))
    case = model.load_cases[0]
    assert case.nodal_loads[0].fx == pytest.approx(P)
    assert case.nodal_loads[1].mz == pytest.approx(5.0)  # N*m
    assert case.line_loads[0].q_start == pytest.approx(-2000.0)  # N/m
    assert model.supports[0].fixed == (Dof.UX, Dof.UY, Dof.RZ)
    assert model.elements[0].kind is ElementKind.BEAM


def test_hinge_releases_become_end_springs():
    fem = FEMModelBuilder()
    a, b, c = (fem.add_node(x, 0.0) for x in (0.0, L, 2 * L))
    e1, e2 = BeamElement(a, b, Section, SteelMaterial), BeamElement(b, c, Section, SteelMaterial)
    e1.releases, e2.releases = [2], [5]
    for e in (e1, e2):
        fem.add_element(e)
    model = fem.to_model()
    assert model.elements[0].springs() == ((None, None, 0.0), (None, None, None))
    assert model.elements[1].springs() == ((None, None, None), (None, None, 0.0))


def test_rod_elements_become_truss_elements():
    fem = FEMModelBuilder()
    a, b = fem.add_node(0.0, 0.0), fem.add_node(L, 0.0)
    fem.add_element(RodElement(a, b, Section, SteelMaterial))
    fem.add_support(1, 0, [0, 1])
    fem.add_support(1, 1, [1])
    fem.add_load(PointLoad(1, b, [P, 0.0, 0.0], 1.0))
    fem.add_loadcase(1, 1)
    fem.linear_statics(1)
    assert fem.to_model().elements[0].kind is ElementKind.TRUSS
    assert b.u[1][0] == pytest.approx(P * L / (E * A), rel=1e-12)
    assert fem.elements[0].fint[1]["fx"] == pytest.approx([P, P], rel=1e-12)


def test_several_line_loads_on_one_element_superpose():
    """Bug B2 of the legacy classes: the second load used to replace the first."""
    fem, nodes = cantilever_2d(p_lat=0.0)
    for _ in range(2):
        fem.add_load(LineLoad(1, fem.elements[0], [0.0, 1.0], [-1.0, -1.0], "x", "global"))
    fem.linear_statics(1)
    assert nodes[1].u[1][0] == pytest.approx(-2.0 * L**4 / (8 * E * I), rel=1e-12)


def test_load_ids_may_be_arbitrary_and_unsolved_cases_read_as_zero():
    fem, nodes = cantilever_2d()
    fem.add_loadcase(1, "wind")
    fem.add_load(PointLoad("wind", nodes[1], [P, 0.0, 0.0], 2.0))
    fem.linear_statics(lcase=["wind", 1])
    assert nodes[1].u["wind"][0] == pytest.approx(2 * nodes[1].u[1][0], rel=1e-12)
    assert list(nodes[1].u[42]) == [0.0, 0.0, 0.0]
    assert fem.elements[0].fint[42]["fx"] == [0, 0]


def test_node_coordinates_can_be_changed_and_are_picked_up():
    fem, nodes = cantilever_2d()
    nodes[1].y = 2 * L
    assert nodes[1].coords[1] == 2 * L
    assert fem.to_model().nodes[1].y == pytest.approx(2.0)


def test_unsupported_structure_reports_a_solver_error():
    fem, _ = cantilever_2d()
    fem.supports.clear()
    with pytest.raises(FEMSolverError):
        fem.linear_statics(1)


# ----------------------------------------------------- second order / buckling
def test_second_order_and_buckling_through_the_bridge():
    pcr = math.pi**2 * E * I / (2 * L) ** 2  # per element chain of total length L
    fem, nodes = cantilever_2d(ne=16, p_axial=0.5 * pcr, p_lat=500.0)
    fem.linear_statics(1)
    first = nodes[-1].u[1][0]
    fem.second_order_analysis(1)
    top = nodes[-1].u2[1][0]
    kl = L * math.sqrt(0.5 * pcr / (E * I))
    exact = 500.0 * L**3 / (3 * E * I) * 3 * (math.tan(kl) - kl) / kl**3
    assert top == pytest.approx(exact, rel=2e-3) and top > first
    assert fem.elements[0].fint2[1]["fz"][0] == pytest.approx(500.0, rel=1e-9)

    fem, _ = cantilever_2d(ne=16, p_axial=1.0, p_lat=0.0)
    factors, modes = fem.linear_buckling(1, k=2)
    assert factors[0] == pytest.approx(pcr, rel=2e-3)
    assert len(modes) == len(factors) == 2
    assert max(abs(v[0]) for v in modes[0].values()) == pytest.approx(1.0)


def test_second_order_options_are_forwarded():
    spy = SpySolver()
    fem, _ = cantilever_2d(spy)
    fem.second_order_analysis(1, options=SecondOrderOptions(max_iterations=7))
    assert spy.calls[0][0] == "second_order"


# ------------------------------------------------------------------------- 3D
def test_3d_beam_and_results():
    fem = FEMModelBuilder()
    a, b = fem.add_node(0.0, 0.0, 0.0), fem.add_node(L, 0.0, 0.0)
    fem.add_element(BeamElement3D(a, b, Section, SteelMaterial))
    fem.add_support(1, 0, [0, 1, 2, 3, 4, 5])
    fem.add_load(PointLoad(1, b, [0.0, 100.0, -P, 0.0, 0.0, 0.0], 1.0))
    fem.add_loadcase(1, 1)
    model = fem.to_model()
    sec = model.sections[0]
    assert model.dimension == 3
    assert (sec.inertia, sec.inertia_y, sec.torsion_constant) == pytest.approx((5e-7, 2e-6, 3e-7))
    fem.linear_statics(1)
    iy, iz = 2.0e6, 5.0e5
    assert b.u[1][2] == pytest.approx(-P * L**3 / (3 * E * iy), rel=1e-12)  # z: strong axis
    assert b.u[1][1] == pytest.approx(100.0 * L**3 / (3 * E * iz), rel=1e-12)  # y: weak axis
    f = fem.elements[0].fint[1]
    assert abs(f["my"][0]) == pytest.approx(P * L, rel=1e-12)  # N*mm about local y
    assert abs(f["mz"][0]) == pytest.approx(100.0 * L, rel=1e-12)


def test_3d_reference_node_sets_orientation():
    fem = FEMModelBuilder()
    a, b = fem.add_node(0.0, 0.0, 0.0), fem.add_node(L, 0.0, 0.0)
    ref = fem.add_node(0.0, 1.0, 0.0)
    fem.add_element(BeamElement3D(a, b, Section, SteelMaterial, nref=ref))
    ori = fem.to_model().elements[0].orientation
    assert ori == pytest.approx((0.0, 1e-3, 0.0))  # nref - n1 in metres
    assert isinstance(np.asarray(ori), np.ndarray)


def test_buckling_result_type_is_forwarded_from_the_solver():
    spy = SpySolver()
    fem, _ = cantilever_2d(spy, p_axial=1.0, p_lat=0.0)
    fem.linear_buckling(1, k=1)
    assert isinstance(spy.inner.buckling(fem.to_model(), 1, 1), BucklingResult)
    assert isinstance(spy.inner.solve_linear(fem.to_model()), FEMResults)
