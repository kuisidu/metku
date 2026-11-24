"""Classic 10-bar planar truss benchmark, solved with framefem ``Rod`` elements
and the generic optimization core (no frame2d / raami).

Reference: Haftka & Gurdal, "Elements of Structural Optimization", 3rd ed.,
Sec. 6.3 (10-bar truss, Fig. 6.3.1); also Schmit & Farshi (1974).
Data: bays 360 in, E = 1e4 ksi, rho = 0.1 lb/in^3, loads 100 kip downward at
nodes 2 and 4, |sigma| <= 25 ksi, |u| <= 2 in, A >= 0.1 in^2.
Published continuous optimum: W = 5060.85 lb with
A = [30.52, 0.1, 23.20, 15.22, 0.1, 0.551, 7.457, 21.04, 21.53, 0.1] in^2.
"""
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")

import metku.framefem as ff
from metku.framefem.elements.rod import Rod
from metku.optimization.constraints import NonLinearConstraint
from metku.optimization.objective import ObjectiveFunction
from metku.optimization.solvers import SLSQP
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variables import Variable

NODES = [(720, 360), (720, 0), (360, 360), (360, 0), (0, 360), (0, 0)]
ELEMENTS = [(5, 3), (3, 1), (6, 4), (4, 2), (3, 4), (1, 2), (5, 4), (6, 3), (3, 2), (4, 1)]
RHO = 0.1
PUBLISHED_AREAS = [30.52, 0.1, 23.20, 15.22, 0.1, 0.551, 7.457, 21.04, 21.53, 0.1]
PUBLISHED_WEIGHT = 5060.85


def analyse(areas):
    fem = ff.FrameFEM()
    fem.add_material(1e4, 0.3, RHO)
    for x, y in NODES:
        fem.add_node(x, y)
    for (a, b), area in zip(ELEMENTS, areas):
        sec = ff.Section(area)
        fem.add_section(sec)
        fem.add_element(Rod(fem.nodes[a - 1], fem.nodes[b - 1], sec, fem.materials[0]))
    fem.add_support(1, 4, [0, 1])
    fem.add_support(1, 5, [0, 1])
    fem.add_load(ff.PointLoad(1, fem.nodes[1], [0, -100.0, 0], 1.0))
    fem.add_load(ff.PointLoad(1, fem.nodes[3], [0, -100.0, 0], 1.0))
    fem.add_loadcase(1, 1)
    fem.nodal_dofs()
    fem.linear_statics(lcase=1, support_method="REM")
    stress = np.array([e.fint[1]["fx"][0] / a for e, a in zip(fem.elements, areas)])
    uy = np.array([n.u[1][1] for n in fem.nodes[:4]])
    lengths = np.array([e.length() for e in fem.elements])
    return stress, uy, lengths


LENGTHS = analyse([10.0] * 10)[2]


def weight(areas):
    return RHO * float(np.dot(areas, LENGTHS))


def test_member_lengths():
    assert LENGTHS[[0, 1, 2, 3, 5, 5]] == pytest.approx(360.0)
    assert LENGTHS[[4, 5]] == pytest.approx(360.0)
    assert LENGTHS[[6, 7, 8, 9]] == pytest.approx(360 * np.sqrt(2))


def test_published_optimum_weight():
    assert weight(PUBLISHED_AREAS) == pytest.approx(PUBLISHED_WEIGHT, rel=1e-4)


def test_fem_reproduces_published_optimum_state():
    """At the published optimum the 2-in displacement limit and the 25-ksi
    stress limit (members 1 and 5) are active."""
    stress, uy, _ = analyse(PUBLISHED_AREAS)
    assert np.min(uy) == pytest.approx(-2.0, abs=1e-3)
    assert np.max(np.abs(stress)) == pytest.approx(25.0, abs=1e-2)
    assert stress[4] == pytest.approx(25.0, abs=1e-2)


def test_statics_equilibrium_vertical():
    """Sum of the vertical reactions equals the applied 200 kip."""
    areas = [10.0] * 10
    stress, _, lengths = analyse(areas)
    force = stress * np.array(areas)
    # members 1 and 3 are horizontal chords; vertical reaction at the
    # support nodes comes from the diagonals 7, 8 (connected to nodes 5, 6)
    # and the verticals 2? -- check using the member-end connectivity.
    ry = 0.0
    for k, (a, b) in enumerate(ELEMENTS):
        for node in (a, b):
            if node in (5, 6):
                other = b if node == a else a
                dy = NODES[other - 1][1] - NODES[node - 1][1]
                ry += force[k] * dy / lengths[k]
    assert abs(ry) == pytest.approx(200.0, rel=1e-5)


@pytest.fixture(scope="module")
def optimized():
    p = OptimizationProblem("ten-bar")
    for i in range(10):
        p.add(Variable(f"A{i + 1}", lb=0.1, ub=40.0, value=10.0))
    p.add(ObjectiveFunction("W", lambda x: weight(x)))
    for i in range(10):
        p.add(NonLinearConstraint(
            (lambda i: lambda x: abs(analyse(x)[0][i]) - 25.0)(i), "<", f"stress{i + 1}"))
    p.add(NonLinearConstraint(lambda x: np.max(np.abs(analyse(x)[1])) - 2.0, "<", "disp"))
    s = SLSQP()
    s.solve(p, x0=np.full(10, 10.0), maxiter=300)
    return s


def test_slsqp_finds_published_ten_bar_optimum(optimized):
    assert optimized.best_f == pytest.approx(PUBLISHED_WEIGHT, rel=2e-3)
    assert np.asarray(optimized.best_x) == pytest.approx(PUBLISHED_AREAS, abs=0.1, rel=0.02)


def test_ten_bar_optimum_is_feasible(optimized):
    stress, uy, _ = analyse(optimized.best_x)
    assert np.max(np.abs(stress)) <= 25.0 + 1e-2
    assert np.max(np.abs(uy)) <= 2.0 + 1e-3
