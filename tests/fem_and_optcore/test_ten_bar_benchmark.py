"""Classic 10-bar planar truss benchmark, solved with ``NativeSolver`` truss elements
and the generic optimization core (no frame2d / raami).

Reference: Haftka & Gurdal, "Elements of Structural Optimization", 3rd ed.,
Sec. 6.3 (10-bar truss, Fig. 6.3.1); also Schmit & Farshi (1974).
Data: bays 360 in, E = 1e4 ksi, rho = 0.1 lb/in^3, loads 100 kip downward at
nodes 2 and 4, |sigma| <= 25 ksi, |u| <= 2 in, A >= 0.1 in^2.
Published continuous optimum: W = 5060.85 lb with
A = [30.52, 0.1, 23.20, 15.22, 0.1, 0.551, 7.457, 21.04, 21.53, 0.1] in^2.
"""

import functools
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")

from metku.framefem.interface import (
    Dof,
    Element,
    FEMModel,
    LoadCase,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)
from metku.framefem.native import NativeSolver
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
    model = FEMModel(
        nodes=tuple(Node(id=k, x=x, y=y) for k, (x, y) in enumerate(NODES)),
        materials=(Material(id=1, youngs_modulus=1e4),),
        sections=tuple(Section(id=k, area=a) for k, a in enumerate(areas)),
        elements=tuple(
            Element(id=k, kind="truss", node_i=a - 1, node_j=b - 1, section=k, material=1)
            for k, (a, b) in enumerate(ELEMENTS)
        ),
        supports=tuple(Support(node=n, fixed=(Dof.UX, Dof.UY)) for n in (4, 5)),
        load_cases=(
            LoadCase(
                id=1, nodal_loads=(NodalLoad(node=1, fy=-100.0), NodalLoad(node=3, fy=-100.0))
            ),
        ),
    )
    res = NativeSolver().solve_linear(model)[1]
    stress = np.array([res.member_forces[k].N[0] / a for k, a in enumerate(areas)])
    uy = np.array([res.displacements[k].uy for k in range(4)])
    lengths = np.array(
        [
            np.hypot(NODES[a - 1][0] - NODES[b - 1][0], NODES[a - 1][1] - NODES[b - 1][1])
            for a, b in ELEMENTS
        ]
    )
    return stress, uy, lengths


LENGTHS = analyse([10.0] * 10)[2]


@functools.lru_cache(maxsize=8192)
def _analyse_cached(areas):
    return analyse(list(areas))


def analyse_cached(areas):
    """One FEM analysis per design for the 11 constraints that share it."""
    return _analyse_cached(tuple(float(a) for a in areas))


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


def ten_bar_problem(smooth=False):
    """``smooth=True`` writes |sigma| <= 25 and |u| <= 2 as pairs of smooth inequalities, which
    sequential linear programming needs (the absolute value has kinks at the optimum)."""
    p = OptimizationProblem("ten-bar")
    for i in range(10):
        p.add(Variable(f"A{i + 1}", lb=0.1, ub=40.0, value=10.0))
    p.add(ObjectiveFunction("W", lambda x: weight(x)))
    if smooth:
        for i in range(10):
            for sign in (1.0, -1.0):
                p.add(
                    NonLinearConstraint(
                        (lambda i, s: lambda x: s * analyse_cached(x)[0][i] - 25.0)(i, sign),
                        "<",
                        f"stress{i + 1}{'+' if sign > 0 else '-'}",
                    )
                )
        for node in range(4):
            for sign in (1.0, -1.0):
                p.add(
                    NonLinearConstraint(
                        (lambda n, s: lambda x: s * analyse_cached(x)[1][n] - 2.0)(node, sign),
                        "<",
                        f"uy{node + 1}{'+' if sign > 0 else '-'}",
                    )
                )
        return p
    for i in range(10):
        p.add(
            NonLinearConstraint(
                (lambda i: lambda x: abs(analyse_cached(x)[0][i]) - 25.0)(i), "<", f"stress{i + 1}"
            )
        )
    p.add(NonLinearConstraint(lambda x: np.max(np.abs(analyse_cached(x)[1])) - 2.0, "<", "disp"))
    return p


@pytest.fixture(scope="module")
def optimized():
    s = SLSQP()
    s.solve(ten_bar_problem(), x0=np.full(10, 10.0), maxiter=300)
    return s


def test_slp_with_finite_difference_provider_solves_ten_bar():
    """SLP gets its derivatives from the injected provider (finite differences of the FEM
    analysis, no framework in the loop) and ends at a ten-bar optimum: the published one
    (5060.85 lb) or the neighbouring true local optimum at 5076.6 lb (A6 at its lower bound)."""
    from metku.optimization.solvers import SLP

    solver = SLP(move_limits=(0.1, 0.1), gamma=0.0)
    res = solver.solve(ten_bar_problem(smooth=True), x0=np.full(10, 10.0), maxiter=100, seed=0)
    stress, uy, _ = analyse(res.x)
    assert np.max(np.abs(stress)) <= 25.0 + 0.05 and np.max(np.abs(uy)) <= 2.0 + 1e-2
    assert res.f == pytest.approx(PUBLISHED_WEIGHT, rel=5e-3)
    assert res.n_iter < 100


def test_slsqp_finds_published_ten_bar_optimum(optimized):
    assert optimized.best_f == pytest.approx(PUBLISHED_WEIGHT, rel=2e-3)
    assert np.asarray(optimized.best_x) == pytest.approx(PUBLISHED_AREAS, abs=0.1, rel=0.02)


def test_ten_bar_optimum_is_feasible(optimized):
    stress, uy, _ = analyse(optimized.best_x)
    assert np.max(np.abs(stress)) <= 25.0 + 1e-2
    assert np.max(np.abs(uy)) <= 2.0 + 1e-3
