"""SLP, MISLP, GA and VNS on small analytic problems with known optima.

Every problem is solved with fixed seeds; discrete optima are checked against brute-force
enumeration, continuous ones against the closed-form solution.

Reference problems
------------------
* ``circle``: min (x-3)^2 + (y-2)^2  s.t. x^2 + y^2 <= 4. KKT point on the circle,
  x* = 2 (3, 2) / sqrt(13), f* = (sqrt(13) - 2)^2.
* ``quadratic``: min x^2 + y^2  s.t. x + y >= 1; x* = (0.5, 0.5), f* = 0.5.
* ``sections``: choose two catalogue areas A1, A2 minimising A1 + 2 A2 under the stiffness
  limit 4/A1 + 4/A2 <= 3 (a truss-like toy); optimum by enumeration.
* ``integers``: min (x - 2.6)^2 + (y - 1.2)^2  s.t. x + y >= 4 with integer x, y in 0..5.
* ``mixed``: min (x - 1.4)^2 + (y - 0.6)^2 with continuous x and integer y: x* = 1.4, y* = 1.
* knapsack: 0-1 knapsack of the benchmark module, f* = -22.
"""
import itertools
import math

import numpy as np
import pytest

from metku.optimization.benchmarks import (arora_lp_problem, knapsack_problem,
                                           quadratic_problem)
from metku.optimization.constraints import LinearConstraint, NonLinearConstraint
from metku.optimization.gradient import AnalyticGradient, FiniteDifference
from metku.optimization.objective import ObjectiveFunction
from metku.optimization.solvers import DiscreteVNS, GA, MISLP, SLP, VNS
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variables import (DiscreteVariable, IndexVariable, IntegerVariable,
                                          Variable)

CATALOGUE = [1.0, 2.0, 3.0, 4.0, 6.0]


def circle(analytic=False):
    p = OptimizationProblem("circle")
    p.add(Variable("x", lb=-5, ub=5, value=0.0))
    p.add(Variable("y", lb=-5, ub=5, value=0.0))
    p.add(ObjectiveFunction("f", lambda v: (v[0] - 3) ** 2 + (v[1] - 2) ** 2))
    kw = {"grad": lambda v: np.array([2 * v[0], 2 * v[1]])} if analytic else {}
    p.add(NonLinearConstraint(lambda v: v[0] ** 2 + v[1] ** 2 - 4, "<", "disc", **kw))
    if analytic:
        p.grad = lambda v: np.array([2 * (v[0] - 3), 2 * (v[1] - 2)])
    return p


CIRCLE_F = (math.sqrt(13) - 2) ** 2
CIRCLE_X = 2 * np.array([3, 2]) / math.sqrt(13)


def sections():
    p = OptimizationProblem("sections")
    p.add(DiscreteVariable("a1", values=CATALOGUE, value=6.0))
    p.add(DiscreteVariable("a2", values=CATALOGUE, value=6.0))
    p.add(ObjectiveFunction("f", lambda v: v[0] + 2 * v[1]))
    p.add(NonLinearConstraint(lambda v: 4 / v[0] + 4 / v[1] - 3, "<", "stiffness"))
    return p


SECTIONS_BEST = min((a + 2 * b, (a, b)) for a, b in itertools.product(CATALOGUE, CATALOGUE)
                    if 4 / a + 4 / b <= 3)


def integers():
    p = OptimizationProblem("integers")
    p.add(IntegerVariable("x", lb=0, ub=5, value=5))
    p.add(IntegerVariable("y", lb=0, ub=5, value=5))
    p.add(ObjectiveFunction("f", lambda v: (v[0] - 2.6) ** 2 + (v[1] - 1.2) ** 2))
    p.add(LinearConstraint([1, 1], 4.0, ">", "sum"))
    return p


INTEGERS_BEST = min(((x - 2.6) ** 2 + (y - 1.2) ** 2, (x, y))
                    for x, y in itertools.product(range(6), range(6)) if x + y >= 4)


def mixed():
    p = OptimizationProblem("mixed")
    p.add(Variable("x", lb=0, ub=4, value=3.0))
    p.add(IntegerVariable("y", lb=0, ub=4, value=4))
    p.add(ObjectiveFunction("f", lambda v: (v[0] - 1.4) ** 2 + (v[1] - 0.6) ** 2))
    return p


# ---------------------------------------------------------------------------------------- SLP
def test_slp_circle_finds_the_kkt_point():
    r = SLP().solve(circle(), x0=[0.0, 0.0], maxiter=200, seed=0)
    assert r.feasible and r.f == pytest.approx(CIRCLE_F, abs=1e-4)
    assert r.x == pytest.approx(CIRCLE_X, abs=1e-2)


def test_slp_respects_greater_than_constraints():
    r = SLP().solve(quadratic_problem(), x0=[2.0, 2.0], maxiter=100)
    assert r.feasible and r.f == pytest.approx(0.5, abs=1e-4)
    assert r.x == pytest.approx([0.5, 0.5], abs=1e-3)
    assert r.x.sum() >= 1 - 1e-4


def test_slp_lp_reaches_the_vertex_in_a_few_iterations():
    r = SLP().solve(arora_lp_problem(), x0=[0.0, 0.0], maxiter=50)
    assert r.f == pytest.approx(-8800.0) and r.x == pytest.approx([4.0, 12.0])
    assert r.n_iter <= 5


def test_slp_recovers_from_an_infeasible_start():
    r = SLP().solve(circle(), x0=[5.0, 5.0], maxiter=200)
    assert r.feasible and r.f == pytest.approx(CIRCLE_F, abs=1e-3)


@pytest.mark.parametrize("gradient", ["forward", "central", AnalyticGradient()])
def test_slp_gradient_providers_agree_and_evaluations_differ(gradient):
    problem = circle(analytic=isinstance(gradient, AnalyticGradient))
    r = SLP(gradient=gradient).solve(problem, x0=[0.0, 0.0], maxiter=200)
    assert r.f == pytest.approx(CIRCLE_F, abs=1e-4)
    # every iteration needs the objective at the trial point and at the base point
    assert 0 < r.n_evals < 400


def test_slp_analytic_gradients_need_fewer_evaluations_than_finite_differences():
    fd = SLP(gradient="forward").solve(circle(), x0=[0.0, 0.0], maxiter=200)
    exact = SLP(gradient=AnalyticGradient()).solve(circle(True), x0=[0.0, 0.0], maxiter=200)
    assert exact.n_evals < fd.n_evals


def test_slp_uses_the_injected_provider():
    provider = FiniteDifference("central")
    SLP(gradient=provider).solve(circle(), x0=[0.0, 0.0], maxiter=5)
    assert provider.n_evals > 0


@pytest.mark.parametrize("scheme, first, per_gradient",
                         [("forward", 2 + 1, 2), ("central", 2 * 2 + 1, 2 * 2)])
def test_slp_n_evals_is_gradient_cost_plus_trial_evaluations(scheme, first, per_gradient):
    """Documented total: the first linearisation costs n + 1 (forward) or 2 n + 1 (central), each
    later one n or 2 n (f and g at the accepted trial point are reused), plus one evaluation per
    trial point. Every request counts, answered from the cache or not."""
    problem, calls = circle(), []
    fun = problem.obj
    problem.obj = lambda x: calls.append(1) or fun(x)
    solver = SLP(gradient=scheme)
    r = solver.solve(problem, x0=[0.0, 0.0], maxiter=200)
    expected = solver.n_trial_evals + first + (solver.n_linearizations - 1) * per_gradient
    assert r.n_evals == expected == solver.gradient.n_evals
    assert len(calls) + solver.gradient.cache_hits == r.n_evals
    assert r.n_distinct <= r.n_evals and r.n_distinct == len(calls)  # no repeated designs here


def test_slp_with_locked_variable_and_linear_constraint():
    p = OptimizationProblem("locked")
    p.add(Variable("x", lb=0, ub=10, value=5.0))
    z = Variable("z", lb=0, ub=10, value=2.0)
    p.add(z)
    p.add(Variable("y", lb=0, ub=10, value=5.0))
    z.lock()
    p.add(ObjectiveFunction("f", lambda v: v[0] + v[2]))
    p.add(LinearConstraint([1, 3, 1], 10.0, ">", "c"))  # x + 3 z + y >= 10 with z fixed at 2
    r = SLP().solve(p, x0=[5.0, 5.0], maxiter=50)
    assert r.feasible and r.f == pytest.approx(4.0, abs=1e-6)  # x + y = 4


# -------------------------------------------------------------------------------------- MISLP
def test_mislp_knapsack():
    r = MISLP().solve(knapsack_problem(), x0=[1, 1, 1])
    assert r.feasible and r.f == pytest.approx(-22.0) and r.x == pytest.approx([0, 1, 1])


def test_mislp_discrete_sections_match_enumeration():
    r = MISLP().solve(sections(), x0=[6.0, 6.0])
    assert r.feasible and r.f == pytest.approx(SECTIONS_BEST[0])
    assert tuple(r.x) == SECTIONS_BEST[1]


def test_mislp_integer_variables_match_enumeration():
    r = MISLP().solve(integers(), x0=[5, 5])
    assert r.feasible and r.f == pytest.approx(INTEGERS_BEST[0])
    assert tuple(r.x) == INTEGERS_BEST[1]
    assert np.all(r.x == np.round(r.x))


def test_mislp_mixed_continuous_integer():
    r = MISLP().solve(mixed(), x0=[3.0, 4], maxiter=200)
    assert r.f == pytest.approx(0.16, abs=1e-3)  # x = 1.4, y = 1
    assert r.x[1] == 1.0 and r.x[0] == pytest.approx(1.4, abs=1e-2)


def test_mislp_differentiates_the_relaxation_with_unit_steps_for_integers():
    seen = []

    def spy(v):
        seen.append(list(v))
        return (v[0] - 1.4) ** 2 + (v[1] - 0.6) ** 2

    p = mixed()
    p.add(ObjectiveFunction("f", spy))
    MISLP().solve(p, x0=[3.0, 4], maxiter=1)
    base = np.array([3.0, 4.0])
    steps = [np.array(s) - base for s in seen if s != list(base)]
    assert any(abs(abs(s[1]) - 1.0) < 1e-12 and s[0] == 0 for s in steps)  # integer: unit step
    assert any(0 < abs(s[0]) < 1e-3 and s[1] == 0 for s in steps)  # continuous: small step


def test_mislp_only_potential_constraints_still_yields_a_feasible_improvement():
    """Constraints far from active are not linearised, so the step is blind to them; the merit
    test on the full constraint set keeps the result feasible."""
    r = MISLP(only_potential=True).solve(sections(), x0=[6.0, 6.0])
    assert r.feasible and r.f < 18.0


def test_mislp_index_variable_with_linear_constraint():
    """IndexVariable values enter linear constraints as the index (regression: ``var.idx``)."""
    p = OptimizationProblem("index")
    p.add(IndexVariable("i", values=["a", "b", "c", "d"], value=3))
    p.add(ObjectiveFunction("f", lambda v: float(v[0])))
    p.add(LinearConstraint([1], 2.0, ">", "at least index 2"))
    assert p.cons[0]([3]) == pytest.approx(1.0)
    r = MISLP().solve(p, x0=[3])
    assert r.feasible and r.x[0] == 2.0


# ------------------------------------------------------------------------------------------ GA
def test_ga_knapsack():
    r = GA().solve(knapsack_problem(), seed=1)
    assert r.feasible and r.f == pytest.approx(-22.0)


def test_ga_discrete_sections_return_catalogue_values():
    r = GA().solve(sections(), seed=3)
    assert r.feasible and tuple(r.x) == SECTIONS_BEST[1]
    assert all(v in CATALOGUE for v in r.x)


def test_ga_integer_problem():
    r = GA().solve(integers(), seed=2)
    assert r.feasible and tuple(r.x) == INTEGERS_BEST[1]


def test_ga_continuous_quadratic():
    r = GA(pop_size=30).solve(quadratic_problem(), seed=1, maxiter=300)
    assert r.feasible and r.f == pytest.approx(0.5, abs=2e-2)


def test_ga_custom_operators_and_penalty_are_used():
    calls = {"mutate": 0, "cross": 0, "penalty": 0}

    def mutate(pop, rng, ctx, rate):
        calls["mutate"] += 1
        return pop + 1.0

    def cross(a, b, rng, ctx):
        calls["cross"] += 1
        return b, a

    def penalty(viol):
        calls["penalty"] += 1
        return 1e3 * float(np.sum(viol))

    GA(pop_size=6, mutation=mutate, crossover=cross, penalty=penalty,
       patience=3).solve(sections(), seed=0, maxiter=5)
    assert all(calls.values())


# ----------------------------------------------------------------------------------------- VNS
def test_vns_with_ga_inner_solver_finds_the_discrete_optimum():
    p = sections()
    r = VNS(maxiter=5, max_expansion=3).solve(p, x0=[6.0, 6.0], seed=4, maxiter=20)
    assert r.feasible and tuple(r.x) == SECTIONS_BEST[1]
    assert [(v.lb, v.ub) for v in p.vars] == [(1.0, 6.0), (1.0, 6.0)]  # bounds restored


def test_vns_accepts_any_registered_inner_solver():
    r = VNS(solver="mislp", step_length=1, max_expansion=3).solve(
        integers(), x0=[5, 5], seed=0, maxiter=20)
    assert r.feasible and tuple(r.x) == INTEGERS_BEST[1]


def test_discrete_vns_integer_problem():
    r = DiscreteVNS().solve(integers(), x0=[5, 5], seed=5, maxiter=30)
    assert r.feasible and tuple(r.x) == INTEGERS_BEST[1]


def test_discrete_vns_discrete_sections_and_termination():
    r = DiscreteVNS().solve(sections(), x0=[6.0, 6.0], seed=1, maxiter=30)
    assert r.feasible and tuple(r.x) == SECTIONS_BEST[1]
    assert r.n_iter <= 30
