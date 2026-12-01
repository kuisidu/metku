"""Conformance suite: every registered solver follows the OptSolver contract and can be swapped
for another one on the same problem object."""

import numpy as np
import pytest

from metku.optimization.benchmarks import quadratic_problem
from metku.optimization.constraints import LinearConstraint
from metku.optimization.objective import ObjectiveFunction
from metku.optimization.optimzation_enums import SolverName
from metku.optimization.result import OptimizationResult
from metku.optimization.solvers import GA, OptSolver, SLP, get_solver, list_solvers, register_solver
from metku.optimization.solvers import registry
from metku.optimization.solvers.ga import GAOptions
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variables import IntegerVariable

SOLVERS = list_solvers()
CONTINUOUS = [s for s in SOLVERS if s.name != SolverName.DISCRETE_VNS]
DISCRETE = [s for s in SOLVERS if s.discrete]
IDS = lambda infos: [i.name for i in infos]  # noqa: E731


def integer_problem():
    """min (x - 2.6)^2 + (y - 1.2)^2, x + y >= 4, integers 0..5: optimum (3, 1), f* = 0.2."""
    p = OptimizationProblem("integers")
    p.add(IntegerVariable("x", lb=0, ub=5, value=5))
    p.add(IntegerVariable("y", lb=0, ub=5, value=5))
    p.add(ObjectiveFunction("f", lambda v: (v[0] - 2.6) ** 2 + (v[1] - 1.2) ** 2))
    p.add(LinearConstraint([1, 1], 4.0, ">", "sum"))
    return p


def run(info, problem, x0, **kw):
    solver = get_solver(info.name)
    return solver, solver.solve(problem, x0=x0, seed=7, **kw)


def test_registry_lists_the_curated_solvers():
    assert {i.name for i in SOLVERS} == {str(n) for n in SolverName}
    assert all(issubclass(i.cls, OptSolver) for i in SOLVERS)


@pytest.mark.parametrize("info", CONTINUOUS, ids=IDS(CONTINUOUS))
def test_continuous_problem_result_contract(info):
    problem = quadratic_problem()
    solver, res = run(info, problem, [2.0, 2.0], maxiter=60)
    assert isinstance(res, OptimizationResult)
    assert res.x.shape == (2,) and np.all(res.x >= -5) and np.all(res.x <= 5)
    assert res.f == pytest.approx(problem.obj(res.x))
    assert res.feasible and res.max_violation <= problem.con_tol
    assert 0 < res.n_distinct <= res.n_evals and res.solver
    assert solver.best_f == res.f and np.array_equal(solver.best_x, res.x)
    assert res.f < 8.0  # better than the starting design (2, 2)
    f, x = res  # tuple-compatible
    assert f == res.f and x is res.x


@pytest.mark.parametrize("info", DISCRETE, ids=IDS(DISCRETE))
def test_discrete_problem_returns_allowed_values_and_a_feasible_design(info):
    problem = integer_problem()
    _, res = run(info, problem, [5, 5], maxiter=40)
    assert res.feasible and np.all(res.x == np.round(res.x))
    assert np.all(res.x >= 0) and np.all(res.x <= 5)
    assert res.f == pytest.approx(0.2, abs=1e-9)


@pytest.mark.parametrize("info", SOLVERS, ids=IDS(SOLVERS))
def test_same_seed_same_result(info):
    problem, x0 = (
        (integer_problem(), [5, 5]) if info.discrete else (quadratic_problem(), [2.0, 2.0])
    )
    a = get_solver(info.name).solve(problem, x0=x0, maxiter=15, seed=11)
    b = get_solver(info.name).solve(problem, x0=x0, maxiter=15, seed=11)
    assert np.array_equal(a.x, b.x) and a.f == b.f and a.n_evals == b.n_evals
    assert 0 < a.n_distinct <= a.n_evals and a.n_distinct == b.n_distinct


class _Counted:
    """Wraps ``problem.obj`` to count the true calls made while a solver runs."""

    def __init__(self, problem):
        self.problem, self.calls, self.fun = problem, 0, problem.obj

    def __enter__(self):
        outer = self

        def spy(x):
            outer.calls += 1
            return outer.fun(x)

        self.problem.obj = spy
        return self

    def __exit__(self, *exc):
        self.problem.obj = self.fun


@pytest.mark.parametrize("info", SOLVERS, ids=IDS(SOLVERS))
def test_n_evals_never_falls_below_the_distinct_designs_and_memo_gets_no_credit(info):
    """``n_evals`` = requests of the problem, cache hits included; the calls that reach the
    objective are at most that and at least the distinct designs."""
    problem, x0 = (
        (integer_problem(), [5, 5]) if info.discrete else (quadratic_problem(), [2.0, 2.0])
    )
    solver = get_solver(info.name)
    with _Counted(problem) as spy:
        res = solver.solve(problem, x0=x0, maxiter=15, seed=11)
    assert res.n_distinct <= res.n_evals
    assert res.n_evals >= spy.calls >= res.n_distinct


@pytest.mark.parametrize("info", SOLVERS, ids=IDS(SOLVERS))
def test_maxiter_is_respected(info):
    problem, x0 = (
        (integer_problem(), [5, 5]) if info.discrete else (quadratic_problem(), [2.0, 2.0])
    )
    res = get_solver(info.name).solve(problem, x0=x0, maxiter=4, seed=1)
    assert res.n_iter <= 4
    assert len(res.history) <= 5


@pytest.mark.parametrize("info", SOLVERS, ids=IDS(SOLVERS))
def test_narrowed_bounds_are_respected(info):
    if info.discrete:
        problem, x0 = integer_problem(), [3, 3]
        for v in problem.vars:
            v.lb, v.ub = 2, 4
    else:
        problem, x0 = quadratic_problem(), [1.0, 1.0]
        for v in problem.vars:
            v.lb, v.ub = 0.6, 3.0
    res = get_solver(info.name).solve(problem, x0=x0, maxiter=20, seed=2)
    assert np.all(res.x >= problem.xlb() - 1e-9) and np.all(res.x <= problem.xub() + 1e-9)


def test_one_problem_object_is_solved_by_every_solver_in_turn():
    problem = quadratic_problem()
    values = []
    for info in CONTINUOUS:
        res = get_solver(info.name).solve(problem, x0=[2.0, 2.0], maxiter=60, seed=3)
        values.append(res.f)
        assert res.feasible
    assert max(values) < 8.0


def test_solver_can_be_chosen_by_name_class_or_instance():
    problem = quadratic_problem()
    by_name = get_solver("SLP").solve(problem, x0=[2.0, 2.0], maxiter=60)
    by_class = get_solver(SLP).solve(problem, x0=[2.0, 2.0], maxiter=60)
    instance = SLP()
    assert get_solver(instance) is instance
    assert by_name.f == by_class.f
    with pytest.raises(TypeError):
        get_solver(instance, gamma=0.1)
    with pytest.raises(ValueError):
        get_solver("simulated-annealing")


def test_typed_options_by_object_mapping_and_keywords():
    assert GA(pop_size=7).options.pop_size == 7
    assert GA(GAOptions(pop_size=9)).options.pop_size == 9
    assert GA(GAOptions(pop_size=9), pop_size=11).options.pop_size == 11
    assert get_solver("ga", options={"pop_size": 5}).options.pop_size == 5
    with pytest.raises(TypeError):
        GA(population=3)
    with pytest.raises(TypeError):
        get_solver("slsqp", pop_size=3)


def test_solver_is_reusable_and_resets_its_state():
    solver, problem = SLP(), quadratic_problem()
    first = solver.solve(problem, x0=[2.0, 2.0], maxiter=60)
    second = solver.solve(problem, x0=[2.0, 2.0], maxiter=60)
    assert first.f == second.f and len(first.history) == len(second.history)


def test_objective_is_restored_after_solving():
    problem = quadratic_problem()
    objective = problem.obj
    SLP().solve(problem, x0=[2.0, 2.0], maxiter=3)
    assert problem.obj is objective


def test_register_custom_solver():
    class Fixed(OptSolver):
        name = "fixed"

        def _solve(self, problem, x0=None, **_):
            self.best_x = np.asarray(self.initial_point(x0))
            self.best_f = float(problem.obj(self.best_x))

    register_solver("fixed-test", Fixed)
    try:
        res = get_solver("fixed-test").solve(quadratic_problem(), x0=[2.0, 2.0])
        assert res.f == pytest.approx(8.0) and res.n_evals >= 1
        with pytest.raises(ValueError):
            register_solver("fixed-test", Fixed)
        with pytest.raises(TypeError):
            register_solver("bad", object)
    finally:
        registry._REGISTRY.pop("fixed-test")
