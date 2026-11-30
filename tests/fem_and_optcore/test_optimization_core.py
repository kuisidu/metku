"""Tests for the generic optimization core in ``metku.optimization``:
variables, constraints, objective, ``OptimizationProblem`` and the solvers
that work without frame2d / raami / gurobi.

References for analytic problems
--------------------------------
* Hock & Schittkowski (1981), "Test Examples for Nonlinear Programming
  Codes", problem 71 (f* = 17.0140173).
* Arora, "Introduction to Optimum Design", Example 6.2 (LP, f* = -8800).
* Convex quadratic with linear constraint solved by KKT conditions.
"""
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")

from metku.optimization.constraints import LinearConstraint, NonLinearConstraint
from metku.optimization.objective import LinearObjective, ObjectiveFunction
from metku.optimization.optimzation_enums import (ConstraintType, LPBackend, MoveLimitType,
                                                  ObjectiveTypeEnum, ProblemType, ScipyMethod)
from metku.optimization.opt_functions import NumGrad, conlin_fun, mma_fun
from metku.optimization.solvers import SLP, SLSQP, COBYLA, GA, PSO, TrustRegionConstr
from metku.optimization.solvers.lp import LP
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variables import (BinaryVariable, BooleanVariable,
                                          DiscreteVariable, IndexVariable,
                                          IntegerVariable, Variable)


class Target:
    pass


def quad_problem():
    """min x^2 + y^2  s.t.  x + y >= 1  ->  x* = y* = 0.5, f* = 0.5 (KKT)."""
    p = OptimizationProblem("qp")
    p.add(Variable("x", lb=-5, ub=5, value=2.0))
    p.add(Variable("y", lb=-5, ub=5, value=2.0))
    p.add(ObjectiveFunction("f", lambda x: x[0] ** 2 + x[1] ** 2))
    p.add(LinearConstraint([1, 1], 1.0, ">", "c1"))
    return p


# --------------------------------------------------------------------------
# Variables
# --------------------------------------------------------------------------
def test_continuous_variable_bounds_and_target_substitution():
    t = Target()
    v = Variable("v", lb=0, ub=1, target_object=t, target_property="A")
    v.substitute(0.7)
    assert v.value == 0.7 and t.A == 0.7
    assert v.target == {"property": ["A"], "objects": [t]}


def test_locked_variable_ignores_substitution():
    v = Variable("v", lb=0, ub=1, value=0.3)
    v.lock()
    v.substitute(0.9)
    assert v.value == 0.3 and v.locked
    v.unlock()
    v.substitute(0.9)
    assert v.value == 0.9


def test_lock_with_value_substitutes_then_locks():
    v = Variable("v", lb=0, ub=1, value=0.3)
    v.lock(0.6)
    assert v.value == 0.6 and v.locked


def test_variable_scale_changes_bounds():
    v = Variable("v", lb=0, ub=1)
    v.scale(10.0)
    assert (v.lb, v.ub, v.scaling) == (0.0, 0.1, 10.0)


def test_scaled_variable_scales_target_value():
    t = Target()
    v = Variable("v", lb=0, ub=1, target_object=t, target_property="A")
    v.scale(10.0)
    v.substitute(0.5)
    assert t.A == pytest.approx(5.0)


def test_variable_target_requires_property_and_object():
    with pytest.raises(ValueError):
        Variable("v", target_object=Target())
    with pytest.raises(ValueError):
        Variable("v", target_property="A")


def test_discrete_variable():
    d = DiscreteVariable("d", values=[1, 2, 4, 8])
    assert (d.lb, d.ub) == (1, 8)
    assert d.is_allowed_value(4) and not d.is_allowed_value(3)
    assert d.discrete_violation(3) == 1
    assert d.discrete_violation(4) == 0
    assert d.smaller_discrete_value(3) == 2
    assert d.larger_discrete_value(3) == 4


def test_integer_variable():
    i = IntegerVariable("i", lb=0, ub=5)
    assert i.is_allowed_value(2.0)
    assert not i.is_allowed_value(2.5)
    assert not i.is_allowed_value(6)
    assert i.discrete_violation(2.4) == pytest.approx(0.4)
    assert i.discrete_violation(3.0) == 0


def test_binary_and_boolean_variable_bounds():
    assert (BinaryVariable("b").lb, BinaryVariable("b").ub) == (0, 1)
    assert (BooleanVariable("b").lb, BooleanVariable("b").ub) == (0, 1)


def test_binary_variable_substitutes_section_into_target():
    t = Target()
    v = BinaryVariable("b", section="IPE200", target_object=t, target_property="profile")
    v.substitute(1)
    assert t.profile == "IPE200"
    t.profile = "other"
    v.substitute(0)
    assert t.profile == "other"  # a profile is only assigned when the variable is 1


def test_binary_member_variable_toggles_active():
    t = Target()
    v = BinaryVariable("b", target_object=t, target_property="member")
    v.substitute(0)
    assert t.active is False
    v.substitute(1)
    assert t.active is True


def test_scaling_applies_to_every_target_property_and_not_to_index_values():
    t = Target()
    v = Variable("v", lb=0, ub=1, target_object=t, target_properties=["A", "B"])
    v.scale(2.0)
    v.substitute(3.0)
    assert (t.A, t.B) == (6.0, 6.0)
    iv = IndexVariable("iv", values=["a", "b"], target_object=t, target_property="prof")
    iv.scale(2.0)
    iv.substitute(1)
    assert t.prof == "b"


def test_index_variable_selects_value_and_keeps_index():
    t = Target()
    iv = IndexVariable("iv", values=["a", "b", "c"], target_object=t, target_property="prof")
    iv.substitute(2)
    assert t.prof == "c"
    assert iv.value == 2
    assert (iv.lb, iv.ub) == (0, 2)
    iv.substitute(1.9)  # floats are truncated
    assert t.prof == "b"
    with pytest.raises(ValueError):
        iv.substitute(7)


# --------------------------------------------------------------------------
# Objective and constraints
# --------------------------------------------------------------------------
def test_objective_min_max_and_fixed_values():
    p = OptimizationProblem("o")
    x = Variable("x", lb=0, ub=4, value=1.0)
    y = Variable("y", lb=0, ub=4, value=2.0)
    p.add(x)
    p.add(y)
    p.add(ObjectiveFunction("f", lambda v: v[0] ** 2 + v[1] ** 2))
    assert p.obj([1, 2]) == 5
    assert p.obj.neg_call([1, 2]) == -5
    x.lock(1.5)  # objective is called with free variables only
    assert p.obj([2.0]) == pytest.approx(1.5**2 + 2.0**2)
    assert p.nvars() == 1
    assert p.fixed_vals == [1.5, None]


def test_max_objective_is_negated():
    p = OptimizationProblem("o")
    p.add(Variable("x", lb=0, ub=4, value=1.0))
    p.add(ObjectiveFunction("f", lambda v: v[0], obj_type="MAX"))
    assert p.obj([3.0]) == -3.0


def test_objective_rejects_noncallable_and_bad_type():
    with pytest.raises(ValueError):
        ObjectiveFunction("f", 5)
    with pytest.raises(ValueError):
        ObjectiveFunction("f", lambda v: v[0], obj_type="FOO")


def test_linear_objective():
    p = OptimizationProblem("o")
    p.add(Variable("x", lb=0, ub=4, value=1.0))
    p.add(Variable("y", lb=0, ub=4, value=1.0))
    p.add(LinearObjective("l", [1, 2]))
    assert p.obj([3.0, 4.0]) == 11.0


def test_constraint_values_and_feasibility():
    p = OptimizationProblem("c")
    p.add(Variable("x", lb=0, ub=4, value=1.0))
    p.add(Variable("y", lb=0, ub=4, value=2.0))
    p.add(ObjectiveFunction("f", lambda v: v[0] ** 2 + v[1] ** 2))
    nl = NonLinearConstraint(lambda v: v[0] * v[1] - 1.0, "<", "nl")
    lin = LinearConstraint([1, 1], 3.0, "<", "lin")
    p.add(nl)
    p.add(lin)
    assert nl([1, 2]) == pytest.approx(1.0)
    assert lin([1, 2]) == pytest.approx(0.0)
    assert list(p.eval_cons([1, 2])) == [1.0, 0.0]
    assert not p.feasible([1, 2])
    assert p.feasible([0.5, 1.0])
    assert nl.neg_call([1, 2]) == pytest.approx(-1.0)
    assert nl.problem is p


def test_equality_constraint_feasibility():
    p = OptimizationProblem("c")
    p.add(Variable("x", lb=0, ub=4, value=1.0))
    p.add(ObjectiveFunction("f", lambda v: v[0]))
    p.add(LinearConstraint([1], 2.0, "=", "eq"))
    assert p.feasible([2.0])
    assert not p.feasible([2.1])


def test_add_rejects_unknown_objects():
    with pytest.raises(ValueError):
        OptimizationProblem("x").add("not a variable")


def test_problem_variable_bookkeeping():
    p = OptimizationProblem("v")
    x = Variable("x", lb=0, ub=4, value=1.0)
    y = Variable("y", lb=-1, ub=2, value=2.0)
    p.add(x)
    p.add(y)
    p.add(x)  # duplicates are ignored
    assert p.nvars() == 2
    assert list(p.xlb()) == [0, -1]
    assert list(p.xub()) == [4, 2]
    y.lock()
    assert p.vars == [x] and p.locked_vars == [y] and p.all_vars == [x, y]
    y.unlock()
    p.del_var(y)
    assert p.vars == [x]
    p.clear_vars()
    assert p.nvars() == 0


def test_problem_substitute_variables():
    p = quad_problem()
    p.substitute_variables([0.1, 0.2])
    assert list(p.var_values()) == [0.1, 0.2]


def test_random_values_within_bounds_and_types():
    p = OptimizationProblem("r")
    p.add(Variable("x", lb=-1, ub=1, value=0))
    p.add(IntegerVariable("i", lb=2, ub=5, value=2))
    p.add(DiscreteVariable("d", values=[1, 3, 9], value=1))
    for _ in range(20):
        r = p.random_values()
        assert -1 <= r[0] <= 1
        assert r[1] in (2, 3, 4, 5)
        assert r[2] in (1, 3, 9)


def test_type_of_vars():
    p = OptimizationProblem("t")
    p.add(DiscreteVariable("d", values=[1, 2]))
    assert p.type_of_vars() == "DiscreteVariable"


def test_linearize_nonlinear_and_linear_constraints():
    p = OptimizationProblem("lin")
    p.add(Variable("x", lb=0, ub=4, value=1.0))
    p.add(Variable("y", lb=0, ub=4, value=2.0))
    p.add(ObjectiveFunction("f", lambda v: v[0] ** 2 + v[1] ** 2))
    p.add(NonLinearConstraint(lambda v: v[0] * v[1] - 1.0, "<", "nl"))
    p.add(LinearConstraint([1, 1], 3.0, "<", "lin"))
    A, B, df, fx = p.linearize([1.0, 2.0])
    assert fx == pytest.approx(5.0)
    assert df == pytest.approx([2.0, 4.0], rel=1e-5)  # forward difference
    assert A == pytest.approx(np.array([[2.0, 1.0], [1.0, 1.0]]), rel=1e-5)
    # B = A x - g(x)
    assert B == pytest.approx(A @ np.array([1.0, 2.0]) - np.array([1.0, 0.0]))


def test_penalty_function_values():
    p = quad_problem()
    f_ext = p.exterior_penalty_fun(R=10, p=2)
    assert f_ext([0.5, 0.5]) == pytest.approx(0.5)  # feasible: no penalty
    assert f_ext([0.0, 0.0]) > 0.0  # infeasible: penalised (f = 0)


# --------------------------------------------------------------------------
# opt_functions
# --------------------------------------------------------------------------
def test_conlin_approximation_matches_linearization_for_positive_gradient():
    approx = conlin_fun(np.array([1.0, 2.0]), 5.0, np.array([2.0, 6.0]))
    assert approx(np.array([1.5, 2.5])) == pytest.approx(5.0 + 2.0 * 0.5 + 6.0 * 0.5)


def test_numgrad_forward_difference():
    g = NumGrad(lambda v: v[0] ** 2 + 3 * v[1], np.array([1.0, 2.0]))
    assert g == pytest.approx([2.0, 3.0], rel=1e-4)


def test_mma_approximation_is_exact_at_expansion_point():
    xk = np.array([1.0, 2.0])
    f = mma_fun(xk, 5.0, np.array([2.0, 6.0]), np.array([0.0, 0.0]), np.array([4.0, 4.0]))
    assert f(xk) == pytest.approx(5.0)


# --------------------------------------------------------------------------
# Solvers
# --------------------------------------------------------------------------
def test_slsqp_quadratic_with_linear_constraint():
    s = SLSQP()
    s.solve(quad_problem(), x0=np.array([2.0, 2.0]))
    assert s.best_f == pytest.approx(0.5, abs=1e-6)
    assert s.best_x == pytest.approx([0.5, 0.5], abs=1e-4)


def test_cobyla_quadratic_with_linear_constraint():
    s = COBYLA()
    s.solve(quad_problem(), x0=[2.0, 2.0])
    assert s.best_f == pytest.approx(0.5, abs=1e-4)
    assert s.feasible


def test_trust_region_quadratic_with_linear_constraint():
    s = TrustRegionConstr()
    s.solve(quad_problem(), x0=np.array([2.0, 2.0]))
    assert s.best_f == pytest.approx(0.5, abs=5e-3)


def test_slp_quadratic_with_linear_constraint():
    s = SLP()
    s.solve(quad_problem(), x0=np.array([2.0, 2.0]), maxiter=100)
    assert s.best_f == pytest.approx(0.5, abs=0.1)
    assert s.best_x.sum() >= 1 - 1e-3


def _hs71():
    p = OptimizationProblem("HS71")
    for i, v in enumerate([1.0, 5.0, 5.0, 1.0]):
        p.add(Variable(f"x{i + 1}", lb=1.0, ub=5.0, value=v))
    p.add(ObjectiveFunction("f", lambda x: x[0] * x[3] * (x[0] + x[1] + x[2]) + x[2]))
    p.add(NonLinearConstraint(lambda x: x[0] * x[1] * x[2] * x[3] - 25.0, ">", "prod"))
    p.add(NonLinearConstraint(lambda x: sum(v * v for v in x) - 40.0, "=", "sumsq"))
    return p


def test_slsqp_hock_schittkowski_71():
    """HS71: f* = 17.0140173 at (1, 4.7429994, 3.8211503, 1.3794082)."""
    s = SLSQP()
    s.solve(_hs71(), x0=np.array([1.0, 5.0, 5.0, 1.0]))
    assert s.best_f == pytest.approx(17.0140173, rel=1e-5)
    assert s.best_x == pytest.approx([1.0, 4.7429994, 3.8211503, 1.3794082], abs=1e-3)


def test_problem_solve_wrapper_slsqp():
    p = quad_problem()
    res = p.solve("slsqp", x0=np.array([2.0, 2.0]))
    assert res.fun == pytest.approx(0.5, abs=1e-6)


def test_problem_solve_unknown_solver_raises():
    with pytest.raises(ValueError):
        quad_problem().solve("nonexistent", x0=np.array([1.0, 1.0]))


def _arora_lp():
    p = OptimizationProblem("Arora 6.2")
    p.add(Variable("x1", lb=0, ub=1e4, value=0.0))
    p.add(Variable("x2", lb=0, ub=1e4, value=0.0))
    p.add(LinearObjective("f", [-400, -600]))
    p.add(LinearConstraint([1, 1], 16, "<", "c1"))
    p.add(LinearConstraint([1 / 28, 1 / 14], 1, "<", "c2"))
    p.add(LinearConstraint([1 / 14, 1 / 24], 1, "<", "c3"))
    return p


def test_lp_ortools_arora_example():
    """x* = (4, 12), f* = -8800."""
    p = _arora_lp()
    s = LP("ortools")
    s.solve(p)
    assert list(s.X) == pytest.approx([4.0, 12.0], abs=1e-6)
    assert p.obj(s.X) == pytest.approx(-8800.0)


def test_lp_ortools_sets_feasible_flag():
    s = LP("ortools")
    s.solve(_arora_lp())
    assert s.feasible


def test_ga_seeded_smoke():
    """GA is stochastic; with fixed seeds just check it returns a point
    inside the variable bounds."""
    import random
    random.seed(0)
    np.random.seed(0)
    p = OptimizationProblem("ga")
    p.add(Variable("x", lb=-5, ub=5, value=2.0))
    p.add(Variable("y", lb=-5, ub=5, value=2.0))
    p.add(ObjectiveFunction("f", lambda v: v[0] ** 2 + v[1] ** 2))
    s = GA(pop_size=10)
    s.solve(p, maxiter=5)
    x = np.asarray(s.best_x, dtype=float)
    assert np.all(x >= -5) and np.all(x <= 5)
    assert s.best_f == pytest.approx(x @ x)


def test_pso_smoke():
    """PSO draws from an unseeded default_rng, so only invariants are tested."""
    p = OptimizationProblem("pso")
    p.add(Variable("x", lb=-5, ub=5, value=2.0))
    p.add(Variable("y", lb=-5, ub=5, value=2.0))
    p.add(ObjectiveFunction("f", lambda v: v[0] ** 2 + v[1] ** 2))
    s = PSO(pop_size=10)
    s.solve(p, maxiter=5)
    x = np.asarray(s.best_x, dtype=float)
    assert np.all(np.abs(x) <= 5)
    assert s.best_f == pytest.approx(x @ x)


def test_mma_solver_runs():
    from metku.optimization.solvers import MMA
    s = MMA()
    s.solve(quad_problem(), x0=np.array([2.0, 2.0]))
    assert s.best_f == pytest.approx(0.5, abs=1e-2)


# --------------------------------------------------------------------------
# Closed-set options are StrEnums (strings still coerce)
# --------------------------------------------------------------------------
def test_constraint_type_coercion():
    assert LinearConstraint([1], 1, "<=").type is ConstraintType.LT
    assert LinearConstraint([1], 1, ">=").type is ConstraintType.GT
    c = NonLinearConstraint(lambda v: v[0], ConstraintType.EQ)
    assert c.type == "="
    c.type = ">"
    assert c.type is ConstraintType.GT
    with pytest.raises(ValueError):
        LinearConstraint([1], 1, "!=")
    with pytest.raises(ValueError):
        c.type = "foo"


def test_objective_type_coercion():
    assert ObjectiveFunction("f", abs, obj_type="max").obj_type is ObjectiveTypeEnum.MAX
    assert LinearObjective("l", [1], obj_type="MIN").obj_type is ObjectiveTypeEnum.MIN


def test_move_limit_type_coercion():
    assert SLP(move_limit_type="relative").move_limit_type is MoveLimitType.RELATIVE
    assert SLP().move_limit_type is MoveLimitType.RANGE
    with pytest.raises(ValueError):
        SLP(move_limit_type="absolute")


def test_lp_backend_coercion():
    assert LP("ortools").algo is LPBackend.ORTOOLS
    assert LP().algo is LPBackend.GUROBI
    with pytest.raises(ValueError):
        LP("cplex")


def test_problem_type_coercion():
    assert OptimizationProblem("p").prob_type is ProblemType.CONTINUOUS
    assert OptimizationProblem("p", prob_type="discrete").prob_type is ProblemType.DISCRETE
    with pytest.raises(ValueError):
        OptimizationProblem("p", prob_type="mixed")


def test_problem_solve_accepts_enum_and_mixed_case():
    p = quad_problem()
    assert p.solve(ScipyMethod.SLSQP, x0=np.array([2.0, 2.0])).fun == pytest.approx(0.5, abs=1e-6)
    assert p.solve("SLSQP", x0=np.array([2.0, 2.0])).fun == pytest.approx(0.5, abs=1e-6)


def test_bnb_knapsack():
    pytest.importorskip("gurobipy", reason="BnB lower bounding (LP.solve) imports gurobipy")
    from metku.optimization.solvers import BnB
    p = OptimizationProblem("kp")
    for i in range(3):
        p.add(BinaryVariable(f"b{i}", value=0))
    p.add(LinearObjective("f", [-6, -10, -12]))
    p.add(LinearConstraint([1, 2, 3], 5.0, "<", "w"))
    s = BnB(p, lb_solver=LP("gurobi"))
    s.solve(p, x0=np.zeros(3))
    assert s.best_f == pytest.approx(-22.0)  # items 2 and 3


def test_discrete_vns_terminates_on_a_small_discrete_problem():
    """Regression: the old DiscreteVNS did not terminate within 40 s on this problem."""
    from metku.optimization.solvers import DiscreteVNS
    p = OptimizationProblem("dvns")
    p.add(DiscreteVariable("a", values=list(np.linspace(0.0, 4.0, 25)), value=4.0))
    p.add(DiscreteVariable("b", values=list(np.linspace(0.0, 4.0, 25)), value=4.0))
    p.add(ObjectiveFunction("f", lambda v: (v[0] - 1.0) ** 2 + (v[1] - 2.5) ** 2))
    res = DiscreteVNS().solve(p, x0=[4.0, 4.0], maxiter=20, seed=0)
    assert res.f == pytest.approx(0.0, abs=1e-9)
