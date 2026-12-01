"""Analytic test problems with known optima.

* ``quadratic_problem``: min x^2 + y^2 s.t. x + y >= 1; x* = y* = 0.5, f* = 0.5.
* ``hs71_problem``: Hock & Schittkowski (1981), problem 71; f* = 17.0140173.
* ``arora_lp_problem``: Arora, "Introduction to Optimum Design", Example 6.2;
  x* = (4, 12), f* = -8800.
* ``knapsack_problem``: 0-1 knapsack; items 2 and 3 selected, f* = -22.
"""

from metku.optimization.constraints import LinearConstraint, NonLinearConstraint
from metku.optimization.objective import LinearObjective, ObjectiveFunction
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variables import BinaryVariable, Variable


def quadratic_problem() -> OptimizationProblem:
    p = OptimizationProblem("qp")
    p.add(Variable("x", lb=-5, ub=5, value=2.0))
    p.add(Variable("y", lb=-5, ub=5, value=2.0))
    p.add(ObjectiveFunction("f", lambda x: x[0] ** 2 + x[1] ** 2))
    p.add(LinearConstraint([1, 1], 1.0, ">", "c1"))
    return p


def hs71_problem() -> OptimizationProblem:
    p = OptimizationProblem("HS71")
    for i, v in enumerate([1.0, 5.0, 5.0, 1.0]):
        p.add(Variable(f"x{i + 1}", lb=1.0, ub=5.0, value=v))
    p.add(ObjectiveFunction("f", lambda x: x[0] * x[3] * (x[0] + x[1] + x[2]) + x[2]))
    p.add(NonLinearConstraint(lambda x: x[0] * x[1] * x[2] * x[3] - 25.0, ">", "prod"))
    p.add(NonLinearConstraint(lambda x: sum(v * v for v in x) - 40.0, "=", "sumsq"))
    return p


def arora_lp_problem() -> OptimizationProblem:
    p = OptimizationProblem("Arora 6.2")
    p.add(Variable("x1", lb=0, ub=1e4, value=0.0))
    p.add(Variable("x2", lb=0, ub=1e4, value=0.0))
    p.add(LinearObjective("f", [-400, -600]))
    p.add(LinearConstraint([1, 1], 16, "<", "c1"))
    p.add(LinearConstraint([1 / 28, 1 / 14], 1, "<", "c2"))
    p.add(LinearConstraint([1 / 14, 1 / 24], 1, "<", "c3"))
    return p


def knapsack_problem() -> OptimizationProblem:
    p = OptimizationProblem("kp")
    for i in range(3):
        p.add(BinaryVariable(f"b{i}", value=0))
    p.add(LinearObjective("f", [-6, -10, -12]))
    p.add(LinearConstraint([1, 2, 3], 5.0, "<", "w"))
    return p
