"""Bridge from :class:`OptimizationProblem` to the plain callables solvers work with."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from metku.optimization.constraints import LinearConstraint
from metku.optimization.gradient import FunctionSet
from metku.optimization.optimzation_enums import ConstraintType
from metku.optimization.variables import IntegerVariable


def function_set(problem, indices: Sequence[int] | None = None) -> FunctionSet:
    """:class:`FunctionSet` of the free variables of ``problem``.

    ``indices`` selects a subset of the constraints (e.g. the potentially active ones).
    Analytic derivatives are taken from ``problem.grad``, ``LinearConstraint.a`` and
    ``Constraint.grad`` when present; integer-like variables get the fixed step 1.
    """
    variables = problem.vars
    cons = list(problem.cons) if indices is None else [problem.cons[j] for j in indices]
    free = [k for k, v in enumerate(problem.all_vars) if not v.locked]

    def objective(x):
        return problem.obj(x)

    def constraints(x):
        return np.array([con(x) for con in cons], dtype=float)

    def linear_row(con):
        row = np.asarray(con.a, dtype=float)[free]
        return lambda x: row

    grads = []
    for con in cons:
        if isinstance(con, LinearConstraint):
            grads.append(linear_row(con))
        else:
            grads.append(con.grad if callable(con.grad) else None)

    return FunctionSet(
        objective=objective,
        lb=np.array([float(v.lb) for v in variables]),
        ub=np.array([float(v.ub) for v in variables]),
        constraints=constraints if cons else None,
        n_constraints=len(cons),
        objective_gradient=problem.grad if callable(problem.grad) else None,
        constraint_gradients=grads if any(g is not None for g in grads) else None,
        fixed_step=np.array([1.0 if isinstance(v, IntegerVariable) else np.nan
                             for v in variables]),
        on_hit=getattr(problem.obj, "credit_hit", None),
    )


def constraint_senses(problem, indices: Sequence[int] | None = None) -> list[ConstraintType]:
    cons = problem.cons if indices is None else [problem.cons[j] for j in indices]
    return [ConstraintType(con.type) for con in cons]


def normalize(senses: Sequence[ConstraintType], g: np.ndarray, jac: np.ndarray | None = None):
    """Rewrite constraints as ``c(x) <= 0`` (inequalities) and ``c(x) = 0`` (equalities).

    Returns ``(c, jac_c, is_equality)``; ``jac_c`` is ``None`` when ``jac`` is.
    """
    sign = np.array([-1.0 if s is ConstraintType.GT else 1.0 for s in senses])
    is_eq = np.array([s is ConstraintType.EQ for s in senses], dtype=bool)
    c = sign * np.asarray(g, dtype=float)
    return c, (None if jac is None else sign[:, None] * jac), is_eq


def violations(senses: Sequence[ConstraintType], g: np.ndarray) -> np.ndarray:
    """Non-negative violation of every constraint (0 when satisfied)."""
    c, _, is_eq = normalize(senses, g)
    return np.where(is_eq, np.abs(c), np.maximum(c, 0.0))


@dataclass(slots=True)
class Evaluation:
    """Objective and constraint violation of one design; ``rank`` orders designs."""

    f: float
    violation: float
    feasible: bool
    rank: tuple[int, float]


class DesignEvaluator:
    """Memoised evaluation of designs for derivative-free (population / neighbourhood) solvers.

    Designs are ranked feasibility first (Deb's rule): feasible ones by objective, infeasible
    ones by total violation. With a ``penalty(violations) -> float`` the rank is
    ``f + penalty`` instead and feasibility is only informational.

    The memo saves time only: every call counts as one evaluation request (``n_requests``,
    reported in ``OptimizationResult.n_evals``), also when the design was seen before. A solver
    that already holds the evaluation of a design (an elite, a surviving parent) keeps it
    itself and does not call again.
    """

    def __init__(self, problem, penalty=None) -> None:
        self.fs = function_set(problem)
        self.senses = constraint_senses(problem)
        self.tol = problem.con_tol
        self.penalty = penalty
        self.n_requests = 0
        self._cache: dict[bytes, Evaluation] = {}

    @property
    def n_unique(self) -> int:
        """Number of distinct designs evaluated so far."""
        return len(self._cache)

    def __call__(self, x: np.ndarray) -> Evaluation:
        self.n_requests += 1
        key = np.asarray(x, dtype=float).tobytes()
        hit = self._cache.get(key)
        if hit is not None:
            if self.fs.on_hit is not None:
                self.fs.on_hit(x)
            return hit
        f, g = self.fs.evaluate(np.asarray(x, dtype=float))
        viol = violations(self.senses, g) if len(g) else np.zeros(0)
        total = float(viol.sum())
        feasible = bool(viol.max(initial=0.0) <= self.tol)
        if self.penalty is not None:
            rank = (0, f + float(self.penalty(viol)))
        else:
            rank = (0, f) if feasible else (1, total)
        self._cache[key] = ev = Evaluation(f, total, feasible, rank)
        return ev
