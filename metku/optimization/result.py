"""Result of an optimization run."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field

import numpy as np


@dataclass(slots=True)
class OptimizationResult:
    """What every :meth:`OptSolver.solve` returns.

    :param x: best design found (the best feasible one if any was found)
    :param f: objective value at ``x``
    :param feasible: ``x`` satisfies all constraints within the problem's tolerance
    :param n_iter: iterations (generations, neighbourhood changes, ...) performed
    :param n_evals: analyses requested of the problem: every evaluation of the objective (with
        its constraints) at a design, numerical-gradient evaluations included, with no credit for
        memoisation or caches (a repeated request counts again)
    :param n_distinct: number of different designs among those requests (``<= n_evals``)
    :param history: best objective value after each iteration
    :param max_violation: largest constraint violation at ``x`` (0 when feasible)
    :param message: why the solver stopped
    :param solver: name of the solver
    :param elapsed: wall-clock seconds

    The result unpacks as ``f, x = solver.solve(problem)`` like the old tuple.
    """

    x: np.ndarray
    f: float
    feasible: bool
    n_iter: int = 0
    n_evals: int = 0
    n_distinct: int = 0
    history: list[float] = field(default_factory=list)
    max_violation: float = 0.0
    message: str = ""
    solver: str = ""
    elapsed: float = 0.0

    def __iter__(self) -> Iterator:
        yield self.f
        yield self.x
