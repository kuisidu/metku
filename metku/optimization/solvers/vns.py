# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""Variable neighbourhood search.

* :class:`VNS` wraps *any* registered solver: it repeatedly restricts the variables to a
  neighbourhood of the current design, runs the inner solver there and enlarges the
  neighbourhood while the inner solver finds no improvement.
* :class:`DiscreteVNS` is the classical basic VNS (shake + first-improvement local search) for
  integer, index and discrete variables; it needs no inner solver.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass
from typing import Any

import numpy as np

from metku.optimization.adapter import DesignEvaluator, Evaluation
from metku.optimization.optimzation_enums import SolverName
from metku.optimization.solvers.optsolver import DEFAULT_MAXITER, OptSolver
from metku.optimization.solvers.registry import get_solver
from metku.optimization.variable_space import VariableSpace

logger = logging.getLogger(__name__)

IMPROVEMENT_TOL = 1e-9


def _improves(new: Evaluation, old: Evaluation) -> bool:
    """``new`` is feasible while ``old`` is not, or better by more than a tolerance."""
    if new.rank[0] != old.rank[0]:
        return new.rank[0] < old.rank[0]
    return old.rank[1] - new.rank[1] > IMPROVEMENT_TOL


@dataclass(slots=True)
class VNSOptions:
    """Options of :class:`VNS`.

    :param step_length: size of the first neighbourhood: allowed values to either side for
        integer and discrete variables, ``step_length / 10`` of the range for continuous ones
    :param pop_size: population size of the default inner solver (GA)
    :param maxiter: iterations given to the inner solver in every neighbourhood
    :param first_improvement: ask the inner solver to stop at its first improvement (GA)
    :param solver: inner solver: registered name, ``OptSolver`` class or instance
    :param solver_params: options of the inner solver (ignored for an instance)
    :param max_expansion: neighbourhood enlargements without improvement before stopping
    """

    step_length: int = 1
    pop_size: int = 5
    maxiter: int = 3
    first_improvement: bool = True
    solver: Any = SolverName.GA
    solver_params: dict | None = None
    max_expansion: int = 10


class VNS(OptSolver):
    """Variable neighbourhood search around an inner solver (see the module docstring)."""

    Options = VNSOptions
    name = "vns"

    def __init__(self, options: VNSOptions | None = None, **overrides: Any) -> None:
        super().__init__(options, **overrides)
        self.step_length = self.options.step_length
        self.inner = self._make_inner()

    def _make_inner(self) -> OptSolver:
        opts = self.options
        if isinstance(opts.solver, OptSolver):
            return opts.solver
        params = dict(opts.solver_params or {})
        if str(opts.solver).lower() == SolverName.GA:
            params.setdefault("pop_size", opts.pop_size)
            params.setdefault("elite", 1)
            params.setdefault("first_improvement", opts.first_improvement)
        return get_solver(opts.solver, **params)

    @staticmethod
    def _neighbourhood(space: VariableSpace, x: np.ndarray, k: int):
        """Bounds of the neighbourhood of size ``k`` around ``x``."""
        lb, ub = space.lb.copy(), space.ub.copy()
        for i in range(space.n):
            if space.discrete[i]:
                lv = space.levels[i]
                pos = int(np.argmin(np.abs(lv - x[i])))
                lb[i] = lv[max(0, pos - k)]
                ub[i] = lv[min(len(lv) - 1, pos + k)]
            elif space.integer[i]:
                lb[i], ub[i] = max(space.lb[i], x[i] - k), min(space.ub[i], x[i] + k)
            else:
                reach = 0.1 * k * (space.ub[i] - space.lb[i])
                lb[i], ub[i] = max(space.lb[i], x[i] - reach), min(space.ub[i], x[i] + reach)
        return lb, ub

    def _solve(self, problem, x0=None, maxiter: int = -1, maxtime: float = -1, verb: bool = False,
               **_ignored):
        opts = self.options
        maxiter = maxiter if maxiter > 0 else DEFAULT_MAXITER
        space = VariableSpace(problem.vars)
        evaluate = DesignEvaluator(problem)
        x = space.snap(self.initial_point(x0))
        cur = evaluate(x)
        self.record(x, cur.f, cur.feasible)
        self.history.append(cur.f)
        k, expansions = opts.step_length, 0

        for it in range(maxiter):
            if self.time_is_up():
                self.message = "time limit reached"
                break
            self.n_iter = it + 1
            variables = problem.vars
            saved = [(v.lb, v.ub) for v in variables]
            lbs, ubs = self._neighbourhood(space, x, k)
            remaining = self._deadline - time.perf_counter()
            try:
                for v, lo, hi in zip(variables, lbs, ubs):
                    v.lb, v.ub = lo, hi
                res = self.inner.solve(problem, x0=x, maxiter=opts.maxiter,
                                       maxtime=remaining if np.isfinite(remaining) else -1,
                                       seed=int(self.rng.integers(2**31)))
            finally:
                for v, (lo, hi) in zip(variables, saved):
                    v.lb, v.ub = lo, hi
            cand = space.snap(res.x)
            ev = evaluate(cand)
            if _improves(ev, cur):
                x, cur = cand, ev
                self.record(x, cur.f, cur.feasible)
                k, expansions = opts.step_length, 0
            else:
                expansions += 1
                k += 1
            self.history.append(self.best_f if self.best_x is not None else cur.f)
            if verb:
                logger.info("VNS iteration %d: f = %.6g, neighbourhood %d", it + 1, cur.f, k)
            if expansions > opts.max_expansion:
                self.message = f"no improvement after {opts.max_expansion} enlargements"
                break
        else:
            self.message = "iteration limit reached"

        if self.best_x is None:
            self.best_x, self.best_f = x.copy(), cur.f
        self.X = np.asarray(self.best_x, dtype=float).copy()
        problem.substitute_variables(self.X)
        return self.best_f, self.best_x


@dataclass(slots=True)
class DiscreteVNSOptions:
    """Options of :class:`DiscreteVNS`.

    :param step_length: largest number of allowed values a variable moves in a shake
    :param subset_size: number of variables changed by the first shake; -1 = 1
    :param max_neighbourhood: largest number of variables changed by a shake; -1 = all
    """

    step_length: int = 1
    subset_size: int = -1
    max_neighbourhood: int = -1


class DiscreteVNS(OptSolver):
    """Basic VNS for integer, index and discrete variables (continuous ones are perturbed
    with Gaussian moves)."""

    Options = DiscreteVNSOptions
    name = "discrete-vns"

    def __init__(self, options: DiscreteVNSOptions | None = None, **overrides: Any) -> None:
        super().__init__(options, **overrides)
        self.step_length = int(self.options.step_length)
        self.subset_size = self.options.subset_size

    def _local_search(self, space: VariableSpace, evaluate, x: np.ndarray, ev: Evaluation):
        """First-improvement descent over single-variable moves to the adjacent values."""
        improved = True
        while improved and not self.time_is_up():
            improved = False
            moves = [(i, s) for i in range(space.n) for s in (-1, 1)]
            for j in self.rng.permutation(len(moves)):
                i, s = moves[j]
                cand = x.copy()
                cand[i] = space.step(x, i, s)
                if cand[i] == x[i]:
                    continue
                cev = evaluate(cand)
                if _improves(cev, ev):
                    x, ev, improved = cand, cev, True
                    break
        return x, ev

    def _solve(self, problem, x0=None, maxiter: int = -1, maxtime: float = -1, verb: bool = False,
               **_ignored):
        opts = self.options
        maxiter = maxiter if maxiter > 0 else DEFAULT_MAXITER
        space = VariableSpace(problem.vars)
        evaluate = DesignEvaluator(problem)
        x = space.snap(self.initial_point(x0))
        x, ev = self._local_search(space, evaluate, x, evaluate(x))
        self.record(x, ev.f, ev.feasible)
        self.history.append(ev.f)
        k_min = max(1, opts.subset_size)
        k_max = space.n if opts.max_neighbourhood < 0 else min(space.n, opts.max_neighbourhood)
        k = k_min

        for it in range(maxiter):
            if self.time_is_up():
                self.message = "time limit reached"
                break
            self.n_iter = it + 1
            cand = x.copy()
            for i in self.rng.choice(space.n, size=min(k, space.n), replace=False):
                cand[i] = space.move(self.rng, cand, i, self.step_length)
            cand = space.snap(cand)
            cand, cev = self._local_search(space, evaluate, cand, evaluate(cand))
            if _improves(cev, ev):
                x, ev, k = cand, cev, k_min
                self.record(x, ev.f, ev.feasible)
            else:
                k = k_min if k >= k_max else k + 1
            self.history.append(self.best_f if self.best_x is not None else ev.f)
            if verb:
                logger.info("DiscreteVNS iteration %d: f = %.6g, shake size %d", it + 1, ev.f, k)
        else:
            self.message = "iteration limit reached"

        if self.best_x is None:
            self.best_x, self.best_f = x.copy(), ev.f
        self.X = np.asarray(self.best_x, dtype=float).copy()
        problem.substitute_variables(self.X)
        return self.best_f, self.best_x
