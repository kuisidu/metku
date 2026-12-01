# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""Base class of all optimization solvers.

Contract
--------
``solver.solve(problem, x0=None, maxiter=-1, maxtime=-1, seed=None, **kwargs)`` returns an
:class:`OptimizationResult`. Subclasses implement ``_solve`` (same arguments) and leave their
findings in ``best_x``/``best_f``/``history``; ``solve`` takes care of seeding, timing, counting
objective evaluations (see :class:`OptimizationResult`), timing and checking feasibility. Solver settings are a ``@dataclass(slots=True)``
class assigned to ``Options``; they can be given as ``options=`` and/or as keyword arguments.

Solvers see the problem only through the ``OptimizationProblem`` interface (variables, ``obj``,
``cons``) and, for derivatives, a :class:`GradientProvider`; they never import a domain package.
"""

from __future__ import annotations

import dataclasses
import logging
import random
import time
from collections.abc import Mapping
from typing import Any, ClassVar

import numpy as np

from metku.optimization.adapter import constraint_senses, violations
from metku.optimization.constants import GRAD_TOL, ABS_F_TOL, REL_F_TOL, G_TOL, X_TOL
from metku.optimization.optimzation_enums import ProblemType
from metku.optimization.result import OptimizationResult

logger = logging.getLogger(__name__)

DEFAULT_MAXITER = 100
FEASIBLE_ATTEMPTS = 1000


class _CountingObjective:
    """Transparent proxy that counts the evaluations requested of ``problem.obj``.

    ``count`` is the number of calls; ``credit_hit`` adds a request that a memoising caller
    answered from its cache, so that memoisation never lowers the count. ``distinct`` is the
    number of different designs among all requests.
    """

    def __init__(self, fun):
        self.fun = fun
        self.count = 0
        self._seen: set[bytes] = set()

    def __call__(self, x):
        self.count += 1
        self._seen.add(np.asarray(x, dtype=float).tobytes())
        return self.fun(x)

    def credit_hit(self, x=None):
        self.count += 1

    @property
    def distinct(self) -> int:
        return len(self._seen)

    def __getattr__(self, name):
        return getattr(self.fun, name)


class OptSolver:
    """Base class for optimization problem solvers (see the module docstring)."""

    Options: ClassVar[type | None] = None
    name: ClassVar[str] = ""

    def __init__(self, options: Any = None, **overrides: Any) -> None:
        self.options = self._resolve_options(options, overrides)
        self.problem = None  # OptimizationProblem to be solved
        self.rng = np.random.default_rng()
        self.X = np.array([], dtype=float)  # current iterate
        self.constr_vals = None
        self.message = None
        self._deadline = np.inf
        self._reset()

    # ------------------------------------------------------------------ options
    @classmethod
    def _resolve_options(cls, options: Any, overrides: Mapping[str, Any]):
        if cls.Options is None:
            if options is not None or overrides:
                raise TypeError(f"{cls.__name__} takes no options")
            return None
        if options is None:
            base = cls.Options()
        elif isinstance(options, cls.Options):
            base = options
        elif isinstance(options, Mapping):
            base = cls.Options(**options)
        else:
            raise TypeError(f"{cls.__name__} options must be {cls.Options.__name__}, "
                            f"a mapping or None, not {type(options).__name__}")
        try:
            return dataclasses.replace(base, **overrides) if overrides else base
        except TypeError as exc:
            raise TypeError(f"{cls.__name__}: {exc}") from None

    def _reset(self) -> None:
        self.fvals: list[float] = []  # objective values of the iterates (when logged)
        self.xvals: list[np.ndarray] = []  # iterates (when logged)
        self.history: list[float] = []  # best objective value after each iteration
        self.n_iter = 0
        self.best_f = np.inf  # best known objective function value
        self.best_x = None  # best found design
        self.feasible = False  # a feasible solution has been found
        self.message = None

    # ---------------------------------------------------------------- public API
    def solve(self, problem, x0=None, maxiter: int = -1, maxtime: float = -1,
              seed: int | None = None, **kwargs) -> OptimizationResult:
        """Solve ``problem`` and return an :class:`OptimizationResult`.

        :param x0: starting point (solver-specific default when omitted)
        :param maxiter: iteration limit; ``<= 0`` selects the solver's default
        :param maxtime: time limit in seconds; ``<= 0`` means unlimited
        :param seed: seed of the solver's random numbers; the same seed gives the same result
        :param kwargs: solver specific extras (``verb``, ``log``, ``plot`` ...)
        """
        self._reset()
        self.problem = problem
        self.rng = np.random.default_rng(seed)
        legacy_rng = (np.random.get_state(), random.getstate()) if seed is not None else None
        if seed is not None:
            np.random.seed(seed % 2**32)
            random.seed(seed)
        start = time.perf_counter()
        self._deadline = start + maxtime if maxtime and maxtime > 0 else np.inf
        counter = _CountingObjective(problem.obj)
        problem.obj = counter
        try:
            raw = self._solve(problem, x0=x0, maxiter=maxiter, maxtime=maxtime, **kwargs)
        finally:
            problem.obj = counter.fun
            if legacy_rng is not None:
                np.random.set_state(legacy_rng[0])
                random.setstate(legacy_rng[1])
        if self.best_x is None and isinstance(raw, tuple) and len(raw) >= 2:
            self.best_f, self.best_x = raw[0], raw[1]
        return self._finish(problem, counter.count, time.perf_counter() - start,
                            counter.distinct)

    def _solve(self, problem, x0=None, maxiter: int = -1, maxtime: float = -1,
               log: bool = True, verb: bool = False, plot: bool = False, **_ignored):
        """Default algorithm: repeat ``take_action``/``step`` until a stopping criterion holds.

        Solvers with another structure override this method.
        """
        maxiter = maxiter if maxiter > 0 else DEFAULT_MAXITER
        self.X = self.initial_point(x0)
        problem.substitute_variables(self.X)
        self.xvals.append(self.X.copy())
        self.fvals.append(problem.obj(self.X))

        fig = ax = None
        if plot:
            import matplotlib.pyplot as plt
            fig = plt.figure()
            ax = fig.add_subplot(111)
            plt.ion()
            plt.show()

        done = False
        for i in range(maxiter):
            if plot:
                self.update_plot(fig, ax)
            if self.time_is_up() or done:
                self.message = self.message or "Stopped: time limit reached."
                break
            prev_state = self.X.copy()
            action = self.take_action()
            state, _reward, done, _info = self.step(action)
            self.X = state
            problem.substitute_variables(state)
            self.constr_vals = self.calc_constraints(self.X) if len(problem.cons) else np.zeros(0)
            state_feasible = self.is_feasible(self.X)
            fval = problem.obj(state)
            self.n_iter += 1

            if fval < self.best_f and state_feasible:
                self.best_f = fval
                self.best_x = state.copy()
            self.history.append(self.best_f if self.best_x is not None else fval)

            if log:
                problem.num_iters += 1
                problem.fvals.append(fval)
                problem.states.append(list(state))
                problem.gvals.append(list(self.constr_vals).copy())
                self.fvals.append(fval)
                self.xvals.append(self.X.copy())

            if verb:
                logger.info("iteration %d/%d: f = %.6g feasible = %s", i + 1, maxiter, fval,
                            state_feasible)

            if state_feasible:
                if self.stopping_criterion('x', x=[prev_state, state], xtol=X_TOL):
                    done = True
                if self.stopping_criterion('f', f=[problem.obj(prev_state), fval],
                                           abs_f_tol=ABS_F_TOL, rel_f_tol=REL_F_TOL):
                    done = True
            if done:
                break

        if self.best_x is None:
            self.best_x = self.X
            self.best_f = problem.obj(self.X)
        return self.best_f, self.best_x

    def _finish(self, problem, n_evals: int, elapsed: float,
                n_distinct: int = 0) -> OptimizationResult:
        x = self.best_x if self.best_x is not None else self.X
        x = np.asarray(x, dtype=float).copy()
        if len(problem.cons):
            senses = constraint_senses(problem)
            viol = violations(senses, np.asarray([con(x) for con in problem.cons], dtype=float))
            max_violation = float(viol.max())
        else:
            max_violation = 0.0
        feasible = max_violation <= problem.con_tol
        f = float(self.best_f) if np.isfinite(self.best_f) else float(problem.obj(x))
        self.feasible = feasible
        self.best_f = f
        self.best_x = x
        return OptimizationResult(
            x=x, f=f, feasible=feasible, n_iter=self.n_iter, n_evals=n_evals,
            n_distinct=n_distinct,
            history=list(self.history), max_violation=max_violation,
            message=self.message or "", solver=self.name or type(self).__name__,
            elapsed=elapsed)

    # ------------------------------------------------------------------ helpers
    def time_is_up(self) -> bool:
        return time.perf_counter() >= self._deadline

    def record(self, x, f: float, feasible: bool = True) -> None:
        """Remember ``x`` if it is the best (feasible) design so far."""
        if feasible and f < self.best_f:
            self.best_f = float(f)
            self.best_x = np.asarray(x, dtype=float).copy()
            self.feasible = True

    def initial_point(self, x0=None) -> np.ndarray:
        """``x0`` if given, else the variables' current values, else the middle of the bounds."""
        n = self.problem.nvars()
        if x0 is not None:
            x = np.asarray(x0, dtype=float).copy()
            if x.shape != (n,):
                raise ValueError(f"x0 must have {n} components, got shape {x.shape}")
            return x
        vals = [v.value for v in self.problem.vars]
        if all(v is not None for v in vals):
            return np.asarray(vals, dtype=float)
        lb, ub = self.problem.xlb().astype(float), self.problem.xub().astype(float)
        return 0.5 * (lb + ub)

    def calc_constraints(self, x=None):
        """Evaluate the constraints at ``x`` (default ``self.X``), store and return the values."""
        x = self.X if x is None or len(x) == 0 else x
        self.constr_vals = np.asarray([con(x) for con in self.problem.cons])
        return self.constr_vals

    def is_feasible(self, x=None):
        """All constraints are satisfied within the problem's tolerance."""
        values = self.constr_vals if x is None or len(x) == 0 else self.calc_constraints(x)
        tol = self.problem.con_tol
        for g, con in zip(values, self.problem.cons):
            if con.type == '<':
                if g > tol:
                    return False
            elif con.type == '>':
                if g < -tol:
                    return False
            elif abs(g) > tol:
                return False
        return True

    def _create_eqcons(self):
        """List of equality constraints."""
        return [con for con in self.problem.cons if con.type == "="]

    def _create_ieqcons(self):
        """Inequality constraints as functions that are >= 0 when satisfied."""
        ieqcons = []
        for con in self.problem.cons:
            if con.type == "<":
                ieqcons.append(con.neg_call)
            elif con.type == ">":
                ieqcons.append(con)
        return ieqcons

    def _create_bounds(self):
        """List of the variables' bounds ``(lb, ub)``."""
        return [(var.lb, var.ub) for var in self.problem.vars]

    def stopping_criterion(self, criterion='x', **kwargs):
        """Check a stopping criterion.

        ``'x'``: ``x=[x_prev, x_new]``, ``xtol``; ``'f'``: ``f=[f_prev, f_new]``,
        ``abs_f_tol``, ``rel_f_tol``.
        """
        if criterion == 'x':
            x = kwargs['x']
            xtol = kwargs.get('xtol', X_TOL)
            if np.linalg.norm(x[1] - x[0]) < xtol * np.linalg.norm(x[0]):
                self.message = "relative change of x smaller than tolerance"
                return True
        elif criterion == 'f':
            f = kwargs['f']
            abs_f_tol = kwargs.get('abs_f_tol', ABS_F_TOL)
            rel_f_tol = kwargs.get('rel_f_tol', REL_F_TOL)
            if abs(f[1] - f[0]) <= abs_f_tol + rel_f_tol * abs(f[0]):
                self.message = "relative change of f smaller than tolerance"
                return True
        return False

    def take_action(self):
        """Step to take; implemented by solvers that use the default iteration loop."""
        raise NotImplementedError(f"{type(self).__name__} must implement _solve or take_action")

    def step(self, action):
        """Take a step (default loop only)."""
        self.X = self.X + action
        self.X = np.clip(self.X, self.problem.xlb(), self.problem.xub())
        self.problem.substitute_variables(self.X)
        return self.X.copy(), 1, False, 'INFO'

    def update_plot(self, fig, ax):
        """Redraw the structure of ``problem.structure`` (needs a structure with members)."""
        import matplotlib.pyplot as plt
        ax.clear()
        for mem in self.problem.structure.members.values():
            (x0, y0), (x1, y1) = mem.coords()
            ax.plot((x0, x1), (y0, y1), 'k', linewidth=mem.cross_section.A / 10000)
        plt.title(f'Feasible: {self.problem.feasible()}')
        plt.axis('equal')
        fig.canvas.draw()
        plt.pause(0.0001)

    def random_feasible_point(self):
        """Random point within the bounds, preferably with all constraints satisfied."""
        problem = self.problem
        x = np.zeros(problem.nvars())
        for _ in range(FEASIBLE_ATTEMPTS):
            for i, var in enumerate(problem.vars):
                if problem.prob_type == ProblemType.CONTINUOUS:
                    x[i] = self.rng.uniform(var.lb, var.ub)
                else:
                    x[i] = self.rng.integers(var.lb, var.ub + 1)
            problem.substitute_variables(x)
            if not len(problem.cons) or self.is_feasible(x):
                break
        return x.copy()

    def plot_iters(self):
        """Plot the objective function values of the iterations."""
        if len(self.fvals) > 0:
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(1)
            ax.plot(np.arange(len(self.fvals)), self.fvals)
            ax.set_xlabel('Iteration')
            ax.set_ylabel('Objective function')
            ax.grid(True, axis='both', linestyle='--')
