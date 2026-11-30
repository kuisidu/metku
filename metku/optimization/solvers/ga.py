# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""Genetic algorithm for continuous, integer, binary, index and discrete variables.

Pure numpy; all randomness comes from the solver's seeded generator, so ``solve(..., seed=s)``
is reproducible. Constraints are handled by Deb's feasibility rules unless a ``penalty``
function is given.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np

from metku.optimization.adapter import DesignEvaluator, Evaluation
from metku.optimization.solvers.optsolver import DEFAULT_MAXITER, OptSolver
from metku.optimization.variable_space import VariableSpace

logger = logging.getLogger(__name__)


@dataclass(slots=True)
class GAOptions:
    """Options of :class:`GA`.

    :param pop_size: population size
    :param mutation_rate: probability that a gene is mutated
    :param crossover_rate: probability that a pair of parents is recombined
    :param elite: number of best designs copied unchanged into the next generation
    :param tournament: tournament size of the parent selection
    :param penalty: ``penalty(violations) -> float`` added to the objective instead of the
        feasibility rules (``violations`` are non-negative, 0 = satisfied)
    :param mutation_fun: ``mutation_fun(individual: list, **mutation_kwargs)``, in place; replaces
        the built-in mutation
    :param crossover_fun: ``crossover_fun(a: list, b: list, **crossover_kwargs)``, in place;
        replaces the built-in crossover. Results are snapped to allowed values.
    :param first_improvement: stop as soon as the best design improves on the starting design
    :param patience: stop after this many generations without improvement
    """

    pop_size: int = 20
    mutation_rate: float = 0.2
    crossover_rate: float = 0.8
    elite: int = 1
    tournament: int = 3
    penalty: Callable[[np.ndarray], float] | None = None
    mutation_fun: Callable[..., Any] | None = None
    mutation_kwargs: dict | None = None
    crossover_fun: Callable[..., Any] | None = None
    crossover_kwargs: dict | None = None
    first_improvement: bool = False
    patience: int = 30


class GA(OptSolver):
    """Genetic algorithm (see the module docstring)."""

    Options = GAOptions
    name = "ga"

    def __init__(self, options: GAOptions | None = None, **overrides: Any) -> None:
        super().__init__(options, **overrides)
        if self.options.pop_size < 2:
            raise ValueError("pop_size must be at least 2")
        self.pop_size = self.options.pop_size

    # ----------------------------------------------------------------- operators
    def _crossover(self, space: VariableSpace, a: np.ndarray, b: np.ndarray):
        opts = self.options
        if opts.crossover_fun is not None:
            a, b = list(a), list(b)
            opts.crossover_fun(a, b, **(opts.crossover_kwargs or {}))
            return space.snap(a), space.snap(b)
        swap = self.rng.random(space.n) < 0.5
        alpha = self.rng.uniform(-0.25, 1.25, space.n)
        blend = space.integer | space.discrete
        c1, c2 = a.copy(), b.copy()
        # integer and discrete genes are exchanged, continuous genes blended
        c1[blend & swap], c2[blend & swap] = b[blend & swap], a[blend & swap]
        cont = ~blend
        c1[cont] = a[cont] + alpha[cont] * (b[cont] - a[cont])
        c2[cont] = b[cont] + alpha[cont] * (a[cont] - b[cont])
        return space.snap(c1), space.snap(c2)

    def _mutate(self, space: VariableSpace, x: np.ndarray, radius: float) -> np.ndarray:
        opts = self.options
        if opts.mutation_fun is not None:
            ind = list(x)
            opts.mutation_fun(ind, **(opts.mutation_kwargs or {}))
            return space.snap(ind)
        x = x.copy()
        for i in np.flatnonzero(self.rng.random(space.n) < opts.mutation_rate):
            x[i] = space.move(self.rng, x, i, radius)
        return space.snap(x)

    def _select(self, ranks: list[tuple]) -> int:
        idx = self.rng.integers(0, len(ranks), self.options.tournament)
        return int(min(idx, key=lambda i: ranks[i]))

    # ----------------------------------------------------------------------- run
    def _solve(self, problem, x0=None, maxiter: int = -1, maxtime: float = -1, verb: bool = False,
               **_ignored):
        opts = self.options
        maxiter = maxiter if maxiter > 0 else DEFAULT_MAXITER
        space = VariableSpace(problem.vars)
        evaluate = DesignEvaluator(problem, opts.penalty)

        pop = [space.sample(self.rng) for _ in range(opts.pop_size)]
        if x0 is not None:
            pop[0] = space.snap(self.initial_point(x0))
        evals: list[Evaluation] = [evaluate(x) for x in pop]
        start_rank = evals[0].rank if x0 is not None else None

        best_rank, best_i = min((ev.rank, i) for i, ev in enumerate(evals))
        best_x, best_ev = pop[best_i].copy(), evals[best_i]
        self._note(best_x, best_ev)
        stagnant = 0

        for gen in range(maxiter):
            if self.time_is_up():
                self.message = "time limit reached"
                break
            self.n_iter = gen + 1
            order = sorted(range(len(pop)), key=lambda i: evals[i].rank)
            nxt = [pop[i].copy() for i in order[:opts.elite]]
            ranks = [ev.rank for ev in evals]
            radius = max(0.05, 0.97 ** gen)
            while len(nxt) < opts.pop_size:
                a, b = pop[self._select(ranks)], pop[self._select(ranks)]
                if self.rng.random() < opts.crossover_rate:
                    c1, c2 = self._crossover(space, a, b)
                else:
                    c1, c2 = a.copy(), b.copy()
                nxt.append(self._mutate(space, c1, radius))
                if len(nxt) < opts.pop_size:
                    nxt.append(self._mutate(space, c2, radius))
            pop = nxt
            evals = [evaluate(x) for x in pop]

            rank, i = min((ev.rank, k) for k, ev in enumerate(evals))
            if rank < best_rank:
                best_rank, best_x, best_ev = rank, pop[i].copy(), evals[i]
                self._note(best_x, best_ev)
                stagnant = 0
            else:
                stagnant += 1
            self.history.append(best_ev.f)
            if verb:
                logger.info("generation %d: best f = %.6g violation = %.3g", gen + 1, best_ev.f,
                            best_ev.violation)
            if opts.first_improvement and start_rank is not None and best_rank < start_rank:
                self.message = "improved on the starting design"
                break
            if stagnant >= opts.patience:
                self.message = f"no improvement in {opts.patience} generations"
                break
        else:
            self.message = "generation limit reached"

        if self.best_x is None:  # nothing feasible: report the least infeasible design
            self.best_x, self.best_f = best_x.copy(), best_ev.f
        self.X = np.asarray(self.best_x, dtype=float).copy()
        problem.substitute_variables(self.X)
        return self.best_f, self.best_x

    def _note(self, x: np.ndarray, ev: Evaluation) -> None:
        self.record(x, ev.f, ev.feasible)
        if not self.history:
            self.history.append(ev.f)
