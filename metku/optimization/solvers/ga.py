# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""Genetic algorithm for continuous, integer, binary, index and discrete variables.

Pure numpy; all randomness comes from the solver's seeded generator, so ``solve(..., seed=s)``
is reproducible. Selection, crossover and mutation are replaceable: pass a registered name or
your own callable (signatures and registries in :mod:`metku.optimization.solvers.ga_operators`).
Constraints are handled by Deb's feasibility rules (default), a static penalty, or a custom
``penalty`` function.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np

from metku.optimization.adapter import DesignEvaluator, Evaluation
from metku.optimization.optimzation_enums import (ConstraintHandling, CrossoverMethod,
                                                  MutationMethod, SelectionMethod)
from metku.optimization.solvers.ga_operators import (CROSSOVERS, MUTATIONS, SELECTIONS,
                                                     GAContext)
from metku.optimization.solvers.optsolver import DEFAULT_MAXITER, OptSolver
from metku.optimization.variable_space import VariableSpace

logger = logging.getLogger(__name__)


@dataclass(slots=True)
class GAOptions:
    """Options of :class:`GA`.

    :param pop_size: population size
    :param generations: generation limit when ``solve`` gets no ``maxiter``
    :param mutation_rate: probability that a gene is mutated
    :param crossover_rate: probability that a pair of parents is recombined
    :param elite: number of best designs copied unchanged into the next generation
    :param selection: parent selection: ``"tournament"``, ``"roulette"``, ``"rank"``,
        ``"truncation"``, another registered name or ``selection(scores, n, rng, ctx, **params)``
    :param crossover: ``"one_point"``, ``"two_point"``, ``"uniform"``, ``"blend"``, ``"mixed"``,
        another registered name or ``crossover(a, b, rng, ctx, **params) -> (c1, c2)``
    :param mutation: ``"neighbour"``, ``"uniform"``, ``"gaussian"``, another registered name or
        ``mutation(pop, rng, ctx, rate, **params) -> pop``
    :param selection_params: keyword arguments of the selection operator
    :param crossover_params: keyword arguments of the crossover operator
    :param mutation_params: keyword arguments of the mutation operator
    :param tournament: tournament size when ``selection`` is ``"tournament"`` (overridden by
        ``selection_params["size"]``)
    :param constraint_handling: ``"deb"`` (feasibility rules) or ``"static"``
        (``f + penalty_factor * total violation``)
    :param penalty_factor: factor of the static penalty (same unit as the objective)
    :param penalty: ``penalty(violations) -> float`` added to the objective instead of the
        constraint handling above (``violations`` are non-negative, 0 = satisfied)
    :param seed: seed used when ``solve`` is called without ``seed``
    :param max_evals: stop after this many evaluations have been requested (repeated designs
        count again; see ``OptimizationResult.n_evals``)
    :param restart_after: generations without improvement after which the population is
        replaced by random designs (the ``elite`` best are kept); ``None`` = never
    :param replacement: ``"generational"`` (offspring replace the population except for the
        ``elite`` best) or ``"plus"`` ((mu + lambda): the best ``pop_size`` distinct designs of
        parents and offspring survive; ``elite`` is then implied)
    :param first_improvement: stop as soon as the best design improves on the starting design
    :param patience: stop after this many generations without improvement
    """

    pop_size: int = 30
    generations: int | None = None
    mutation_rate: float = 0.2
    crossover_rate: float = 0.8
    elite: int = 3
    selection: str | SelectionMethod | Callable[..., Any] = SelectionMethod.TOURNAMENT
    crossover: str | CrossoverMethod | Callable[..., Any] = CrossoverMethod.MIXED
    mutation: str | MutationMethod | Callable[..., Any] = MutationMethod.GAUSSIAN
    selection_params: dict | None = None
    crossover_params: dict | None = None
    mutation_params: dict | None = None
    tournament: int = 3
    constraint_handling: str | ConstraintHandling = ConstraintHandling.DEB
    penalty_factor: float = 1e3
    penalty: Callable[[np.ndarray], float] | None = None
    seed: int | None = None
    max_evals: int | None = None
    restart_after: int | None = None
    replacement: str = "generational"
    first_improvement: bool = False
    patience: int = 30


class GA(OptSolver):
    """Genetic algorithm (see the module docstring)."""

    Options = GAOptions
    name = "ga"

    def __init__(self, options: GAOptions | None = None, **overrides: Any) -> None:
        super().__init__(options, **overrides)
        opts = self.options
        if opts.pop_size < 2:
            raise ValueError("pop_size must be at least 2")
        if not 0 <= opts.elite <= opts.pop_size:
            raise ValueError("elite must be between 0 and pop_size")
        for name in ("mutation_rate", "crossover_rate"):
            if not 0.0 <= getattr(opts, name) <= 1.0:
                raise ValueError(f"{name} must be in [0, 1]")
        if opts.replacement not in ("generational", "plus"):
            raise ValueError("replacement must be 'generational' or 'plus'")
        self.pop_size = opts.pop_size
        self.handling = ConstraintHandling(opts.constraint_handling)
        self._select = SELECTIONS.get(opts.selection)
        self._cross = CROSSOVERS.get(opts.crossover)
        self._mutate = MUTATIONS.get(opts.mutation)
        self._select_kw = dict(opts.selection_params or {})
        if self._select is SELECTIONS.get(SelectionMethod.TOURNAMENT):
            self._select_kw.setdefault("size", opts.tournament)
        self._cross_kw = dict(opts.crossover_params or {})
        self._mutate_kw = dict(opts.mutation_params or {})

    def solve(self, problem, x0=None, maxiter: int = -1, maxtime: float = -1,
              seed: int | None = None, **kwargs):
        return super().solve(problem, x0=x0, maxiter=maxiter, maxtime=maxtime,
                             seed=self.options.seed if seed is None else seed, **kwargs)

    # ----------------------------------------------------------------- helpers
    def _penalty(self):
        opts = self.options
        if opts.penalty is not None:
            return opts.penalty
        if self.handling is ConstraintHandling.STATIC:
            factor = opts.penalty_factor
            return lambda viol: factor * float(np.sum(viol))
        return None

    def _scores(self, evals: list[Evaluation]) -> np.ndarray:
        """Lower-is-better score per design; Deb's rule: feasible = objective, infeasible =
        worst feasible objective + total violation."""
        if self._penalty() is not None:
            return np.array([ev.rank[1] for ev in evals])
        feasible = [ev.f for ev in evals if ev.feasible]
        worst = max(feasible) if feasible else 0.0
        return np.array([ev.f if ev.feasible else worst + ev.violation for ev in evals])

    def _offspring(self, pop, scores, count, ctx):
        opts = self.options
        pairs = (count + 1) // 2
        idx = np.asarray(self._select(scores, 2 * pairs, self.rng, ctx, **self._select_kw))
        if idx.shape != (2 * pairs,) or not np.issubdtype(idx.dtype, np.integer) \
                or idx.min() < 0 or idx.max() >= len(pop):
            raise ValueError(f"selection must return {2 * pairs} indices into the population")
        a, b = pop[idx[:pairs]], pop[idx[pairs:]]
        c1, c2 = a.copy(), b.copy()
        do = self.rng.random(pairs) < opts.crossover_rate
        if do.any():
            r1, r2 = self._cross(a[do], b[do], self.rng, ctx, **self._cross_kw)
            r1, r2 = np.asarray(r1, dtype=float), np.asarray(r2, dtype=float)
            if r1.shape != a[do].shape or r2.shape != r1.shape:
                raise ValueError(f"crossover must return two arrays of shape {a[do].shape}")
            c1[do], c2[do] = r1, r2
        kids = np.vstack((c1, c2))[:count]
        mutated = np.asarray(self._mutate(kids, self.rng, ctx, opts.mutation_rate,
                                          **self._mutate_kw), dtype=float)
        if mutated.shape != kids.shape:
            raise ValueError(f"mutation must return an array of shape {kids.shape}")
        return ctx.snap(mutated)

    # ----------------------------------------------------------------------- run
    def _survivors(self, evaluate, pool: np.ndarray, pool_evals: list[Evaluation],
                   ctx: GAContext) -> tuple[np.ndarray, list[Evaluation]]:
        """The best ``pop_size`` distinct designs of ``pool`` (parents and offspring) with their
        evaluations (``pool_evals`` are those of ``pool``)."""
        keep = np.sort(np.unique(pool, axis=0, return_index=True)[1])
        pool, pool_evals = pool[keep], [pool_evals[i] for i in keep]
        order = np.argsort(self._scores(pool_evals), kind="stable")[:self.pop_size]
        best, evals = pool[order], [pool_evals[i] for i in order]
        if len(best) < self.pop_size:  # the pool has fewer distinct designs than the population
            extra = ctx.sample(self.rng, self.pop_size - len(best))
            best = np.vstack((best, extra))
            evals += [evaluate(x) for x in extra]
        return best, evals

    def _solve(self, problem, x0=None, maxiter: int = -1, maxtime: float = -1, verb: bool = False,
               **_ignored):
        opts = self.options
        maxiter = maxiter if maxiter > 0 else (opts.generations or DEFAULT_MAXITER)
        space = VariableSpace(problem.vars)
        evaluate = DesignEvaluator(problem, self._penalty())
        ctx = GAContext.from_space(space, max_generations=maxiter)

        pop = ctx.sample(self.rng, opts.pop_size)
        if x0 is not None:
            pop[0] = space.snap(self.initial_point(x0))
        evals: list[Evaluation] = [evaluate(x) for x in pop]
        start_rank = evals[0].rank if x0 is not None else None

        best_rank, best_i = min((ev.rank, i) for i, ev in enumerate(evals))
        best_x, best_ev = pop[best_i].copy(), evals[best_i]
        self._note(best_x, best_ev)
        stagnant = since_gain = 0

        for gen in range(maxiter):
            if self.time_is_up():
                self.message = "time limit reached"
                break
            self.n_iter = gen + 1
            if opts.max_evals is not None and evaluate.n_requests >= opts.max_evals:
                self.message = "evaluation limit reached"
                break
            scores = self._scores(evals)
            order = np.argsort(scores, kind="stable")
            elite = pop[order[:opts.elite]]
            elite_evals = [evals[k] for k in order[:opts.elite]]
            if opts.restart_after and since_gain >= opts.restart_after:
                pop = np.vstack((elite, ctx.sample(self.rng, opts.pop_size - opts.elite)))
                evals = elite_evals + [evaluate(x) for x in pop[len(elite):]]
                since_gain = 0
            elif opts.replacement == "plus":
                kids = self._offspring(pop, scores, opts.pop_size, ctx.at(gen))
                kid_evals = [evaluate(x) for x in kids]
                pop, evals = self._survivors(evaluate, np.vstack((pop, kids)),
                                             evals + kid_evals, ctx)
            else:
                kids = self._offspring(pop, scores, opts.pop_size - opts.elite, ctx.at(gen))
                pop = np.vstack((elite, kids))
                evals = elite_evals + [evaluate(x) for x in kids]

            rank, i = min((ev.rank, k) for k, ev in enumerate(evals))
            since_gain += 1
            if rank < best_rank:
                best_rank, best_x, best_ev = rank, pop[i].copy(), evals[i]
                self._note(best_x, best_ev)
                stagnant = since_gain = 0
            else:
                stagnant += 1
            shown = self.best_f if self.best_x is not None else best_ev.f  # feasible if known
            self.history.append(shown)
            if verb:
                logger.info("generation %d: best f = %.6g violation = %.3g evals = %d", gen + 1,
                            shown, best_ev.violation, evaluate.n_requests)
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
