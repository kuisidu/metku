"""Pluggable operators of the genetic algorithm: selection, crossover and mutation.

Populations are float arrays of shape ``(size, n_genes)``; one gene is one design variable (the
value itself, a catalogue value for discrete variables). All randomness comes from the numpy
``Generator`` the solver passes in. The GA snaps every operator result to the allowed values
(bounds, integers, catalogue), so an operator may return anything inside or near the bounds.

Operator signatures (extra keyword arguments come from ``GAOptions.*_params``)::

    selection(scores, n, rng, ctx, **params)        -> int array (n,)      parent indices
    crossover(a, b, rng, ctx, **params)             -> (c1, c2)            arrays like a and b
    mutation(pop, rng, ctx, rate, **params)         -> array like pop

* ``scores``: float array, **lower is better**; it already folds in the constraint handling
  (feasible designs score their objective, infeasible ones worse than every feasible design).
* ``a``, ``b``: parents, row ``k`` of ``a`` is paired with row ``k`` of ``b``.
* ``rate``: the gene mutation probability ``GAOptions.mutation_rate``.
* ``ctx``: :class:`GAContext` with the bounds, variable kinds and catalogue values per gene.

Pass an operator to ``GA`` by registered name (``GA(crossover="two_point")``) or as a callable
(``GA(mutation=my_mutation, mutation_params={"strength": 2})``); ``register_selection``,
``register_crossover`` and ``register_mutation`` add names.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np

from metku.optimization.variable_space import VariableSpace

Selection = Callable[..., np.ndarray]
Crossover = Callable[..., tuple[np.ndarray, np.ndarray]]
Mutation = Callable[..., np.ndarray]


@dataclass(frozen=True, slots=True)
class GAContext:
    """What an operator may know about the search space (read only).

    :param lb: lower bound per gene
    :param ub: upper bound per gene
    :param integer: gene is an integer / index / binary variable
    :param discrete: gene takes one of ``values[i]`` (sorted, unique, inside the bounds)
    :param values: allowed values of discrete genes, ``None`` for the others
    :param generation: current generation (0 = initial population), for schedules
    :param max_generations: generation limit of the run
    """

    lb: np.ndarray
    ub: np.ndarray
    integer: np.ndarray
    discrete: np.ndarray
    values: tuple[np.ndarray | None, ...]
    generation: int = 0
    max_generations: int = 0

    @classmethod
    def from_space(
        cls, space: VariableSpace, generation: int = 0, max_generations: int = 0
    ) -> GAContext:
        return cls(
            space.lb,
            space.ub,
            space.integer,
            space.discrete,
            tuple(space.levels),
            generation,
            max_generations,
        )

    def at(self, generation: int) -> GAContext:
        return dataclasses.replace(self, generation=generation)

    @property
    def n(self) -> int:
        return len(self.lb)

    def level_index(self, i: int, x: np.ndarray) -> np.ndarray:
        """Index of the catalogue value of discrete gene ``i`` nearest to each ``x``."""
        lv = self.values[i]
        if len(lv) == 1:
            return np.zeros(np.shape(x), dtype=int)
        pos = np.clip(np.searchsorted(lv, x), 1, len(lv) - 1)
        return np.where(np.abs(x - lv[pos - 1]) <= np.abs(lv[pos] - x), pos - 1, pos)

    def snap(self, pop: np.ndarray) -> np.ndarray:
        """Nearest allowed value of every gene (bounds, integers, catalogue)."""
        out = np.clip(np.asarray(pop, dtype=float), self.lb, self.ub)
        for i in range(self.n):
            if self.discrete[i]:
                out[..., i] = self.values[i][self.level_index(i, out[..., i])]
            elif self.integer[i]:
                out[..., i] = np.clip(
                    np.rint(out[..., i]), np.ceil(self.lb[i]), np.floor(self.ub[i])
                )
        return out

    def sample(self, rng: np.random.Generator, size: int) -> np.ndarray:
        """``size`` random designs, uniform over the allowed values of every gene."""
        pop = np.empty((size, self.n))
        for i in range(self.n):
            pop[:, i] = self.sample_gene(rng, i, size)
        return pop

    def sample_gene(self, rng: np.random.Generator, i: int, size: int) -> np.ndarray:
        """``size`` random allowed values of gene ``i``."""
        if self.discrete[i]:
            return rng.choice(self.values[i], size)
        if self.integer[i]:
            return rng.integers(
                int(np.ceil(self.lb[i])), int(np.floor(self.ub[i])) + 1, size
            ).astype(float)
        return rng.uniform(self.lb[i], self.ub[i], size)


class OperatorRegistry:
    """Name -> operator mapping for one kind of operator (names ignore case, ``-`` = ``_``)."""

    def __init__(self, kind: str) -> None:
        self.kind = kind
        self._ops: dict[str, Callable] = {}

    @staticmethod
    def _key(name: Any) -> str:
        return str(name).strip().lower().replace("-", "_")

    def register(self, name: str, fn: Callable | None = None, *, replace: bool = False):
        """Register ``fn`` as ``name``; usable as a decorator ``@register_x("name")``."""

        def add(func: Callable) -> Callable:
            key = self._key(name)
            if key in self._ops and not replace:
                raise ValueError(f"{self.kind} {name!r} is already registered")
            if not callable(func):
                raise TypeError(f"{self.kind} must be callable")
            self._ops[key] = func
            return func

        return add if fn is None else add(fn)

    def names(self) -> list[str]:
        return sorted(self._ops)

    def get(self, spec: str | Callable) -> Callable:
        """The operator registered as ``spec``; a callable is returned unchanged."""
        if not isinstance(spec, str) and callable(spec):
            return spec
        if not isinstance(spec, str):
            raise TypeError(
                f"{self.kind} must be a registered name or a callable, not {type(spec).__name__}"
            )
        try:
            return self._ops[self._key(spec)]
        except KeyError:
            raise ValueError(
                f"unknown {self.kind} {spec!r}; registered: {', '.join(self.names())}"
            ) from None


SELECTIONS = OperatorRegistry("selection")
CROSSOVERS = OperatorRegistry("crossover")
MUTATIONS = OperatorRegistry("mutation")
register_selection = SELECTIONS.register
register_crossover = CROSSOVERS.register
register_mutation = MUTATIONS.register


# ----------------------------------------------------------------------------- selection
@register_selection("tournament")
def tournament(scores, n, rng, ctx, size: int = 3):
    """Best of ``size`` random designs, ``n`` times."""
    cand = rng.integers(0, len(scores), (n, max(1, int(size))))
    return cand[np.arange(n), np.argmin(scores[cand], axis=1)]


@register_selection("roulette")
def roulette(scores, n, rng, ctx):
    """Probability proportional to the distance from the worst score (fitness proportionate)."""
    w = scores.max() - scores
    total = w.sum()
    p = w / total if total > 0 else None
    return rng.choice(len(scores), n, p=p)


@register_selection("rank")
def rank(scores, n, rng, ctx, pressure: float = 1.5):
    """Linear ranking: the best gets ``pressure`` times the average probability (1 < p <= 2)."""
    size = len(scores)
    position = np.empty(size)
    position[np.argsort(scores, kind="stable")] = np.arange(size)
    p = (2.0 - pressure) + 2.0 * (pressure - 1.0) * (size - 1 - position) / max(1, size - 1)
    return rng.choice(size, n, p=p / p.sum())


@register_selection("truncation")
def truncation(scores, n, rng, ctx, fraction: float = 0.5):
    """Uniformly from the best ``fraction`` of the population."""
    keep = min(len(scores), max(2, int(np.ceil(fraction * len(scores)))))
    return rng.choice(np.argsort(scores, kind="stable")[:keep], n)


# ----------------------------------------------------------------------------- crossover
def _exchange(a, b, mask):
    return np.where(mask, b, a), np.where(mask, a, b)


@register_crossover("one_point")
def one_point(a, b, rng, ctx):
    """Genes from a random cut onwards are exchanged."""
    cut = rng.integers(1, max(2, ctx.n), len(a))
    return _exchange(a, b, np.arange(ctx.n)[None, :] >= cut[:, None])


@register_crossover("two_point")
def two_point(a, b, rng, ctx):
    """The genes between two random cuts are exchanged."""
    cuts = np.sort(rng.integers(0, ctx.n + 1, (len(a), 2)), axis=1)
    idx = np.arange(ctx.n)[None, :]
    return _exchange(a, b, (idx >= cuts[:, :1]) & (idx < cuts[:, 1:]))


@register_crossover("uniform")
def uniform(a, b, rng, ctx, swap_prob: float = 0.5):
    """Every gene is exchanged with probability ``swap_prob``."""
    return _exchange(a, b, rng.random(a.shape) < swap_prob)


def _blend(a, b, rng, alpha):
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    d = alpha * (hi - lo)
    return (rng.uniform(lo - d, hi + d), rng.uniform(lo - d, hi + d))


@register_crossover("blend")
def blend(a, b, rng, ctx, alpha: float = 0.25):
    """BLX-alpha: children uniform in the parents' interval widened by ``alpha`` on both sides
    (values are snapped to integers / catalogue values afterwards)."""
    return _blend(a, b, rng, alpha)


@register_crossover("mixed")
def mixed(a, b, rng, ctx, swap_prob: float = 0.5, alpha: float = 0.25):
    """Uniform exchange for integer and discrete genes, BLX-alpha for continuous ones."""
    c1, c2 = uniform(a, b, rng, ctx, swap_prob)
    d1, d2 = _blend(a, b, rng, alpha)
    cont = ~(ctx.integer | ctx.discrete)
    return np.where(cont, d1, c1), np.where(cont, d2, c2)


# ------------------------------------------------------------------------------ mutation
def _hits(pop, rng, rate):
    return rng.random(pop.shape) < rate


@register_mutation("uniform")
def uniform_reset(pop, rng, ctx, rate):
    """A mutated gene gets a random allowed value anywhere in its range."""
    out = pop.copy()
    hit = _hits(pop, rng, rate)
    for i in range(ctx.n):
        rows = np.flatnonzero(hit[:, i])
        if len(rows):
            out[rows, i] = ctx.sample_gene(rng, i, len(rows))
    return out


@register_mutation("neighbour")
def neighbour(pop, rng, ctx, rate, steps: int = 1, sigma: float = 0.1, decay: float = 0.97):
    """Discrete and integer genes move 1..``steps`` allowed values up or down; continuous genes
    get a Gaussian step of ``sigma`` x range, shrinking by ``decay`` per generation (>= 5 %)."""
    out = pop.copy()
    hit = _hits(pop, rng, rate)
    shrink = max(0.05, decay**ctx.generation)
    for i in range(ctx.n):
        rows = np.flatnonzero(hit[:, i])
        if not len(rows):
            continue
        if ctx.discrete[i] or ctx.integer[i]:
            move = rng.integers(1, max(1, int(steps)) + 1, len(rows)) * rng.choice(
                [-1, 1], len(rows)
            )
            if ctx.discrete[i]:
                lv = ctx.values[i]
                pos = ctx.level_index(i, pop[rows, i])
                idx = pos + move
                idx = np.where((idx < 0) | (idx >= len(lv)), pos - move, idx)  # bounce off the ends
                out[rows, i] = lv[np.clip(idx, 0, len(lv) - 1)]
            else:
                new = pop[rows, i] + move
                out[rows, i] = np.where(
                    (new < ctx.lb[i]) | (new > ctx.ub[i]), pop[rows, i] - move, new
                )
        else:
            out[rows, i] = pop[rows, i] + rng.normal(
                0.0, sigma * shrink * (ctx.ub[i] - ctx.lb[i]), len(rows)
            )
    return out


@register_mutation("gaussian")
def gaussian(pop, rng, ctx, rate, sigma: float = 0.1, decay: float = 1.0):
    """Gaussian step of ``sigma`` x range of the gene (for discrete genes of the catalogue index
    range, at least one position), shrinking by ``decay`` per generation."""
    out = pop.copy()
    hit = _hits(pop, rng, rate)
    shrink = decay**ctx.generation
    for i in range(ctx.n):
        rows = np.flatnonzero(hit[:, i])
        if not len(rows):
            continue
        if ctx.discrete[i]:
            lv = ctx.values[i]
            step = rng.normal(0.0, max(1.0, sigma * shrink * len(lv)), len(rows))
            idx = np.clip(
                ctx.level_index(i, pop[rows, i]) + np.rint(step).astype(int), 0, len(lv) - 1
            )
            out[rows, i] = lv[idx]
        else:
            span = sigma * shrink * (ctx.ub[i] - ctx.lb[i])
            out[rows, i] = pop[rows, i] + rng.normal(
                0.0, max(1.0, span) if ctx.integer[i] else span, len(rows)
            )
    return out
