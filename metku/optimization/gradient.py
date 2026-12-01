"""Derivative providers for gradient based solvers.

A solver never differentiates a domain model itself. It asks a :class:`GradientProvider` for
the gradient of the objective and the Jacobian of the constraints at ``x``. The provider only
sees a :class:`FunctionSet`: plain callables, the variable bounds and, optionally, analytic
derivatives. Nothing here knows about frameworks, structures or finite element models, so the
same solver runs on any problem that can be expressed as callables.

* :class:`FiniteDifference` - forward or central differences with a relative step, per-variable
  scale, bound-aware one-sided fallback, memoisation of evaluations, an evaluation counter and
  an injectable ``map`` for parallel evaluation. Analytic derivatives supplied by the problem
  take precedence; only the missing ones are differentiated numerically.

Counting. One *evaluation* is one request for ``(f, g)`` at one point. ``n_evals`` counts every
request the provider serves, gradient evaluations included, and gives the memoisation cache no
credit: a request answered from the cache still counts (``cache_hits`` says how many). The only
requests that are not made are those the algorithm does not need: the base point of a gradient
is evaluated once, not once per variable, and ``linearize(..., known=(f, g))`` reuses values the
caller already has instead of asking again. Hence a gradient costs ``n`` evaluations (forward,
base point known), ``n + 1`` (forward, base point not yet evaluated) or ``2 n`` (central), where
``n`` is the number of variables with a non-empty range that need a numerical derivative (a
variable at a bound is differenced one-sidedly with a single evaluation, also in the central
scheme).

* :class:`AnalyticGradient` - uses the supplied derivatives only and fails if one is missing.
"""

from __future__ import annotations

import logging
from collections import OrderedDict
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from typing import Protocol, runtime_checkable

import numpy as np

from metku.optimization.optimzation_enums import DifferenceScheme

logger = logging.getLogger(__name__)

Vector = np.ndarray
MapFunction = Callable[[Callable[[Vector], tuple[float, Vector]], Sequence[Vector]], Iterable]

_DEFAULT_REL_STEP = {DifferenceScheme.FORWARD: 1e-6, DifferenceScheme.CENTRAL: 1e-5}


class GradientError(ValueError):
    """Raised when a provider cannot deliver the requested derivatives."""


@dataclass(slots=True)
class FunctionSet:
    """The only view of a problem that a :class:`GradientProvider` gets.

    ``objective(x)`` returns a float and ``constraints(x)`` an array of ``n_constraints`` values
    (raw ``g(x)``; the sense of each constraint is the solver's business). ``objective_gradient``
    and ``constraint_gradients[j]`` are optional analytic derivatives. ``fixed_step[i]`` (finite)
    overrides the step of variable ``i``, e.g. 1 for integer variables; ``scale[i]`` is the
    magnitude used in the relative step ``rel_step * max(|x_i|, scale_i)``. ``on_hit(x)`` is
    called whenever a provider answers a request from its cache, so that the caller's evaluation
    counter can include it.
    """

    objective: Callable[[Vector], float]
    lb: Vector
    ub: Vector
    constraints: Callable[[Vector], Vector] | None = None
    n_constraints: int = 0
    objective_gradient: Callable[[Vector], Vector] | None = None
    constraint_gradients: Sequence[Callable[[Vector], Vector] | None] | None = None
    fixed_step: Vector | None = None
    scale: Vector | None = None
    on_hit: Callable[[Vector], None] | None = None

    @property
    def n(self) -> int:
        return len(self.lb)

    def evaluate(self, x: Vector) -> tuple[float, Vector]:
        f = float(self.objective(x))
        if self.constraints is None or self.n_constraints == 0:
            return f, np.zeros(0)
        return f, np.asarray(self.constraints(x), dtype=float).reshape(-1)

    def analytic_constraint_rows(self) -> list[bool]:
        grads = self.constraint_gradients
        return [grads is not None and grads[j] is not None for j in range(self.n_constraints)]


@dataclass(slots=True)
class Linearization:
    """Values and first derivatives at one point: ``g(x + d) ~ g + jac_g @ d``."""

    f: float
    g: Vector
    grad_f: Vector
    jac_g: Vector


@runtime_checkable
class GradientProvider(Protocol):
    """Source of first derivatives; ``n_evals`` counts the point evaluations requested of the
    function set, cache hits included (see the module docstring)."""

    n_evals: int

    def evaluate(self, fs: FunctionSet, x: Vector) -> tuple[float, Vector]:
        """Return ``(f, g)`` at ``x``."""
        ...

    def gradients(self, fs: FunctionSet, x: Vector) -> tuple[Vector, Vector]:
        """Return ``(grad_f, jac_g)`` with ``jac_g`` of shape ``(n_constraints, n)``."""
        ...

    def linearize(
        self, fs: FunctionSet, x: Vector, known: tuple[float, Vector] | None = None
    ) -> Linearization:
        """Return values and derivatives at ``x``; ``known = (f, g)`` avoids evaluating ``x``."""
        ...


class AnalyticGradient:
    """Provider that relies on analytic derivatives only."""

    def __init__(self) -> None:
        self.n_evals = 0

    def gradients(self, fs: FunctionSet, x: Vector) -> tuple[Vector, Vector]:
        x = np.asarray(x, dtype=float)
        if fs.objective_gradient is None:
            raise GradientError("the problem supplies no objective gradient")
        rows = fs.analytic_constraint_rows()
        if not all(rows):
            raise GradientError("the problem supplies no gradient for some constraints")
        grad_f = np.asarray(fs.objective_gradient(x), dtype=float)
        jac = np.zeros((fs.n_constraints, fs.n))
        for j in range(fs.n_constraints):
            jac[j] = fs.constraint_gradients[j](x)
        return grad_f, jac

    def evaluate(self, fs: FunctionSet, x: Vector) -> tuple[float, Vector]:
        self.n_evals += 1
        return fs.evaluate(np.asarray(x, dtype=float))

    def linearize(
        self, fs: FunctionSet, x: Vector, known: tuple[float, Vector] | None = None
    ) -> Linearization:
        x = np.asarray(x, dtype=float)
        grad_f, jac = self.gradients(fs, x)
        f, g = known if known is not None else self.evaluate(fs, x)
        return Linearization(f, np.asarray(g, dtype=float), grad_f, jac)


class FiniteDifference:
    """Forward or central finite differences with memoisation.

    :param scheme: ``forward`` (n + 1 evaluations, n when f(x) is known) or ``central``
        (2 n evaluations, f(x) not needed)
    :param rel_step: relative step; default 1e-6 (forward) or 1e-5 (central)
    :param scale: scalar or per-variable magnitude used when ``|x_i|`` is small; overrides
        ``FunctionSet.scale``; default 1
    :param cache_size: number of evaluated points remembered (0 disables the cache)
    :param map_fn: ``map_fn(fun, points)`` returning the results in order; inject e.g.
        ``Executor.map`` for parallel evaluation. The function set must then be safe to call
        concurrently (a problem that mutates a shared model is not).

    Steps are shortened or flipped to stay inside the bounds, so the objective is never
    evaluated outside ``[lb, ub]``: at a limit the one-sided difference towards the interior is
    used (also for ``central``).

    ``n_evals`` counts all requests (``n_calls`` of them reached the function set,
    ``cache_hits`` were answered from the cache); the cache saves time, not count.
    """

    def __init__(
        self,
        scheme: DifferenceScheme | str = DifferenceScheme.FORWARD,
        rel_step: float | None = None,
        scale: float | Sequence[float] | None = None,
        cache_size: int = 256,
        map_fn: MapFunction | None = None,
    ) -> None:
        self.scheme = DifferenceScheme(scheme)
        self.rel_step = _DEFAULT_REL_STEP[self.scheme] if rel_step is None else float(rel_step)
        if self.rel_step <= 0:
            raise ValueError("rel_step must be positive")
        self.scale = scale
        self.cache_size = int(cache_size)
        self.map_fn: MapFunction = map_fn if map_fn is not None else _serial_map
        self.n_evals = 0  # requests served, cache hits included
        self.n_calls = 0  # requests that reached the function set
        self.cache_hits = 0
        self._cache: OrderedDict[bytes, tuple[float, Vector]] = OrderedDict()
        self._cache_owner: FunctionSet | None = None

    def clear_cache(self) -> None:
        self._cache.clear()

    def evaluate(self, fs: FunctionSet, x: Vector) -> tuple[float, Vector]:
        """Memoised evaluation of ``(f, g)`` at ``x``."""
        return self._evaluate_many(fs, [np.asarray(x, dtype=float)])[0]

    def _evaluate_many(
        self, fs: FunctionSet, points: Sequence[Vector]
    ) -> list[tuple[float, Vector]]:
        if fs is not self._cache_owner:  # memoised values belong to one function set only
            self._cache.clear()
            self._cache_owner = fs
        keys = [p.tobytes() for p in points]
        missing: dict[bytes, Vector] = {}
        counted: set[bytes] = set()
        for key, p in zip(keys, points):
            if key in self._cache:  # a point repeated inside one batch is one request
                if key not in counted:
                    counted.add(key)
                    self.cache_hits += 1
                    self.n_evals += 1
                    if fs.on_hit is not None:
                        fs.on_hit(p)
                self._cache.move_to_end(key)
            elif key not in missing:
                missing[key] = p
        if missing:
            results = list(self.map_fn(fs.evaluate, [p.copy() for p in missing.values()]))
            self.n_calls += len(results)
            self.n_evals += len(results)
            fresh = dict(zip(missing.keys(), results))
        else:
            fresh = {}
        out = []
        for key in keys:
            out.append(self._cache[key] if key in self._cache else fresh[key])
        if self.cache_size > 0:
            for key, val in fresh.items():
                self._cache[key] = val
            while len(self._cache) > self.cache_size:
                self._cache.popitem(last=False)
        return out

    def _steps(self, fs: FunctionSet, x: Vector) -> Vector:
        scale = self.scale if self.scale is not None else fs.scale
        scale = (
            np.ones(fs.n)
            if scale is None
            else np.broadcast_to(np.asarray(scale, dtype=float), (fs.n,))
        )
        h = self.rel_step * np.maximum(np.abs(x), scale)
        if fs.fixed_step is not None:
            fixed = np.asarray(fs.fixed_step, dtype=float)
            h = np.where(np.isfinite(fixed), np.abs(fixed), h)
        return h

    def _plan(self, fs: FunctionSet, x: Vector):
        """Per variable: ``(index, [(point, weight)...])``; the derivative is the weighted sum."""
        h = self._steps(fs, x)
        plan = []
        for i in range(fs.n):
            lo, hi = fs.lb[i], fs.ub[i]
            if not hi > lo:
                continue
            hi_room, lo_room = hi - x[i], x[i] - lo
            hi_i = h[i]
            if self.scheme is DifferenceScheme.CENTRAL and hi_room >= hi_i and lo_room >= hi_i:
                terms = [
                    (self._shift(x, i, hi_i), 1.0 / (2 * hi_i)),
                    (self._shift(x, i, -hi_i), -1.0 / (2 * hi_i)),
                ]
                # keep the actual increments exact despite rounding in x +/- h
                up, dn = terms[0][0][i] - x[i], x[i] - terms[1][0][i]
                terms = [(terms[0][0], 1.0 / (up + dn)), (terms[1][0], -1.0 / (up + dn))]
            else:
                step = hi_i
                if hi_room < step:
                    if lo_room >= step:
                        step = -step
                    else:
                        step = hi_room if hi_room >= lo_room else -lo_room
                xs = self._shift(x, i, step)
                actual = xs[i] - x[i]
                terms = [(xs, 1.0 / actual), (x, -1.0 / actual)]
            plan.append((i, terms))
        return plan

    @staticmethod
    def _shift(x: Vector, i: int, delta: float) -> Vector:
        xs = x.copy()
        xs[i] += delta
        return xs

    def gradients(
        self, fs: FunctionSet, x: Vector, base: tuple[float, Vector] | None = None
    ) -> tuple[Vector, Vector]:
        """Gradient of ``f`` and Jacobian of ``g`` at ``x``; ``base = (f, g)`` at ``x`` saves the
        forward scheme its base-point evaluation."""
        x = np.asarray(x, dtype=float)
        n, m = fs.n, fs.n_constraints
        grad_f = np.zeros(n)
        jac = np.zeros((m, n))

        need_f = fs.objective_gradient is None
        if not need_f:
            grad_f = np.asarray(fs.objective_gradient(x), dtype=float)
        analytic = fs.analytic_constraint_rows()
        for j in range(m):
            if analytic[j]:
                jac[j] = fs.constraint_gradients[j](x)
        need_rows = [j for j in range(m) if not analytic[j]]
        if not need_f and not need_rows:
            return grad_f, jac

        plan = self._plan(fs, x)
        points = [p for _, terms in plan for p, _ in terms if base is None or p is not x]
        values = self._evaluate_many(fs, points) if points else []
        k = 0
        for i, terms in plan:
            fd_f, fd_g = 0.0, np.zeros(m)
            for p, weight in terms:
                if base is not None and p is x:
                    f_val, g_val = base[0], np.asarray(base[1], dtype=float)
                else:
                    f_val, g_val = values[k]
                    k += 1
                fd_f += weight * f_val
                if m:
                    fd_g = fd_g + weight * g_val
            if need_f:
                grad_f[i] = fd_f
            for j in need_rows:
                jac[j, i] = fd_g[j]
        return grad_f, jac

    def linearize(
        self, fs: FunctionSet, x: Vector, known: tuple[float, Vector] | None = None
    ) -> Linearization:
        """Values and derivatives at ``x``: ``n + 1`` evaluations (forward) or ``2 n + 1``
        (central); with ``known = (f, g)`` the evaluation of ``x`` itself is saved."""
        x = np.asarray(x, dtype=float)
        f, g = known if known is not None else self.evaluate(fs, x)
        g = np.asarray(g, dtype=float)
        grad_f, jac = self.gradients(fs, x, base=(f, g))
        return Linearization(f, g.copy(), grad_f, jac)


def _serial_map(fun, points):
    return map(fun, points)


def resolve_gradient(spec: GradientProvider | DifferenceScheme | str | None) -> GradientProvider:
    """Provider from an instance, a scheme name (``"forward"``/``"central"``) or ``None``."""
    if spec is None:
        return FiniteDifference()
    if isinstance(spec, (str, DifferenceScheme)):
        return FiniteDifference(scheme=spec)
    if isinstance(spec, GradientProvider):
        return spec
    raise TypeError(f"not a gradient provider: {spec!r}")
