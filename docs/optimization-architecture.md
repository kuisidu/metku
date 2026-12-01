# Optimization architecture

`metku.optimization` is a generic, domain-free optimization core. It never imports raami,
members or FEM code (enforced by `tests/fem_and_optcore/test_optimization_independence.py` and
an import-linter contract). A structural model reaches it only through an adapter that
exposes plain callables.

## Layers

```
domain adapter     metku.optimization_problems / your code: builds an OptimizationProblem
                   (variables, objective, constraints) around a truss, frame, FE model, ...
-------------------------------------------------------------------------------------------
solvers            SLP  MISLP  GA  VNS  DiscreteVNS  SLSQP  COBYLA  TrustRegionConstr  ...
                   all subclasses of OptSolver, found through the registry
-------------------------------------------------------------------------------------------
gradient.py        GradientProvider (FiniteDifference, AnalyticGradient) over a FunctionSet
adapter.py         OptimizationProblem -> FunctionSet, constraint normalisation, DesignEvaluator
variable_space.py  allowed values / sampling / moves for continuous, integer, discrete variables
-------------------------------------------------------------------------------------------
structopt.py, variables.py, constraints.py, objective.py   the problem description
```

## The OptSolver contract

```python
result = solver.solve(problem, x0=None, maxiter=-1, maxtime=-1, seed=None, **solver_kwargs)
```

`solve` is implemented once in `OptSolver` (seeding, timing, counting objective evaluations,
feasibility check); a solver implements `_solve` and leaves its findings in `best_x`, `best_f`
and `history`. The returned `OptimizationResult` has `x`, `f`, `feasible`, `max_violation`,
`n_iter`, `n_evals` and `n_distinct` (see *Counting analyses*), `history`, `message`,
`solver`, `elapsed`, and unpacks as `f, x = solver.solve(...)`. `solver.best_x`, `best_f`,
`feasible` keep working. `maxiter <= 0` selects the solver default, `maxtime` is in seconds,
the same `seed` gives the same result.

### Counting analyses

`OptimizationResult.n_evals` is the number of **analyses the solver requested**: one analysis =
one evaluation of the objective together with the constraints at one design (for a structure,
one FE solve). It is the same quantity for every solver and contains everything the algorithm
asks for, in particular the evaluations of a **numerical gradient**, the trial/merit
evaluations of a line search or step acceptance, population members and neighbours. It gets **no
credit for memoisation**: a request that a cache (finite-difference cache, GA/VNS design memo,
a model's own cache) answers without recomputing still counts. `n_distinct` is the number of
different designs among those requests (`n_distinct <= n_evals`); the difference is the work a
cache saved. A model that memoises internally (`TenBarModel.n_analyses`) therefore reports
`n_distinct`-like numbers, not `n_evals`.

Counting is done once, in `OptSolver.solve`, on calls of `problem.obj`; the memoising helpers
(`FiniteDifference`, `DesignEvaluator`) report their cache hits to the same counter
(`FunctionSet.on_hit`). What is *not* a request: the base point of a gradient is evaluated once
and shared by all variables; a solver that already holds the values of a design (SLP at the
accepted trial point, GA elites and surviving parents) uses them instead of asking again.
Costs, with `n` = number of variables:

| item | evaluations |
|---|---|
| forward-difference gradient, `f(x)` known | `n` |
| forward-difference gradient incl. `f(x)` (`linearize` alone, SLP start) | `n + 1` |
| central-difference gradient (+1 for `f(x)` if not known) | `2 n` |
| variable at a bound (any scheme), or with an empty range | 1, or 0 |
| analytic derivatives | 0 |
| SLP / MISLP total, forward | `(n + 1) + n_trials + n (n_linearizations - 1)` |
| GA | initial population + offspring (every child, duplicates included) |
| VNS / DiscreteVNS | every design the search asks for (revisits count again) |
| scipy solvers, PSO, default loop | every call of `problem.obj` |

`SLP.n_trial_evals` and `SLP.n_linearizations` expose the two terms of the SLP total.
`GAOptions.max_evals` limits `n_evals`.

## Options

Every solver has a `@dataclass(slots=True)` options class (`SLPOptions`, `MISLPOptions`,
`GAOptions`, `VNSOptions`, `DiscreteVNSOptions`) that can be given as `options=` and/or as
keyword arguments (keywords win); unknown names raise `TypeError`.

```python
GA(pop_size=40)                       # keywords
GA(GAOptions(pop_size=40, elite=2))   # typed object
get_solver("ga", pop_size=40)         # by name
```

## Registry

`metku.optimization.solvers`: `register_solver(name, cls_or_"module:Class", discrete=...,
gradient_based=..., stochastic=...)`, `get_solver(name | class | instance, **options)`,
`list_solvers()`. Names are the values of the `SolverName` StrEnum (`slp`, `mislp`, `ga`,
`vns`, `discrete-vns`, `slsqp`, `cobyla`, `trust-constr`), case-insensitive. `VNS` takes any
registered solver as its inner solver (`VNS(solver="mislp")`).

## GA operators

The genetic algorithm (`GA`, options in `GAOptions`) is assembled from replaceable parts: parent
**selection**, **crossover** and **mutation**, each chosen by registered name or given as your own
callable. Populations are float arrays `(size, n_genes)`; one gene is one variable (for a
`DiscreteVariable` the catalogue value itself). Randomness comes from the numpy `Generator`
`rng` the solver passes in, so `seed` keeps runs reproducible. The GA snaps every operator
result to the allowed values (bounds, integers, catalogue), so an operator may return values
between the allowed ones.

| operator | signature | returns |
|---|---|---|
| selection | `f(scores, n, rng, ctx, **selection_params)` | `n` parent indices (int array); `scores`: lower is better, constraint handling already folded in |
| crossover | `f(a, b, rng, ctx, **crossover_params)` | `(c1, c2)`, arrays shaped like `a`, `b` (row `k` of `a` pairs with row `k` of `b`) |
| mutation | `f(pop, rng, ctx, rate, **mutation_params)` | array shaped like `pop`; `rate` = `GAOptions.mutation_rate` |

`ctx` is a read-only `GAContext` (`metku.optimization.solvers.ga_operators`): `lb`, `ub`,
`integer`, `discrete` (bool arrays per gene), `values` (sorted catalogue per discrete gene, else
`None`), `generation`, `max_generations`, and helpers `snap(pop)`, `sample(rng, size)`,
`sample_gene(rng, i, size)`, `level_index(i, x)`. Wrong shapes or indices raise `ValueError`.

Built-in names (case-insensitive; `StrEnum`s `SelectionMethod`, `CrossoverMethod`,
`MutationMethod`):

* selection: `tournament` (`size`, default `GAOptions.tournament`), `roulette`, `rank`
  (`pressure`), `truncation` (`fraction`: uniformly among the best);
* crossover: `one_point`, `two_point`, `uniform` (`swap_prob`), `blend` (BLX-alpha, `alpha`),
  `mixed` (default: uniform exchange for integer/discrete genes, BLX for continuous ones);
* mutation: `gaussian` (default; `sigma` x range, for catalogues x number of values, at least one
  position; `decay` per generation), `neighbour` (`steps` positions up/down in the catalogue,
  Gaussian for continuous genes), `uniform` (reset to a random allowed value).

Other `GAOptions`: `pop_size`, `generations` (limit when `solve` gets no `maxiter`),
`crossover_rate` (probability a pair is recombined), `mutation_rate` (per gene), `elite` (best
designs copied unchanged; `elite=0` can lose the best design), `replacement` (`"generational"` or
`"plus"` = mu + lambda), `constraint_handling` (`"deb"` feasibility rules, or `"static"`:
`f + penalty_factor * total violation`; `penalty=callable` replaces both), `max_evals` (stop
after that many requested analyses, repeated designs count), `restart_after` (random restart of all but the elite after that many
generations without gain), `patience`, `seed`. `GA(...)` and `get_solver("ga", ...)` take them as
keywords; an unknown name raises `ValueError`. `VNS` keeps working with `GA` as inner solver.

```python
# ga-operators-example
import numpy as np

from metku.optimization.constraints import NonLinearConstraint
from metku.optimization.objective import ObjectiveFunction
from metku.optimization.solvers import GA
from metku.optimization.solvers.ga_operators import register_mutation
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variables import DiscreteVariable

def sizing():                           # min a1 + 2 a2  s.t.  4/a1 + 4/a2 <= 3, catalogue areas
    p = OptimizationProblem("sizing")
    for name in ("a1", "a2"):
        p.add(DiscreteVariable(name, values=[1, 2, 3, 4, 6, 8], value=8))
    p.add(ObjectiveFunction("f", lambda a: a[0] + 2 * a[1]))
    p.add(NonLinearConstraint(lambda a: 4 / a[0] + 4 / a[1] - 3, "<", "stiffness"))
    return p

def swap_halves(a, b, rng, ctx, cut=1):  # own crossover: exchange the genes from index `cut`
    return (np.hstack((a[:, :cut], b[:, cut:])), np.hstack((b[:, :cut], a[:, cut:])))

@register_mutation("one_step")           # own mutation, selectable by name afterwards
def one_step(pop, rng, ctx, rate, step=1):
    hit = rng.random(pop.shape) < rate
    return pop + hit * rng.choice([-step, step], pop.shape)

options = {
    "by name": dict(selection="rank", crossover="two_point", mutation="neighbour"),
    "own callables": dict(selection="tournament", selection_params={"size": 4},
                          crossover=swap_halves, crossover_params={"cut": 1},
                          mutation="one_step", mutation_params={"step": 1}),
}
for label, opts in options.items():
    res = GA(pop_size=20, patience=40, **opts).solve(sizing(), seed=3, maxiter=100)
    print(f"{label:14s} a = {res.x}  f = {res.f}  feasible = {res.feasible}")
```

Both runs end at `a = (4, 2)`, `f = 8` (checked by `tests/fem_and_optcore/test_optimization_docs.py`).
Settings and measurements on the thesis 10-bar truss (42-value catalogue):
`examples/ten_bar_ga.py`, `docs/refactoring/12-thesis-ten-bar.md`.

## Derivatives without the domain model

Gradient based solvers (SLP, MISLP) ask a `GradientProvider` for the objective gradient and the
constraint Jacobian. The provider sees only a `FunctionSet`: `objective(x)`, `constraints(x)`,
bounds, optional analytic derivatives. Pass `gradient=` to the solver: a provider instance,
`"forward"` or `"central"` (default `FiniteDifference("forward")`).

* `FiniteDifference(scheme, rel_step, scale, cache_size, map_fn)`: forward costs `n` evaluations
  with `f(x)` known (SLP) and `n + 1` without, central `2 n` (see *Counting analyses*); step
  `rel_step * max(|x_i|, scale_i)` (1 for integer-like
  variables); one-sided at bounds, never outside them; memoised per function set (saves time,
  not count: `n_evals` counts requests, `n_calls` those that reached the model, `cache_hits`
  the rest); `map_fn(fun, points)` evaluates the perturbed points in
  parallel when the model is safe to call concurrently.
* Analytic derivatives take precedence: `problem.grad`, `Constraint.grad`/`NonLinearConstraint(...,
  grad=)` and the rows of `LinearConstraint` are used and only the missing ones are differenced.
  `AnalyticGradient` is the strict variant that fails on a missing derivative.
* MISLP differentiates the continuous relaxation at the current design and enforces
  discreteness in its MILP step (binaries, integers, indicator variables for catalogue values).
  The scipy solvers (SLSQP, COBYLA, trust-constr) do their own differencing.

## Plugging in a domain adapter

Build an `OptimizationProblem` whose objective and constraints call your model (a truss, a
frame, an FE analysis), and keep model-specific caching in the adapter (the constraints of one
design share one analysis). The core needs nothing else:

```python
from metku.optimization.constraints import NonLinearConstraint
from metku.optimization.objective import ObjectiveFunction
from metku.optimization.solvers import get_solver
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variables import Variable

def build(model):                      # model: any object with weight(a) and stress(a)
    p = OptimizationProblem("truss")
    p.add(Variable("A", lb=1.0, ub=50.0, value=20.0))
    p.add(ObjectiveFunction("W", lambda x: model.weight(x[0])))
    p.add(NonLinearConstraint(lambda x: model.stress(x[0]) - 25.0, "<", "stress"))
    return p

class Rod:                              # stand-in for a raami / FEM model
    weight = staticmethod(lambda a: 3.0 * a)
    stress = staticmethod(lambda a: 100.0 / a)

for name in ("slp", "slsqp", "ga"):     # swap the algorithm, keep the problem
    res = get_solver(name).solve(build(Rod), x0=[20.0], maxiter=100, seed=1)
    print(f"{name:6s} A = {res.x[0]:.3f}  W = {res.f:.3f}  feasible = {res.feasible}  evals = {res.n_evals}")
```

The optimum is `A = 4` (stress limit active), `W = 12`. Today the only real adapter is the raami
truss optimisation (`raami/raami_truss_opt.py`, `optimization_problems/`); moving it out of
`raami` so that only the adapter layer imports both sides is open work (WP-15).
