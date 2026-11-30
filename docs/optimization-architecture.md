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
`n_iter`, `n_evals` (objective evaluations, derivatives included), `history`, `message`,
`solver`, `elapsed`, and unpacks as `f, x = solver.solve(...)`. `solver.best_x`, `best_f`,
`feasible` keep working. `maxiter <= 0` selects the solver default, `maxtime` is in seconds,
the same `seed` gives the same result.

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

## Derivatives without the domain model

Gradient based solvers (SLP, MISLP) ask a `GradientProvider` for the objective gradient and the
constraint Jacobian. The provider sees only a `FunctionSet`: `objective(x)`, `constraints(x)`,
bounds, optional analytic derivatives. Pass `gradient=` to the solver: a provider instance,
`"forward"` or `"central"` (default `FiniteDifference("forward")`).

* `FiniteDifference(scheme, rel_step, scale, cache_size, map_fn)`: forward costs n + 1
  evaluations, central 2 n; step `rel_step * max(|x_i|, scale_i)` (1 for integer-like
  variables); one-sided at bounds, never outside them; memoised per function set;
  `n_evals`/`cache_hits` counters; `map_fn(fun, points)` evaluates the perturbed points in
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
