# 10 - Optimization modularity and derivatives (WP-15, second slice)

Scope: `metku/optimization/**`, `tests/fem_and_optcore/**`, docs, `CHANGELOG.md`. No raami import.

## Intent
Solvers (SLP, MISLP, GA, VNS, ...) must be interchangeable behind one contract, run the same
problem unchanged, and obtain derivatives without knowing the domain (raami, FEM).

## Findings (audit of the existing solvers)
| # | Defect | Decision |
|---|--------|----------|
| 1 | `SLP`/`MISLP` ignore the constraint sense (`>` rows treated as `<`, MISLP drops them); knapsack returned f = 0 instead of -22; SLP "worked" by accident and reported `feasible=False` | rewrite the LP/MILP step with sense-normalised rows, scipy HiGHS (`linprog`/`milp`, a core dependency; ortools no longer needed), merit-function acceptance with move-limit shrinking |
| 2 | `problem.linearize` hard-wires forward differences into `OptimizationProblem`; step ignores bounds for binary/index variables; `LinearConstraint` rows break with locked variables | `gradient.py` provider, `linearize` delegates to it |
| 3 | `GA`: deap, mutable default argument as shared counter, `randint` excludes the upper bound, `DiscreteVariable` values ignored, default mutation only shuffles positions, global RNG | reimplemented on numpy (seeded `Generator`), variable-type aware (`variable_space.py`), no deap |
| 4 | `VNS` mutates the problem's bounds and replaces its `solver` attribute; `DiscreteVNS` never terminates | reimplemented; inner solver is any registered solver (name, class or instance) |
| 5 | `constraints.LinearConstraint` uses nonexistent `IndexVariable.idx` | `var.value` (the index) |
| 6 | `solvers/conlin.py`: undefined names, never exported, wrong call `problem.conlin(*x)` | deleted (MMA supersedes CONLIN; `conlin_fun`/`problem.conlin` stay for now) |
| 7 | every solver returns a bare `(f, x)` tuple, signatures differ | `OptimizationResult` (iterable as `(f, x)`), common `solve` |

## Design
* `OptSolver.solve(problem, x0=None, maxiter=-1, maxtime=-1, seed=None, **kw) -> OptimizationResult`
  is the template method (seeding, timing, evaluation counting, feasibility, result); solvers
  implement `_solve`. `best_f`, `best_x`, `feasible`, `fvals` keep working.
* Typed options: `@dataclass(slots=True)` per solver, accepted as `options=` and as the old kwargs.
* `solvers/registry.py`: `register_solver`, `get_solver(name | class | instance, **options)`,
  `list_solvers`; `SolverName` StrEnum lists the registered names.
* `gradient.py`: `GradientProvider` protocol over a `FunctionSet` (callables + bounds + optional
  analytic derivatives); `FiniteDifference` and `AnalyticGradient`. `adapter.py` builds the
  `FunctionSet` of an `OptimizationProblem`. Solvers take `gradient=` (default forward differences).
* Discrete variables: gradient-based solvers differentiate the continuous relaxation (integer-like
  variables with unit step); MISLP enforces discreteness inside its MILP and rounds on exit.

## Tests (written first)
`test_optimization_gradient.py` (accuracy, evaluation counts, cache, bounds, analytic precedence,
parallel hook), `test_optimization_solvers.py` (per-solver analytic problems with known optima),
`test_optimization_conformance.py` (every registered solver: Result type, bounds, seed
determinism, maxiter, swap-by-name).

## Result
Done: items 1-7 above; contract, registry, typed options, `GradientProvider`, ten-bar SLP test
(`gradient="forward"`, ends on the 5077 lb local optimum of the published 5060.85 lb).
Registered: `slp`, `mislp`, `ga`, `vns`, `discrete-vns`, `slsqp`, `cobyla`, `trust-constr`.

## Open
PSO, MMA, BnB, LP/MILP, ALM, TwoPhase, SteepestDescent, SLQP, ACO still override `solve` (no
`OptimizationResult`, not registered, `SLQP` still calls `problem.linearize` directly); removal of
`OptimizationProblem.conlin/mma` NumGrad copies; moving `raami_truss_opt` out of raami (the
import-linter ignores stay); an adapter-level cache for models whose constraints share one analysis.
