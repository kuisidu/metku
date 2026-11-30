# 09 - Optimization core fixes (WP-15, first slice)

Scope: `metku/optimization/**` only (the generic core). Domain problems in
`optimization_problems/**` and the raami<->optimization coupling are separate slices.

## Goals
1. The core stays independent of every domain package (enforced by test and import-linter).
2. Fix defects that stop core solvers from running on current NumPy / SciPy.
3. Replace stringly-typed closed sets with `StrEnum` (strings still coerce).

## Bugs
| # | Defect | Fix |
|---|--------|-----|
| 1 | `np.float` (removed in NumPy 1.24) in `NumGrad`, `mma_fun`, hence `MMA` | use `float` |
| 2 | `Variable.substitute` ignores `scaling` for list-wrapped target properties (the normal case) | one dispatch path that always scales; `IndexVariable` values are never scaled |
| 3 | `BinaryVariable` with `target_property="profile"` assigned `1` instead of `section` (the dedicated branch was unreachable) | fixed by (2); `member` targets set `active` both ways |
| 4 | `LP` (ortools) never sets `feasible` | set from solver status |
| 5 | `COBYLA` wrapper returns scipy result, `best_f = inf` | populate `best_f/best_x/X/feasible`, return `(f, x)` like SLSQP |
| 6 | `CrossSectionVariable.__init__` passes positional args into wrong parameters | keyword arguments |
| 7 | `OptimizationProblem.prob_type` referenced by solvers but never defined | add `prob_type` (default continuous) |
| B4 | `ten_bar_truss(design=True)` AttributeError | already fixed in raami (CHANGELOG, B4); nothing to do in the core |

## StrEnums (`optimzation_enums.py`)
`ConstraintType` (`<`, `>`, `=`; `<=`/`>=` accepted as aliases), `LPBackend` (`ortools`,
`gurobi`), `MoveLimitType` (`range`, `relative`), `ObjectiveTypeEnum` (existing, validated at
construction), `ProblemType` (existing, now used for `prob_type`), `SolverName`
(`OptimizationProblem.solve`: `slsqp`, `trust-constr`, case-insensitive). Invalid values
raise `ValueError`.

## Independence test
`tests/fem_and_optcore/test_optimization_independence.py`:
- every module under `metku/optimization` is cold-imported in a fresh interpreter and no
  domain package may appear in `sys.modules` afterwards;
- AST scan: no imports of domain packages, no wildcard imports;
- import-linter forbidden contract `metku.optimization -> domain packages`.
