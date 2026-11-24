# metku.optimization_problems

Domain-specific optimization problems that were moved out of
`metku.optimization` so that the latter is a stand-alone library of generic
solvers (it must not import frame2d, truss2d, raami, structures, sections,
eurocodes or other domain packages; enforced by
`tests/fem_and_optcore/test_optimization_independence.py`).

| Subpackage / module | Content | Status |
|---|---|---|
| `problems/` | structural, truss, column, end-plate problems | **pending migration to raami** (frame2d/truss2d-bound, moved as-is) |
| `benchmarks/` | 3/10/15/52-bar truss, 24 m truss, ... | **pending migration to raami** (frame2d-bound) |
| `calculations/` | portal frame / truss calculation scripts | **pending migration to raami** |
| `results/` | result exporter, plotter, renderer | **pending migration to raami** |
| `aco.py` | ant colony optimizer for truss structures (needs `problem.structure.members`) | truss-specific, moved from `optimization/solvers` |
| `to_csv.py` | benchmark/solver result CSV script | depends on `benchmarks` |

Generic analytic benchmarks live in `metku.optimization.benchmarks`.
Several modules here still use wildcard imports and stale import paths; they
are not importable until migrated.
