# metku.optimization_problems

Domain-specific optimization problems that were moved out of
`metku.optimization` so that the latter is a stand-alone library of generic
solvers (it must not import raami, structures, sections,
eurocodes or other domain packages; enforced by
`tests/fem_and_optcore/test_optimization_independence.py`).

| Module | Content | Status |
|---|---|---|
| `problems/raami_truss_optimization.py`, `problems/truss_milp.py` | truss size optimization on `raami.SimpleTruss` | raami-based |
| `problems/end_plate.py`, `problems/ibeam_test.py` | end-plate problem, I-beam test | import and run (python -m ...) |
| `aco.py` | ant colony optimizer for truss structures (needs `problem.structure.members`) | truss-specific; works on raami members (	en_bar_truss_problem) |

The frame2d/truss2d-bound problems, benchmarks, calculation scripts and result tools were removed with those packages (G5).

Generic analytic benchmarks live in `metku.optimization.benchmarks`.
Several modules here still use wildcard imports and stale import paths; they
are not importable until migrated.
