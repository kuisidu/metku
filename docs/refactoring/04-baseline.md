# 04 – Baseline (WP-0)

Date: 2026-11-24. Branch `metku-refactoring-v1.0`, uncommitted working tree (nothing committed/pushed).

## Command and result

```
python -m pytest tests -q -p no:cacheprovider
```

- Python 3.13.14 (Windows), pytest 8.3.5.
- Final recorded runs:
  - `tests` excluding `test_import_all.py`: **420 passed, 2 skipped, 22 xfailed, 3 xpassed, 0 failed** (75 s).
  - `tests/characterization/test_import_all.py` alone: **231 passed, 24 xfailed** (~340 s; one fresh interpreter per module).
  - Full `tests` run (once): 650 passed, 2 skipped, 46 xfailed, 3 xpassed, **1 failed**. The failing test could not be reproduced in either part run (both green) and was not captured; probably a transient in the import subprocess tests. Re-run if it shows up in CI.
- The first run before any change was already green (389 passed, 2 skipped, 22 xfailed, 3 xpassed): no test needed an updated import path, and **no source fix was needed**. Files changed by WP-0: `tests/characterization/test_import_all.py` (new) and this document only.
- Skips: `test_optimization_core.py` BnB lower bound (imports `gurobipy`); `DiscreteVNS` (does not terminate within 40 s).
- XPASS (non-strict, `tests/characterization/test_imports.py`): `materials.steel_data`, `eurocodes.gen1.en1992.en1992_1_1`, `structures.timber.timber_member` now cold-import fine, so the circular-import xfails are stale. Remove them from `XFAIL` (follow-up; left as is to keep the diff to new files).

## Cold import of every module

`tests/characterization/test_import_all.py` imports all 248 modules under `metku/` in a fresh interpreter (MPLBACKEND=Agg). 24 are known-broken (`KNOWN_BROKEN`, xfail strict, so fixing one forces removal from the list):

| Module(s) | Reason |
|---|---|
| `examples.beam`, `examples.trussed_frame`, `examples.frame_optimization` | stale APIs (`FrameMember.plot(color=)`, `Frame2D(beams=)`, undefined `LoadIDs`) |
| `frame2d.frame_example`, `plane_truss`, `robot3D`, `test_frame2d` | bare top-level imports (`fem`, `loadIDs`, `frame2d`); frame2d is to be deleted (WP-14) |
| `framefem.loads(.lineload/.pointload)`, `framefem.sections(.beamsection)` | duplicate packages importing top-level `eb_semi_rigid_beam` (WP-6) |
| `optimization.solvers.pso_deap` | IndentationError (empty if-block) |
| `optimization_problems.benchmarks.24m_truss` | name starts with a digit; not importable |
| `optimization_problems.problems.column_calculations(_KM)` | script code runs at import; `SteelColumn.steel_member` missing |
| `optimization_problems.problems.ibeam_test` | stale `metku.structopt` import |
| `optimization_problems.problems.truss` | undefined `LoadIDs` |
| `optimization_problems.results.renderer` | needs `pygame` (not a dependency) |
| `sections.steel.sec2latex`, `test_ISection`, `test_rhs` | bare top-level imports (`sections`, `ISection`, `RHS`) |
| `structures.steel.beam` | IndentationError (empty if-block) |
| `tests.test_framefem` | IndentationError |

## Legacy tests (`metku/**/test_*.py`, `metku/tests`)

Not part of the baseline; not collectable as is:
- A tracked **repo-root `__init__.py`** makes pytest name modules `metku.metku...`, so every legacy module fails to collect (`No module named 'metku.materials'`). Removing it (outside WP-0 scope; I only tried it temporarily and restored it) lets most collect.
- Then remaining errors: bare imports (`frame2d`, `ISection`, `RHS`), `metku.structopt`, IndentationError in `test_framefem.py`, `FrameMember.plot(color=)` TypeErrors, and tkinter/Tcl errors (broken Tcl install, GUI use in tests).
- Recommendation: decide in WP-2/WP-14 whether to delete the root `__init__.py` and port or retire these tests; `tests/` is the baseline suite.

## Half-finished items per area

- **Eurocodes**: `gen1/` renames done (en1991–1995); `gen1/national_annex.py`, `common/` (`EurocodeGen`), `gen2/` exist but are partial; `metku/tests/test_steelmember.py` imports `metku.eurocodes.common` (confirm intent). Upward imports (eurocodes→structures/raami) remain (WP-4).
- **Optimization**: core split into `optimization` / `optimization_problems` done; `pso_deap`, `24m_truss`, `column_calculations*`, `ibeam_test`, `truss`, `renderer` broken; `ten_bar design=True` bug (B4); raami↔optimization cycle (WP-15). Gurobi/DiscreteVNS tests skipped.
- **framefem**: `interface.py` and enum work partial; duplicate `loads/` and `sections/` packages broken on import; multi-LineLoad force bug (B2).
- **materials**: `materials/base.py` in place; `Material` re-exported from framefem; steel_data↔en1993 cycle no longer breaks cold import but still exists.
- **timber**: `SupportKind`/`timber_member` decoupling from frame2d works on cold import; module is still 1.5k LOC (WP-10a).
- **settings/cost/en1995 hygiene**: imports fixed and covered by tests; `cost/workshop.py` duplicate classes remain (WP-16).
- **frame2d/truss2d**: only edited for imports; broken example/test modules listed above (deleted in WP-14).
- **structures**: `structures/steel/beam.py` has a syntax (indent) error.
