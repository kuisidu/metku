# 18 - Lint baseline (WP-1 gates, WP-22 remainder)

**Status:** `ruff check .`, `ruff format --check .` and `mypy` are green and stay blocking in CI.
New and refactored modules are checked strictly; legacy code sits on a documented baseline that
can only shrink.

## Before and after

| Gate | Before | After |
|---|---|---|
| F821 (undefined names) | 78 | 0 (never baselined) |
| `ruff check .` | 552 (ruff 0.17) | 0 |
| `ruff format --check .` | 137 files | 0 |
| `mypy` (lenient global, strict `eurocodes.common`) | 6241 reported (strict flags leaked globally, see below) / 380 once fixed | 0 |

`strict = true` inside a mypy per-module override leaked into the global configuration, which is
why 6241 errors appeared. The strict module now lists its flags explicitly; the genuinely lenient
global setting leaves 380 errors in 47 legacy modules, all on the baseline.

## Mechanism

Single source of truth: `pyproject.toml`, between `# BEGIN/END legacy-baseline: <name>` markers.

| Block | Content | Size |
|---|---|---|
| `lint` | ruff `per-file-ignores`: per legacy file only the rule codes it still violates | 77 files, 153 (file, rule) pairs |
| `format` | `[tool.ruff.format] exclude`: files not yet ruff-formatted | 135 files |
| `mypy` | one override with `ignore_errors = true` | 47 modules |

* F821 and syntax errors (`E9`) can never be baselined.
* Everything added after the refactoring started (new files, 150+) is formatted and lint-clean,
  so it is not in the baseline. Tests allow `E741` (`I`, `l` are the engineering symbols) and
  `E721` (deliberate type checks).
* `scripts/lint_baseline.py` re-runs ruff and mypy with the baseline switched off and compares:
  * default: report drift (exit 1);
  * `--write`: rewrite the blocks, shrink only;
  * `--write --allow-growth`: deliberate, reviewed growth.
* `tests/architecture/test_lint_baseline.py` runs the comparison in the normal test suite. It
  fails when a module or rule outside the baseline has errors **and** when a listed module or
  rule is already clean ("trim the baseline").
* Tool versions: the baseline is generated with ruff >= 0.17 and mypy >= 2.4 (the `dev` extra
  pins both); other versions classify some rules differently.

Workflow when you modernise a legacy file: fix it, run `python scripts/lint_baseline.py --write`,
commit the shrunken `pyproject.toml`. When a new module needs an exception, fix the code instead;
growth needs `--allow-growth` and a reviewer.

## What remains for WP-22

* 77 files with ruff findings (mostly F401 unused imports, F841 unused variables, E741 ambiguous
  names `I`/`l`, F405/F403 star imports in `optimization_problems`, E722 bare `except`).
* 135 files not ruff-formatted (mass formatting deferred so that `git blame` of legacy code stays
  useful; format a file when you touch it, then trim the baseline).
* 47 modules with mypy errors, concentrated in `sections/timber` (119), `structures/timber` (67),
  `design`, `optimization/solvers` (vns, optsolver, `_sequential`, ga, mma, ...), `visualization`
  (16) and the `raami`/`structures` joints. Small, new-code candidates first: `visualization`,
  `optimization/{variables,variable_space,gradient,objective,constraints}`, `settings`,
  `mcp_server/tools.py` (one error).
* Strict mypy is still only on `metku.eurocodes.common`; extend the strict list module by module
  as modules are typed.
* `no_implicit_reexport` is not part of the strict flag list (a per-module setting that can be
  added when the package `__init__` re-exports are declared with `__all__`).

## F821 fixes (step 1) that need a human decision

* `metku/cost/cost_calculation.py`: constants existed in `cost_data.py` and are now imported;
  plate density uses a new `STEEL_DENSITY` (7850 kg/m3 as kg/mm3; `cost` may not import
  `materials`, import contract). The Haapio plate path previously raised `NameError`, so there is
  no earlier numerical behaviour; verify it against the thesis.
* `BeamWeldingCost.ProductiveTime` (copy of the blasting code, unused) now raises
  `NotImplementedError`; `productive_time()` already derives the welding time.
* `cf_profs.ZSection.create_effective_model`: `nseg = prof_eff.n - 1` restored (its line had been
  commented out). With an edge stiffener and `_rho_t < 1` the split index `nseg - 1` may address
  the lip rather than the flange (the sibling split that used to precede it is commented out).
  The path is not exercised by any test; needs the author's decision.
* `pso_deap.py` is an unfinished DEAP prototype (not imported anywhere, `deap` is optional); only
  the names were completed, the solver is still not runnable end to end.
