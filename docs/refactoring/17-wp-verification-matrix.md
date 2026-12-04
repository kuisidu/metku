# 17 - WP verification matrix and regression audit

Purpose: for every work package (WP) of `03-plan.md`, record **how it is tested**, **what must stay
true**, and **which later WPs can break it**. Whenever a WP is completed (or changes behaviour), the
audit in section 3 is re-run and this file is updated (Definition of done, `03-plan.md` section I).

Audit date: 2026-12-01, branch `metku-refactoring-v1.0`, Python 3.13, Windows. Statuses were checked
against the code and tests in the repository, not copied from older notes.

## 1. Procedures used by the matrix

| Id | Command (repository root, after `pip install -e ".[dev,mcp,experimental]"`) | Scope / time |
|---|---|---|
| **Q** | `python -m pytest -m wp_regression -q` | one intent check per WP (`tests/regression/test_wp_intents.py`), seconds |
| **ARCH** | `python -m pytest tests/architecture -q` and `lint-imports` | import contracts, no star imports, edition explicit |
| **FULL** | `python -m pytest tests -q -p no:cacheprovider` | every test folder, about 5 min |
| **EX** | `python -m pytest tests/regression/test_examples_headless.py -q` | fast demo scripts run headless from a scratch directory |
| **LINT** | `ruff check .`, `ruff format --check .`, `mypy` | the CI gates (see audit finding L1, L2) |
| **LONG** | `python examples/ten_bar_slp.py` (2-3 min), `python examples/ten_bar_ga.py --quick --seeds 1 --workers 1` (20 s), `python examples/ten_bar_multistart.py --quick --workers 1` (5 min) | manual, set `PYTHONPATH` to the checkout and `MPLBACKEND=Agg` |
| **HUMAN** | checklist in `docs/concepts/verification.md` | only a licensed human reviewer; never automated, never from licensed standards PDFs |

Test folders: `characterization` (pinned legacy behaviour), `base_layer`, `architecture`,
`materials_sections_eurocodes`, `fem_and_optcore` (FEM, optimization core, ten-bar), `raami`,
`mcp_server` (needs extra `mcp`), `packaging`, `regression` (this matrix).

Optional-dependency tests skip with a reason: OpenSees cross-check (needs a working `openseespy`;
on the audit machine its DLL does not load), gurobi BnB bound, clean-venv install
(`METKU_CLEAN_INSTALL=1`, needs network, runs in the CI job `clean-install`), Robot references (none
stored yet).

**Local gotcha:** an old `metku` installed in the user site-packages shadows the checkout when a
script runs outside the repository (examples then fail with missing `get_solver`, `metku.visualization`).
Use `pip install -e .` or set `PYTHONPATH`. `test_repo_code_is_what_is_imported` guards this in
pytest.

## 2. Matrix

Status legend: **Done** (intent met, tests green), **Partial** (some intent open, listed), **Not started**,
**Human** (numbers need human sign-off; automated green is not "verified").

| WP | Intent (one line) | Status (verified 2026-12-01) | Test procedure | Acceptance criteria | Later WPs that can affect it |
|---|---|---|---|---|---|
| WP-0 | Baseline: run and review existing work before refactoring | **Done.** `04-baseline.md`; folders renamed (`characterization`, `base_layer`, ...); full suite green | FULL; `tests/characterization/test_import_all.py` (cold import of every module, slow, one interpreter per module) | 0 failures; xfail lists only shrink (strict) | every WP (the characterization tests pin legacy numbers) |
| WP-1 | Packaging, CI, community files | **Partial.** `pyproject.toml` (hatchling, >=3.12, MIT, 6 core deps, extras), `.github/workflows/ci.yml` (3 OS x 3.12-3.15), CONTRIBUTING, CoC, PR template present. **L1/L2 resolved:** `ruff check .`, `ruff format --check .` and `mypy` are green with a shrink-only legacy baseline (`docs/refactoring/18-lint-baseline.md`, guard `tests/architecture/test_lint_baseline.py`) | Q (`test_wp01_*`, `test_repo_code_is_what_is_imported`); `tests/packaging` (core features with every optional package blocked; declared third-party imports; clean venv in CI); LINT | core deps exactly numpy/scipy/pandas/matplotlib/pydantic/pint; optional packages never needed by core; CI green on the matrix | WP-22 (ruff/mypy gates), WP-23 (version, wheel), any new dependency |
| WP-2 | import-linter contracts and no-`import *` | **Done.** 12 contracts kept, 0 broken; 9 `ignore_imports` remain (2 eurocodes/materials -> WP-4, 1 cost -> WP-16, 6 raami -> optimization -> WP-15) | ARCH; Q (`test_wp02_*`: contract count >= 12, ignore list total <= 9) | injected bad import fails the contract test; ignore lists only shrink | WP-4, 6, 10a, 15, 16 (renames must update contract package names) |
| WP-3 | Base layer: units, strict Pydantic models with metadata, JSON round-trip, logging | **Done.** `metku.units` (pint registry), `metku.models` (`MetkuModel`, issues), `log`, `progress`, `_version` | `tests/base_layer`; Q (`test_wp03_*`: round-trip, unknown field rejected, base layer pulls in no domain module) | contract "Base layer imports no domain code" kept; round-trip equality; errors name the field | WP-5 records, WP-12 raami JSON (must reuse `MetkuModel`) |
| WP-4 | Eurocodes gen1 layout, `common/`, FI national annex, no upward imports | **Partial.** `gen1/en1991-en1995`, `common/`, `national_annex.py`, `gen2/` skeleton exist; old paths gone. **Open:** `rhs_joints -> structures.steel.steel_member` and `materials.steel -> en1993_1_2` upward imports | ARCH; `tests/characterization` unchanged; `tests/architecture/test_eurocodes_no_default_edition.py`; Q (`test_wp04_*`). **HUMAN** for every standards formula | characterization numbers unchanged; the 2 remaining ignored imports removed | WP-9 (materials), WP-10a/c (structures -> members/joints), WP-11, 19, 24 |
| WP-5 | Calculation records, reports (MD/HTML/LaTeX/PDF), validation status | **Partial.** `metku.common.records.CalculationRecord` with JSON/Markdown and `*_record` for EN 1993-1-1 and `SteelSection.resistance_records`. **Not started:** `metku.reports`, HTML/LaTeX/PDF, records for other checks | `tests/materials_sections_eurocodes/test_calculation_records.py`; Q (`test_wp05_*`; `metku.reports` guarded by NOT_STARTED); golden-file renders once reports exist | record has formula, clause, inputs, result, edition, annex, status `unverified`; JSON round-trip identical; PDF without external tools | WP-10a/b/c, 11, 19 (every check must return records), WP-20 (status changes) |
| WP-6 | `FEMSolver` Protocol, native solver behind it, results API | **Partial.** `framefem/interface.py` (Protocol, frozen Pydantic models, 2D+3D), `native.py`, `native3d.py`. **Open:** `framefem -> fem` rename (contracts and docs still say `framefem`) | `tests/fem_and_optcore/test_fem_interface*.py`, `test_fem_properties.py`, `test_native_portal_frame.py`; Q (`test_wp06_*` incl. fake solver) | closed-form cantilever and portal results to 1e-9; any object with the 3 methods passes `isinstance(.., FEMSolver)`; FEM imports only base layer | WP-7, 8, 12 (raami bridge), 18 |
| WP-7 | Second order (P-delta) and linear buckling in the native solver | **Done** in 2D and 3D (3D geometric stiffness: axial only, no lateral-torsional coupling). OpenSees cross-check not run on audit machine (DLL) | `test_fem_interface.py`, `test_fem_interface_3d*.py`, `test_opensees_crosscheck.py` (skips without openseespy); Q (`test_wp07_*` Euler cantilever 0.5 %) | Euler load, P-delta amplification vs closed form; cross-check within tolerance when openseespy works. **HUMAN** sign-off for validity range | WP-6 rename, WP-12, WP-18 |
| WP-8 | OpenSees optional backend, stored SAP/Robot references | **Partial.** `framefem/opensees.py`, cross-check tests, reference format and loader. **Open:** no stored Robot/SAP reference values | `tests/fem_and_optcore/test_opensees_crosscheck.py`, `test_robot_references.py`; Q (`test_wp08_*`) | same model agrees native vs OpenSees; stored references pass (none yet); module imports without openseespy | WP-6 rename; Python 3.15 wheels |
| WP-9 | Materials and sections: steel/stainless/timber, sections from geometry, catalogues | **Partial.** `SteelMaterial` (S235-S700 grade table), `StainlessSteel`, timber data, sections incl. I, RHS/SHS, CHS, welded I (`WISection`, `WBSection`), cold-formed, timber, composite; drawing. **Open:** `profiles`/`design` merge, catalogue provenance, `S420` fy/fu flagged for human check (D15) | `tests/materials_sections_eurocodes`, `tests/characterization/test_sections_design_code_injection.py`; Q (`test_wp09_*`); **HUMAN** for catalogue and grade data | geometry matches catalogue tables; characterization unchanged | WP-4 (design-code seam), WP-10a, WP-17 (drawing) |
| WP-10a | Member design with records (steel, secondary timber); plan: [19-member-design-plan.md](19-member-design-plan.md) | **Partial.** members still in `metku.structures` (`steel_member`, `timber_member`, `beam`, ...); package `members` not created | `tests/characterization/test_characterization_sections_members_cost.py`, `test_revived_modules.py`, `tests/raami/*` design paths; Q (`test_wp10_*` imports, `metku.members` guarded). **HUMAN** worked examples | characterization numbers unchanged; ULS/SLS checks return records | WP-4, 5, 9, 12 (raami uses members) |
| WP-10b | Connection toolbox with records | **Not started** (`metku.joints` absent; EN 1993-1-8 component code exists under gen1) | Q (guarded); public worked examples, manufacturer tables, **HUMAN** checklist | every building block cites clause, returns a record, has a worked example | WP-4, 5 |
| WP-10c | Standard-guided joints (plane RHS truss, end plate, fin plate, column base) | **Partial.** `structures/steel/{end_plate,fin_plate,column_base}_joint.py`, `rhs_joints.py`; B5 fixed (tubular joint design AttributeErrors) | `tests/characterization/*`, `tests/raami/test_raami_characterization_truss.py` (truss joint design); Q (`test_wp10_*`). **HUMAN** sign-off | characterization unchanged; K-gap joint design runs on `SlopedTruss`/`VierendeelTruss` | WP-10b (must be rebuilt on the toolbox), WP-13 |
| WP-10d | Document out of scope: 3D joint design | **Done** (docs state it; no `joints.space_truss` module) | Q (`test_wp10d_*`); docs review | docs list the out-of-scope items and point to the toolbox | WP-10b |
| WP-11 | EN 1990 combinations, wind, snow generators | **Not started.** `en1991.py` has legacy `SnowLoad`, `en1991_1_4.py` wind; no `en1990` | Q (`test_wp11_*` legacy loads import; en1990 guarded); public worked examples, **HUMAN** | combinations match worked examples; FI annex values | WP-4, 5, 12 |
| WP-12 | Raami rewrite: one model 2D+3D, builder API, JSON save/load, validation | **Partial.** Raami solves through the `FEMSolver` Protocol in 2D and 3D (`fem_bridge`), semi-rigid ends, serviceability, builders, viewer; bugs B1-B9 fixed. **Open:** unified 3D model class, fluent builder, JSON save/load, validation | `tests/raami` (analytical frame/truss, characterization, bridge, semi-rigid, exports, demos); Q (`test_wp12_*` beam formula 1e-9); EX | hand-calculation agreement 1e-9; demos run headless; no import of removed packages | WP-6, 10a, 13, 15 (cycle removal), 17, 18 |
| WP-13 | Plane, 3D space and lattice trusses, parametric families | **Partial.** `PlaneTruss`, `SlopedTruss`, `PortalTruss`, `VierendeelTruss`, `SimpleTruss` (B1 fixed). **Open:** 3D space trusses, lattice girders, parametric Pratt/Warren | `tests/raami/test_raami_analytical_truss.py`, `test_raami_characterization_truss.py`, `test_demo_portal_truss_frame.py`; Q (`test_wp13_*`) | benchmark trusses and member forces match closed form | WP-12 |
| WP-14 | Delete frame2d/truss2d after parity audit | **Done** (G5; packages deleted, no shims, migration in `docs/migration.md`; `06-frame2d-gap.md`) | Q (`test_wp14_*`: modules absent, no `metku.frame2d`/`metku.truss2d` import anywhere via AST); FULL | nothing imports them; features listed in 06 exist in raami | WP-12 (parity items), any code copied from git history |
| WP-15 | Generic optimization core, curated solvers, problems separate, no raami<->optimization cycle | **Partial.** Core fixes, StrEnums, solver contract and registry, `GradientProvider`, SLP/MISLP/GA/VNS rewritten, independence tests. **Open:** `optimization_problems -> problems`, 6 `raami_truss_opt -> optimization` ignored imports, experimental extra split | `tests/fem_and_optcore/test_optimization_*.py`, `test_ten_bar_*.py`; Q (`test_wp15_*`: core pulls in no domain module; SLP/MISLP/GA/VNS importable with deap/ortools/treelib/gurobi blocked); LONG; MCP `run_optimizer` tests | ten-bar benchmark reproduces thesis optima within tolerance; contract "Optimization core is generic" kept; `tests/packaging` names the extra for optional solvers | WP-12, 2 (contracts), 18 |
| WP-16 | Cost as optional add-on | **Partial.** `metku.cost` works; 1 ignored import `cost_data -> bolt_cost_data` remains; **F821 undefined names in `cost_calculation.py` (L3)** | cost part of `test_characterization_sections_members_cost.py`; Q (`test_wp16_*`); ARCH | cost depends on base only; no ignored imports | WP-4, 12 |
| WP-17 | Plotting: frames, results, utilization | **Partial.** Raami plots (`tests/raami/test_raami_plots.py`), section drawing (`sections/drawing.py`), interactive `metku.visualization.ResultViewer`; no `metku.plotting` package, no utilization plot | `tests/raami/test_raami_plots.py`, `test_result_viewer.py`, `test_section_outlines.py`, `tests/materials_sections_eurocodes/test_section_drawing*.py`; EX; Q (`test_wp17_*`) | Agg smoke tests produce figures/HTML; viewer imports only FEM interface | WP-12, 9 |
| WP-18 | Parallel execution, performance docs, progress reporting | **Not started** (no multiprocessing in `framefem`/`raami`; `metku.progress` helper only) | speed-up and equality tests (to write) | parallel result equals serial result | WP-6, 12 |
| WP-19 | Fire (EN 1993-1-2, EN 1995-1-2), fatigue (EN 1993-1-9) | **Partial.** fire modules exist (legacy); timber burnt-area drawing; **no fatigue** | Q (`test_wp19_*`; fatigue guarded); public examples, **HUMAN** | worked examples agree; records returned | WP-4, 5 |
| WP-20 | Verification workflow, sign-off, validation statuses | **Partial.** policy in `docs/concepts/verification.md`, `validation_status="unverified"` on records, `verified` marker declared. **Open:** per-module checklist file, signed statuses | Q (`test_wp20_*`); **HUMAN** | status changes only through the signed checklist; no module marked verified by automation | WP-5, all check modules |
| WP-21 | Docs site, API reference, validated examples | **Partial.** `mkdocs.yml`, `docs/` (concepts, reference, tutorials, migration, MCP), CI job `docs build`; `refactoring/` excluded from the site | CI docs job (`mkdocs build --strict`); Q (`test_wp21_*`); EX (examples run); tutorials as tests (to write) | docs build clean; every tutorial snippet runs | most WPs |
| WP-22 | Modern-Python pass | **Partial / ongoing.** StrEnum, slots, Pydantic in new modules; strict mypy only for `eurocodes.common`. **Remaining:** legacy baseline (77 ruff files, 135 unformatted files, 47 mypy modules, 18-lint-baseline.md) | LINT; `tests/architecture/test_no_star_imports.py`; Q (`test_wp22_*`) | ruff clean, mypy clean (or an explicit baseline): baseline in place, may only shrink | all code WPs |
| WP-23 | Release 1.0.0 | **Not started** (version `1.0.0.dev0`, CHANGELOG has `[Unreleased]`) | Q (`test_wp23_*`); `build_package.py`; `METKU_CLEAN_INSTALL=1 python -m pytest tests/packaging` on 3.12 and 3.15 | clean-env install, demo runs, migration notes complete | all |
| WP-24 | gen2 incrementally, human-provided sources only | **Not started** (empty `gen2/` skeleton with annex stub and `en1991_1_4` placeholder) | Q (`test_wp24_*`); per-part tests; **HUMAN** | policy kept; no standard text in repo | WP-4, 20 |

Bug items B1-B9 of `03-plan.md`: all marked fixed in `CHANGELOG.md` and covered by `tests/raami`
and `tests/fem_and_optcore`; none reproduced in the audit.

## 3. Regression audit (2026-12-01)

Commands and raw results:

| Check | Result |
|---|---|
| FULL (`pytest tests`, all folders incl. `fem_and_optcore`, `mcp_server` with extra `mcp` installed) | 1694 passed, 16 skipped, 1 xfailed, 2 xpassed, **1 failed** (see below, fixed) in 300 s |
| Skips (all with reason) | 11 OpenSees cross-check + 1 Robot-reference (openseespy DLL does not load on the audit machine), 1 gurobi BnB bound, 2 Robot references (none stored), 1 clean-venv install (network) |
| XPASS | 2 stale cold-import xfails in `tests/characterization/test_imports.py` (`materials.steel_data`, `en1992_1_1`); known since WP-0, cosmetic |
| `lint-imports` | 12 contracts kept, 0 broken (9 ignored imports, all attributed to a WP) |
| `ruff check .` | **629 errors** (F401 192, F841 110, F821 78, E741 49, F405 49, ...), mostly legacy `structures`, `raami`, `eurocodes`, `sections`, `optimization` |
| `ruff format --check .` | 208 files would be reformatted (CI step is `continue-on-error`) |
| `mypy` | **6284 errors in 131 files** (raami 1307, eurocodes 1243, sections 998, structures 930, optimization 844, ...) |
| Examples headless (`tests/regression/test_examples_headless.py`) | 5 fast demos pass; `ten_bar_slp.py` 139 s, `ten_bar_ga.py --quick` 18 s, `ten_bar_multistart.py --quick` 282 s all exit 0 |
| New intent checks (`pytest -m wp_regression`) | 36 pass, 8 skipped (not-started WPs), ~6 s |

Per-WP drift table:

| WP | Intent still holds? | Evidence |
|---|---|---|
| WP-0 | Yes | FULL green apart from F1; xfail list shrinking |
| WP-1 | **Resolved** | gates green with baseline (was 629 ruff / 6284 mypy errors, L1, L2) |
| WP-2 | Yes | 12 kept, 0 broken; ignored imports 9 (cap enforced by Q) |
| WP-3 | Yes | `tests/base_layer`, Q round-trip, isolation subprocess |
| WP-4 | Yes (still partial) | characterization unchanged; 2 upward imports remain, as planned |
| WP-5 | Yes | records tests green; `reports` still absent |
| WP-6 | Yes | interface tests and fake solver pass; `fem` rename pending |
| WP-7 | Yes | Euler cantilever within 0.5 % in Q; 3D tests green; OpenSees cross-check not run here |
| WP-8 | Not fully checkable | openseespy DLL load fails on the audit machine, so cross-check tests skipped |
| WP-9 | Yes | materials/sections suites green |
| WP-10a/c | Yes | characterization and raami truss joint tests green |
| WP-10b/10d | Yes | not started / out-of-scope doc, no `joints` package |
| WP-11 | Yes | not started |
| WP-12 | Yes | raami suite green; hand formulas 1e-9; demos run |
| WP-13 | Yes | truss suites green |
| WP-14 | Yes | no `frame2d`/`truss2d` module or import anywhere (AST scan); only comments/docstrings mention them |
| WP-15 | Yes | independence subprocess test: core pulls in no domain module; curated solvers import with optional packages blocked |
| WP-16 | **Latent bug** | 78 F821 (undefined names) incl. `metku/cost/cost_calculation.py` (`mat`, `work_mins_in_a`, `c_construction`, `c_land`): those code paths raise NameError (L3) |
| WP-17 | Yes | plot/viewer tests green |
| WP-18 | n/a | not started |
| WP-19, 20, 21, 22, 23, 24 | Yes (status as in matrix) | Q checks pass |
| Packaging (WP-1) | **Fixed in this audit** | `test_optional_solver_without_its_package_names_the_extra` failed because GA was rewritten (WP-15) and no longer needs deap, so the test used a solver that never raises. The code was right and the test stale; it now uses `PSO` (still deap-backed). Not a regression |

New findings (not fixed here, owners proposed):

| Id | Finding | Owner |
|---|---|---|
| L1 | **Resolved (18-lint-baseline.md).** `ruff check .` failed (629 errors) while CI treats it as blocking. Decide: fix, or per-file-ignore / baseline legacy folders until WP-22 | WP-1 / WP-22 |
| L2 | **Resolved (18-lint-baseline.md).** `mypy` failed (6284 errors); CI step blocking. Decide: restrict `files` to typed modules or baseline | WP-22 |
| L3 | 78 undefined-name errors (F821) in legacy code are real latent NameErrors, e.g. `cost_calculation.py` | WP-16 / owning WP; first as failing tests |
| L4 | `test_imports.py`: two stale xfails now XPASS | Fixed: both modules moved to the OK list |
| L5 | Stale installed `metku` in user site-packages shadows the checkout outside the repo (environment, not code); `pip uninstall metku` then `pip install -e .` | developer machine |
| L6 | OpenSees cross-check cannot run on Windows with the installed `openseespy` (DLL load); WP-7/WP-8 cross-check unverified locally | CI (Linux) or a working install |

## 4. Maintaining this file

1. When a WP is completed: update its row (status, test procedure, acceptance), remove its name from
   `NOT_STARTED` in `tests/regression/test_wp_intents.py` and add its intent check there.
2. Run **Q**, **ARCH**, **FULL**, **EX**, **LINT**; record failures in the drift table (section 3) with evidence.
3. A drift is fixed in the WP that caused it, or listed as a new bug item in `03-plan.md`.
4. Standards numerics stay **HUMAN**: green tests never change a validation status.
