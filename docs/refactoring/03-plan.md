# 03 – Plan (metku v1.0.0)

Status: **APPROVED 2026-11-24** by the user, with the joint-scope amendment (spec §11: member design, connection toolbox, standard-guided joints; 3D truss joint design out of scope). Gate G1 passed (IAAP items accepted as baseline, to be verified in WP-0).

Legend: **IAAP** = implemented, awaiting plan approval (uncommitted in working tree; now approved as baseline, pending WP-0 verification). **G#** = human approval gate. Nothing committed/pushed. Sizes: S/M/L/XL.

## A. State of the branch (from `git status`, uncommitted)
| Item | Status |
|---|---|
| Characterization tests `tests/characterization/` (imports, materials/eurocodes, sections/members/cost, reference verification) | IAAP |
| Characterization tests `tests/fem_and_optcore/` (framefem reference, optimization core, ten-bar benchmark) | IAAP |
| `materials/base.py`; import fixes in `settings`, `cost`, `en1995` (+ edits in steel/timber data, sections, structures) | IAAP |
| `CODE_MAP.md` | IAAP |
| Eurocodes → `gen1/` (renames en1991–en1995), `gen1/national_annex.py`, `common/`, `gen2/` | IAAP – partial |
| `framefem/interface.py` (FEM interface) | IAAP – partial |
| `optimization_problems/` split (problems, benchmarks, calculations, results, aco), `optimization/benchmarks/` | IAAP – partial |
| raami tests; `timber_member` decoupled from frame2d | IAAP – partial (sessions finishing) |
| `metku/tests/test_steelmember.py` modified | IAAP (confirm intent) |

Not done: everything in §B beyond the above.

## B. Work packages
Per-WP test procedure, acceptance criteria, status verified against the repo and the regression audit: [`17-wp-verification-matrix.md`](17-wp-verification-matrix.md). Definition of done: section I.

| WP | Goal (size) | Files affected | Risks | Depends | Tests proving it |
|---|---|---|---|---|---|
| WP-0 | Baseline: run/review IAAP work (S) | `tests/**` | half-finished sessions | – | `pytest tests` green, recorded |
| WP-1 | Packaging/CI/community: `pyproject.toml` (>=3.12, MIT, core deps numpy/scipy/pandas/matplotlib/pydantic, extras), ruff, mypy, pytest, GitHub Actions (3.12–3.15 × Win/Linux/macOS), CONTRIBUTING.md, CODE_OF_CONDUCT.md, PR template with co-author review (M) | `pyproject.toml`, `.github/**`, `setup.py`, `requirements.txt` | 3.15 wheels lag; allow 3.15 as non-blocking until deps ready | G1 | CI green on matrix. **Gates green (see 18-lint-baseline.md):** ruff, ruff format and mypy blocking with a shrink-only legacy baseline |
| WP-2 | import-linter contracts + shrinking `ignore_imports`, pytest wrapper, no-`import *` test (S) | `pyproject.toml`, `tests/architecture/` | many violations | WP-1 | injected bad import fails |
| WP-3 | Base layer (earlier called "foundation", see `00-terminology.md`): units layer (API boundary only), Pydantic base model with version/edition/annex metadata, JSON round-trip helpers, logging + progress-callback utilities, strict-validation error style (M) | `metku/units`, `metku/models`, `helpers`, `settings` | units package choice; performance if Pydantic leaks inward | G1, decision E1 | round-trip, unit-conversion, error-message tests |
| WP-4 | Eurocodes gen1 restructure complete: `common/`, `NationalAnnex` (FI), remove upward imports (L) | `metku/eurocodes/**`, `rhs_joints.py`, `materials/steel.py` | numerical drift | WP-0, WP-2, G2 | `tests/characterization` unchanged; import-linter |
| WP-5 | Calculation records + `reports` (Markdown/HTML/LaTeX/PDF via pure-Python extra) + validation-status field (L) | `metku/reports`, `eurocodes/**` check APIs | PDF scope; touches every check | WP-3, WP-4 | golden-file renders; record schema tests; PDF built without external tools |
| WP-6 | FEM: `FEMSolver` Protocol, native solver behind it, results API (M) | `framefem/**` → `fem/**` | Protocol too native-specific | WP-0, G3 | `test_framefem_reference.py`; fake-solver test |
| WP-7 | **Second-order (P-delta) + buckling analysis** in native solver (L; flagged) | `fem/native/**` | numerical robustness, validation burden | WP-6 | Euler buckling, P-delta amplification vs analytical; OpenSees cross-check |
| WP-8 | OpenSees optional backend (`openseespy` extra) + CI cross-check; stored SAP/Robot references (M) | `fem/opensees`, `tests/fem_validation` | wheels for 3.15; commercial tools not in CI | WP-6 | same models agree within tolerance |
| WP-9 | Materials and sections: steel S235–S700, stainless, timber (EN 338/14080); sections from geometry (I, RHS/SHS, CHS, welded I/box, cold-formed); catalogue data files (Finnish suppliers, EN); merge `profiles`/`design`; section edition class attribute (L) | `materials/**`, `sections/**`, data files | catalogue licensing/provenance | WP-4, E2 | geometry vs catalogue tables; characterization |
| WP-10a | Member design: steel (and timber secondary) members; `structures/` → `members/`; ULS/SLS checks with calculation records (L); approved plan: [19-member-design-plan.md](19-member-design-plan.md) | `structures/steel/*member*`, `structures/timber/**`, `structures/beam.py` | 1.5k-LOC `timber_member.py` | WP-4, WP-5, WP-9 | `test_characterization_sections_members_cost.py`, worked examples |
| WP-10b | **Connection toolbox** `joints/toolbox`: plate bearing, bolt tension/shear/punching, weld resistances, EN 1993-1-8 component resistances; public, documented, with records and user-composition examples (L) | `eurocodes/gen1/en1993/en1993_1_8/**` (component_method, bolt data), new `joints/toolbox/**` | API design; completeness vs standard (human review) | WP-4, WP-5 | public worked examples, manufacturer tables, human checklist, records schema |
| WP-10c | **Standard-guided joints**: RHS truss joints (plane), end plate, fin plate, column base - only where the standard is clear, built on toolbox (L) | `structures/steel/{end_plate_joint,fin_plate_joint,column_base_joint}.py`, `eurocodes/gen1/en1993/en1993_1_8/rhs_joints.py` → `joints/**` | scope creep into unclear connections | WP-10b, G2 | `test_characterization_*`, worked examples, human sign-off |
| WP-10d | **Out of scope (documented, not built):** 3D/space truss joint design; other connection types lacking clear standard procedures; docs state "use the toolbox" (S docs only) | `docs/**` | – | WP-10b | docs lists out-of-scope items |
| WP-11 | Actions and combinations: EN 1990 auto-combinations + manual override; wind (EN 1991-1-4) and snow (EN 1991-1-3, **new**) generators (L) | `eurocodes/gen1/en1990`, `en1991/**` | snow new work; annex FI data | WP-4 | public worked examples |
| WP-12 | **Raami rewrite: one model 2D+3D, fluent builder API, JSON save/load, validation** (XL; flagged) | `raami/**` | largest item; blocks 1.0 | WP-3, WP-6, WP-10a, G4 | raami test-suite (existing + new), JSON round-trip |
| WP-13 | Trusses: plane, **3D space trusses** (geometry/analysis only, **no 3D joint design**), lattice girders; parametric families (Pratt, Warren, …) + free-form (L; flagged) | `raami/trusses/**` | space-truss modelling | WP-12 | benchmark trusses, parametric geometry tests |
| WP-14 | frame2d/truss2d parity audit, port needed features, delete both (M; irreversible) **DONE (G5 approved; deleted)** | `frame2d/**`, `truss2d/**` | hidden features | WP-12, WP-13, G5 | parity checklist; full suite; import-linter (no frame2d) |
| WP-15 | Optimization: generic core; curated tested solvers; others → `experimental` extra; `problems` (domain) separate; remove raami↔optimization cycle; objectives mass/cost/user-defined (L) **[core fixes, StrEnums, independence tests done: 09-optimization-core-fixes.md; solver contract, registry, GradientProvider, SLP/MISLP/GA/VNS rewrite done: 10-optimization-modularity.md; rest open]** | `optimization/**`, `optimization_problems/**` → `problems/**` | which solvers are "curated" | WP-2, WP-12 | `test_optimization_core.py`, ten-bar benchmark |
| WP-16 | Cost as optional add-on (S) | `cost/**` | duplicated classes | WP-2 | cost characterization |
| WP-17 | Plotting: frames, results, utilization (M) | `metku/plotting` | mpl backend in CI | WP-12 | image smoke tests (Agg) |
| WP-18 | Parallel execution (load combinations) + performance/run-time docs + progress reporting (M) | `fem`, `raami` | pickling/threads on Windows | WP-12, WP-7 | speed-up and equality tests |
| WP-19 | **Fire (EN 1993-1-2, EN 1995-1-2) and fatigue (EN 1993-1-9, new)** (L; flagged – see D2) | `eurocodes/gen1/**` | outside 1.0 "done" list | WP-4, WP-5 | public examples + human sign-off |
| WP-20 | Verification workflow: checklist, per-module human sign-off, validation statuses (M) | `docs/`, tests | needs licensed reviewer | WP-5 | statuses set only via signed checklist |
| WP-21 | Docs site (Sphinx/MkDocs), API reference, tutorials, validated worked examples, disclaimer (L) | `docs/**` | – | most WPs | docs build in CI; examples run as tests |
| WP-22 | Modern-Python pass per module (StrEnum, Literal, slots, no `import *`, hints) (M) | all | churn | WP-1 | ruff, mypy. **Remaining:** shrink the legacy baseline (77 ruff files, 135 unformatted files, 47 mypy modules), see 18-lint-baseline.md |
| WP-23 | Release 1.0.0: CHANGELOG with migration notes, version, build wheel, clean-env install on 3.12 and 3.15 (S) | `CHANGELOG.md`, `pyproject.toml` | – | all, G6 | clean-env smoke test |
| WP-24 | gen2 incremental, one part per sub-WP, human-provided sources only (post-gen1; may follow 1.0) | `eurocodes/gen2/**` | standards policy | WP-4, WP-20 | per-part tests + sign-off |

### Bug work items (found by raami tests; fix in owning WP, first as xfail tests)
| ID | Bug | Owner |
|---|---|---|
| B1 | `PortalTruss` applies truss line loads twice | WP-13 |
| B2 | framefem wrong internal forces with several `LineLoad`s on one element in one load case | WP-6 (fix early, affects validation) |
| B3 | `Raami.add()` rejects `MultiSpanSteelMember` | WP-12 |
| B4 | `ten_bar_truss` `design=True` AttributeError | WP-15 |
| B5 | **Done (AttributeErrors fixed; 3 xfails now tests):** `VierendeelTruss`/`SlopedTruss` tubular joint design AttributeErrors (plane joints, standard RHS rules) | WP-10c / WP-13 |
| B6 | `FrameNode` coordinate setter after `generate_fem` | WP-12 |
| B7 | `FrameMember.lcr` setter type | WP-12 |
| B8 | `SteelFrameMember.optimum_design` default material TypeError | WP-12 |
| B9 | `Raami.to_abaqus` options bug / mutable default | WP-12 |

## C. Approval gates
G1 plan + IAAP items; G2 eurocodes layout/annex design; G3 `FEMSolver` signature; G4 Raami 3D design (data model, builder API); G5 deleting frame2d/truss2d (irreversible; **done**); G6 release 1.0.0. Per-module verification sign-off (WP-20) is a human gate for every module. Commit/push only on user request.

## D. Conflicts, large items, feasibility
1. **Scope vs no pre-release:** WP-7, WP-12, WP-13, WP-5, WP-19 are large; recommend private internal milestones (unpublished tags) and a scope line for 1.0.
2. **1.0 "done" list:** member design, toolbox and standard-guided joints are now in; snow, fire, fatigue, timber checks still need a scope line (open decision 1). Joint scope narrowed: 3D truss joint design out.
3. **PDF without external installs:** LaTeX→PDF infeasible; pure-Python PDF extra feasible (WP-5).
4. **CI cross-check:** OpenSees feasible (extra); SAP/Robot only via stored references.
5. **Python 3.15 in matrix:** non-blocking until dependency wheels exist.
6. **Units package** is not a listed core dependency: decide core vs extra.
7. **Pydantic vs performance:** confine to boundary (spec §5).
8. **Second-order analysis and 3D** need new validation work, not just refactoring.

## E. Proposed module names (for review)
`metku.units`, `metku.models`, `metku.eurocodes`, `metku.materials`, `metku.sections`, `metku.members`, `metku.joints`, `metku.fem` (`fem.native`, `fem.opensees`), `metku.raami`, `metku.reports`, `metku.plotting`, `metku.optimization`, `metku.problems`, `metku.cost`. (Replaces `structures`, `framefem`, `optimization_problems`.)

## F. Decisions made
Recorded in `01-intent.md` ("Decisions made") and `02-spec.md`; includes: single package, Python >=3.12 (dev 3.15), no shims + CHANGELOG, MIT, CI matrix, pytest/ruff/mypy/import-linter, core deps list, pure-pip install, Pydantic v2 + JSON round-trip, units at boundary, Raami 3D rewrite, own FEM default + OpenSees optional, FI annex only, gen1 first, calc records + human sign-off, curated optimization + experimental extra, cost optional, plotting included, English only, no GUI/CLI, no pre-releases.

## G. Open decisions for the user
1. Scope of 1.0: are snow, fire, fatigue, timber checks in 1.0 or after? (Joint scope decided: spec §11.)
2. Units package: forallpeople as core/extra, or own thin layer; unified internal unit system (N, mm?).
3. `profiles`/`design` merge into `sections` (proposed: yes).
4. Approve proposed module names (§E).
5. Docs tool: Sphinx or MkDocs.
6. Minimum NumPy/SciPy versions; trim `requirements.txt` into `pyproject.toml`.
7. PDF: accept pure-Python PDF (limited typesetting) with LaTeX as source only?
8. Which optimization solvers are "curated".

## H. Readiness and first wave (G1 passed)
Ready now (no unmet dependency): **WP-0** and **WP-1**. Not yet ready: WP-2 (needs WP-1), WP-3 (needs units decision G-open 2), WP-4 (needs WP-0, WP-2, G2), WP-6 (needs G3 – ask user for G3 to start), WP-16 (needs WP-2).

Proposed first wave (parallel, disjoint files):
1. **WP-0** – baseline verification: touches only `tests/**` (fixes to tests/IAAP breakage go to the owning file only after review); runs `pytest tests`.
2. **WP-1** – packaging/CI: touches `pyproject.toml`, `setup.py`, `setup.cfg`, `requirements.txt`, `.github/workflows/**`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, PR template. No `metku/**`.
3. **WP-6a (after G3 approval)** – FEMSolver Protocol + bug B2 xfail/fix: touches `metku/framefem/**` and `tests/fem_and_optcore/**` only.
4. **WP-21a** – docs-site skeleton (decision Sphinx/MkDocs needed first; otherwise skip): touches `docs/**` except `docs/refactoring/**`.
Then wave 2: WP-2 (`pyproject.toml`, `tests/architecture/`) after WP-1; WP-4 (`metku/eurocodes/**`) after WP-2 and G2; WP-3 after the units decision.

## I. Definition of done for a work package (regression gate)
Per-WP test procedures, acceptance criteria, and the audit results are in
[`17-wp-verification-matrix.md`](17-wp-verification-matrix.md). A WP is **not done** until:
1. Its own tests pass (new behaviour has a characterization or analytical test first).
2. The regression audit is re-run: `python -m pytest -m wp_regression -q` (every earlier WP's intent), `lint-imports`, `python -m pytest tests -q` (and `tests/regression/test_examples_headless.py`), plus `ruff check .` / `mypy` per the matrix.
3. Every earlier WP whose intent is touched (column "Later WPs that can affect it" in the matrix) is re-checked; drift is fixed in this WP or logged as a bug item in section B.
4. The matrix row of this WP is updated (status, procedure, acceptance), its intent check is added to `tests/regression/test_wp_intents.py` (and removed from `NOT_STARTED`), and the drift table is refreshed.
5. `CHANGELOG.md` is updated for API changes; standards numerics stay human-verified (WP-20), a green run never marks anything verified.
