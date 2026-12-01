# 01 – Intent (metku v1.0.0 refactoring)

Status: updated after the 50-question intent interview · Branch: `metku-refactoring-v1.0` · Structure snapshot: `CODE_MAP.md`

## What
A total refactoring of `metku` (~85k LOC, version 0.1.35) into a **production-grade, installable Python backend library** for structural engineers and designers, released as **v1.0.0**.

- Users write Python scripts/notebooks. metku is a **backend only**: no GUI, web or CLI; others build frontends on top.
- Main capability: **steel structures (frames and trusses)**; timber is secondary.
- Language: English only (code, docs, error messages).

## Why
- Tangled packages (CODE_MAP §4): raami↔optimization cycle, eurocodes→structures/raami, materials↔eurocodes/framefem, timber_member→frame2d, ~31 `import *` uses.
- Three overlapping frameworks (frame2d, truss2d, raami) and overlapping section APIs (`sections`, `profiles`, `design`).
- Little test coverage outside the base layer; hard-wired FEM; no edition/national-annex abstraction; no traceable calculation output.

## Decisions made (supersede earlier text)
**Product**
- PyPI-style library; single distributable package `metku` with clean internal module boundaries (swappable modules, import-linter contracts; splitting later stays possible).
- No public releases (not even pre-releases) before 1.0.0.
- **1.0 is done when:** Raami (2D + 3D), **member design (gen1 EN 1993)**, **connection-design toolbox**, **standard-guided joints**, FEM with second-order analysis, optimization core and docs are done.
- Semantic versioning with a documented public API; anything outside it may change. MIT licence. Docs carry a disclaimer: results must be checked by a qualified engineer.
- Identifiers: Eurocode symbols (`N_Ed`, `fy`, `gammaM0` style) where they match the standard; PEP 8 elsewhere. Clean module renames now (proposed names in plan §E).

**Process / quality**
- CONTRIBUTING.md + code of conduct; co-author review required.
- CI on GitHub Actions: Python 3.12–3.15 × Windows/Linux/macOS; ruff, mypy, import-linter, pytest.
- Docs site (Sphinx or MkDocs) with API reference, tutorials and validated worked examples.
- Clean break from 0.x: no deprecation shims; `CHANGELOG.md` with migration notes.

**Python / dependencies / performance**
- Python >=3.12 (no 3.13+-only features), developed primarily on 3.15.
- Core dependencies: numpy, scipy, pandas, matplotlib, pydantic v2. Everything else is an optional extra.
- **Ease of install overrides performance:** pure `pip install`, no external installs, pure-Python wheels for 1.0; compiled extensions (Cython/Rust) only if profiling shows need and pip install stays intact.
- Performance via vectorised NumPy and parallel execution where possible (e.g. independent load combinations); documented expected run times; progress reporting. Logging via `logging` (never `print`) plus progress callbacks.

**Units and data model**
- Units package (e.g. forallpeople) with user-selectable units for modelling and results, enforced only at the public API boundary; internals use plain floats in one fixed unit system.
- Pydantic v2 models; every model and result is serializable (JSON/dict); structural models save/load by JSON round-trip; each model/result embeds metku version, Eurocode edition and national annex.
- Strict validation: invalid input raises clear errors with suggestions at construction time.
- Primary interface: fluent, code-driven Raami builder API.

**Structures / FEM**
- 3D needed in 1.0; `Raami` is rewritten as one model for 2D and 3D; needed frame2d features ported; frame2d/truss2d deleted.
- Trusses: plane trusses, 3D space trusses and lattice girders; parametric families (Pratt, Warren, …) plus free-form nodes/members.
- FEM: first-order, second-order (P-delta) and buckling analysis. Own solver is default; OpenSees an optional backend behind the `FEMSolver` Protocol.
- FEM validated against analytical/benchmark solutions **and** cross-checked against another tool (OpenSees/SAP/Robot) in CI.

**Design**
- Sections: steel I (IPE/HEA/HEB), RHS/SHS, CHS, welded I/box, cold-formed; properties computed from geometry and cross-checked against catalogue tables; catalogues bundled as data files (Finnish suppliers, EN profiles). Cross-section edition is a class attribute (member checks it).
- Materials: steel S235–S700 and stainless (EN 10025/EN 10088); timber (EN 338/14080).
- Checks: **member design is a must**. **Connection design** only where the standard gives clear procedures (truss joints with standard RHS joint rules; end plate, fin plate, column base where the standard is clear). **3D truss joint design is out of scope** (too complex). Other connections are left to the user, but metku provides a public, documented **toolbox** of building-block functions (plate bearing, bolt tension/shear/punching, weld resistances, EN 1993-1-8 component resistances) so users can build their own connection design tools. Limit states ULS, SLS, fire (EN 1993-1-2, EN 1995-1-2) and fatigue.
- Load combinations: automatic EN 1990 with manual override. Actions: generated wind (EN 1991-1-4) and snow (EN 1991-1-3).
- National annex: Finland (FI) only for 1.0; others pluggable. Eurocodes: gen1 complete and stable first; gen2 incrementally, part by part.

**Calculation records and trust**
- Design checks return traceable records (formula, clause, inputs, intermediate values, result) with built-in Markdown/HTML, LaTeX and PDF rendering (PDF must not need external installs – see conflicts).
- Each verified calculation carries a validation status (source/edition verified against). Verification is continuous: a human reviewer signs off each design module before it is marked verified. AI tools never read the licensed PDFs.

**Optimization / cost / plotting**
- Optimization is a core feature (objective: mass, cost or user-defined). Curated, tested solver set ships in core; the rest moves to an `experimental` extra.
- Cost is an optional add-on module. Plotting of frames, results and utilization is part of the library.

## Constraints
- Docs/plan first; code follows the approved plan. Nothing committed or pushed by AI without explicit request.
- SFS-licensed Eurocode PDFs stay outside the repo and are never read or mined by AI tools (spec §9).
- Numerical behaviour preserved unless a change is explicitly approved; characterization tests first.
- Humans decide high-risk, irreversible or licence-sensitive items (deleting frame2d/truss2d, release, verification sign-off).

## Conflicts and feasibility concerns (handling in `03-plan.md` §D)
1. Scope vs "no pre-release": 3D Raami + second-order + calc reports + gen1 EN 1993 + docs is very large; long period without external feedback.
2. 1.0 "done" list now includes member design, toolbox and standard-guided joints; still omits timber, fire, fatigue, wind/snow – yet they are listed as capabilities. Needs a scope line (open decision).
3. PDF export without external installs: LaTeX→PDF is infeasible without TeX; direct pure-Python PDF (optional extra) is feasible but limited.
4. Units package (forallpeople) is not on the core-dependency list: must be core or optional extra.
5. CI cross-check against SAP/Robot is impossible (commercial); only stored human-generated reference results. `openseespy` wheels for 3.15 uncertain.
6. Python 3.15 in the CI matrix: third-party wheels (scipy, ortools, deap, openseespy) may lag.
7. Pydantic models vs "plain floats internally" and performance: keep Pydantic at the boundary/serialization layer only.
8. Fatigue (EN 1993-1-9) and snow (EN 1991-1-3) do not exist in the repo yet: new development, not refactoring.
9. Ruff naming rules conflict with Eurocode symbols: scoped ignores needed.
