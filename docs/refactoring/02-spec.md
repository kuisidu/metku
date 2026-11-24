# 02 – Specification (metku v1.0.0)

Status: **APPROVED 2026-11-24** by the user, with the joint-scope amendment (spec §11).

## 1. Requirements
| ID | Requirement |
|---|---|
| R1 | Layered, independent modules; imports follow §3; enforced by import-linter. |
| R2 | `eurocodes` has explicit `gen1`/`gen2` editions + `common`; national parameters are `NationalAnnex` objects (FI for 1.0). |
| R3 | `materials`/`sections` never import members/joints/frameworks. |
| R4 | `members`/`joints` combine section + material + checks; no framework/FEM dependency. Member design is mandatory; joint design only per §11. |
| R18 | Public connection-design **toolbox** (building-block resistances) returning calculation records; users can compose their own connection tools. |
| R5 | FEM only via `FEMSolver` Protocol; native solver default, OpenSees optional extra. |
| R6 | `raami` is the sole framework, 2D+3D in one model; frame2d/truss2d deleted after porting. |
| R7 | `optimization` is generic (zero domain imports); domain problems in `problems`. |
| R8 | `cost` is an optional add-on. |
| R9 | Python >=3.12, develop on 3.15 (§6). |
| R10 | Behaviour-moving steps are proven by tests. |
| R11 | Single package `metku`; boundaries allow a later split. |
| R12 | gen1 (2005) complete/stable before gen2; gen2 incremental per part. |
| R13 | Units at API boundary only (§5). |
| R14 | Pydantic v2 models, JSON round-trip, embedded metadata (§5). |
| R15 | Checks return traceable calculation records + validation status (§7). |
| R16 | Install is pure `pip`, pure-Python wheels, no external installs. |
| R17 | Backend only: no GUI/web/CLI. English only. |

## 2. Target architecture (proposed names)
```mermaid
flowchart TD
    base[units, settings, helpers, models]
    materials --> sections --> eurocodes
    eurocodes --> mj[members, joints]
    mj --> raami
    fem[fem: FEMSolver, native, opensees] --> raami
    raami --> problems
    optimization --> problems
    cost -.optional.-> mj
    raami --> plotting
    eurocodes --> reports
```
- **eurocodes**: `common/`, `gen1/` (en1990 combinations, en1991 actions incl. wind 1-4 and snow 1-3, en1992–en1995 parts), `gen2/`, `national_annex` (FI).
- **sections**: steel I/RHS/SHS/CHS/welded I & box/cold-formed; properties from geometry; catalogues as bundled data files.
- **materials**: steel S235–S700, stainless, timber; `base.py`.
- **fem**: `FEMSolver` Protocol; native solver (first-order, P-delta, buckling); OpenSees adapter (extra).
- **raami**: builder API; members, nodes, loads, supports, plane/space trusses, lattice girders, parametric families + free-form.
- **reports**: renders calculation records to Markdown/HTML/LaTeX/PDF. **plotting**: frames, results, utilization (matplotlib).
- **optimization**: curated solvers in core; `experimental` extra for the rest. **problems**: structural problems, benchmarks.

## 3. Dependency rules
| Module | May import |
|---|---|
| units, settings, helpers, models | nothing in metku (models may use units) |
| materials | base modules |
| sections | materials, base |
| eurocodes | materials, base (inputs as plain values/Protocols; not sections/members) |
| reports | base (records are plain data) |
| cost | base |
| members, joints | eurocodes, sections, materials, cost*, reports, base |
| fem (interface, native, opensees) | base only; adapters only their own backend |
| raami | members, joints, sections, materials, eurocodes, cost*, fem interface, base |
| plotting | raami, fem results, base |
| optimization | helpers only |
| problems | optimization, raami, members, joints, cost, … |

\* optional dependency via Protocol/lazy import. Nothing imports `examples`.
Current violations live in a shrinking `ignore_imports` list (never grows). Enforcement: import-linter contracts (layers/forbidden/independence) in `pyproject.toml`, run in CI and via a pytest wrapper; an `ast` test forbids `import *`.

## 4. Public API
Documented public API (`__all__`, API reference); anything else may change without notice. SemVer from 1.0. No import-time side effects. Dependencies passed via constructors/Protocols.

## 5. Units and data model
- User-selectable units (forallpeople or own thin layer – open decision) for modelling and results, converted **only at the public API boundary**; internals use plain floats in one fixed system.
- Pydantic v2 models for public models/results; JSON/dict serializable; structural models save/load with JSON round-trip tests. Every model/result embeds `metku_version`, Eurocode edition and national annex.
- Strict validation at construction with clear, suggestive errors.
- Pydantic stays at the boundary/serialization layer; hot loops use NumPy arrays/floats.

## 6. Python and engineering standards
- `requires-python >=3.12`; CI 3.12–3.15 × Windows/Linux/macOS. No 3.13+-only syntax/APIs; `typing_extensions` where needed.
- Type hints on public APIs; `StrEnum` for closed option sets; `Literal` for one-offs; Protocols at boundaries; `@dataclass(slots=True)` for internal containers.
- No wildcard imports; `logging` not `print`; progress callbacks for long runs; `pathlib`.
- Identifiers: Eurocode symbols where they match the standard (`N_Ed`, `fy`, `gammaM0`), PEP 8 elsewhere; ruff naming ignores scoped to eurocode/check modules.
- Performance: vectorised NumPy; independent load combinations in parallel (`concurrent.futures`); documented expected run times. Compiled extensions only if profiling shows need and pip install stays pure.
- Tooling: pytest, ruff, mypy, import-linter, GitHub Actions. Docs: Sphinx or MkDocs (open decision).

## 7. Calculation records and verification
- A check returns a record: quantity, formula, clause reference, inputs, intermediate values, result, utilization, edition, annex, **validation status** (`unverified` / `verified: source, edition, reviewer, date`).
- Renderers: Markdown, HTML, LaTeX source, PDF. PDF must not need external installs: generate directly with a pure-Python optional extra (e.g. fpdf2/reportlab); **LaTeX→PDF is not feasible without TeX**, so LaTeX is provided as source only. Typeset-quality PDF would need user decision.
- Human sign-off per design module before it is marked verified; tracked in `docs/refactoring/verification-checklist.md`, later `VALIDATION.md`.
- Docs carry the disclaimer that results must be checked by a qualified engineer.

## 8. Breaking changes and releases
Clean break from 0.x: no shims/aliases; `CHANGELOG.md` with "Migration from 0.x". No public releases before 1.0.0. SemVer afterwards; co-author review for each release.

## 9. Standards policy
SFS-licensed Eurocode PDFs stay outside the repo; AI tools never read, summarise, OCR or mine them. Verification: human-checked checklist, public worked examples (cited), manufacturer/catalogue tables. No verbatim standard text/tables in the repo. Gen2 only from human-provided formulas, per part.

## 10. FEM validation
Analytical/benchmark tests (cantilever, portal, Euler buckling, P-delta amplification, ten-bar truss) plus OpenSees cross-check in CI (optional extra; skipped if unavailable) and stored human-generated SAP/Robot reference results (commercial tools cannot run in CI).

## 11. Member and joint design scope (approved amendment)
- **Member design (must):** steel members (gen1 EN 1993-1-1 etc.), timber secondary; ULS/SLS checks returning calculation records.
- **Connection toolbox (public API, `metku.joints.toolbox`):** documented stateless functions for building-block resistances – plate bearing, bolt tension/shear/punching, weld resistances, EN 1993-1-8 component resistances (component-method pieces). Each returns a value plus calculation record (clause, inputs, intermediates). Fully documented with examples so users compose their own connection tools. Depends only on `eurocodes`/`materials`/base.
- **Standard-guided joints (provided):** truss joints using the standard RHS joint rules (2D/plane), end plate, fin plate, column base - only where the standard gives clear procedures; built on the toolbox.
- **Out of scope for 1.0 (left to the user, toolbox available):** 3D (space) truss joint design; other connection types without clear standard procedures; joint design inside optimization beyond standard-guided joints.
