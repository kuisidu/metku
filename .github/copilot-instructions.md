# metku – Copilot instructions

v1.0.0 refactoring in progress. Read `docs/refactoring/01-intent.md`, `02-spec.md`, `03-plan.md`; structure in `CODE_MAP.md`.
Backend library for structural engineers (steel frames/trusses first, timber secondary); no GUI/CLI; English only; MIT; single package `metku`.

## Build / test
- Install: `pip install -r requirements.txt` (moving to `pyproject.toml` + extras). 
- Tests: `python -m pytest tests` (`tests/foundation`, `tests/fem_and_optcore`); legacy in `metku/**/test_*.py`.
- Planned: `ruff check .`, `ruff format --check .`, `mypy metku`, `lint-imports`; CI on 3.12–3.15 × Win/Linux/macOS.

## Conventions
- Python >=3.12 (develop on 3.15): no 3.13+-only features. Core deps only numpy/scipy/pandas/matplotlib/pydantic v2; rest optional extras; pip install must stay pure.
- Layers: base → materials → sections → eurocodes → members/joints → raami → problems; `fem`, `optimization` independent. No cycles, no `import *` (import-linter).
- `StrEnum` closed sets, `Literal` one-offs, `Protocol` at boundaries (`FEMSolver`), `@dataclass(slots=True)`; Pydantic v2 at boundary only; `logging`, never `print`.
- Units only at public API boundary; internals plain floats. Eurocode symbols (`N_Ed`, `fy`, `gammaM0`) where they match the standard, PEP 8 elsewhere.
- Checks return calculation records (formula, clause, inputs, result, validation status). Eurocodes explicit `gen1`/`gen2`, FI national annex.
- Checks: member design (must); connection toolbox `joints.toolbox` (public building blocks with calc records); standard-guided joints only where the standard is clear (plane RHS truss joints, end plate, fin plate, column base). 3D truss joint design out of scope; other connections left to users via the toolbox.
- `raami` is the only framework; add nothing to `frame2d`/`truss2d` (to be deleted). No deprecation shims; log changes in `CHANGELOG.md`.
- Plan before code; characterization test first; small diffs; no commit/push unless asked.

## Standards policy
Never read or mine SFS-licensed Eurocode PDFs (outside repo). Verify via human checklist, public worked examples, manufacturer tables; cite sources. Only humans mark a module verified.

## Known pitfalls
- `from metku.frame2d.frame2d import *` (~31 places); cycles raami↔optimization, eurocodes→structures/raami, materials↔eurocodes/framefem.
- Duplicate class names (framefem vs `loads/`/`sections/`; settings; cost `workshop.py`); `ibeam_test.py` stale `metku.structopt` import.
- Eurocodes moved to `metku/eurocodes/gen1/...`; old `metku.eurocodes.en1993...` paths gone.
- Open bugs (plan B1–B9): PortalTruss double line loads; framefem multi-LineLoad forces; `Raami.add` rejects MultiSpanSteelMember; ten_bar `design=True`; tubular joint design AttributeErrors; FrameNode setter after `generate_fem`; `lcr` setter; `optimum_design` material; `to_abaqus` options.
