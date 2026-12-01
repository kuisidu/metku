# Test plan: materials, sections, eurocodes (gen1/gen2) and their combinations

Status: executed 2026-12-01 (see "Results" at the end). Scope: `metku.materials`, `metku.sections`, `metku.eurocodes`. Not touched: `metku/optimization*`, `tests/fem_and_optcore`.

## Intent
Systematically test the foundation modules alone and together, find defects, fix them (test first, failing before the fix), and record the remaining gaps so the next WP-9/WP-4 steps are well defined.

## Approach
1. **Unit tests** per module in `tests/materials_sections_eurocodes/`: `test_materials.py`, `test_sections.py`, `test_eurocodes_en1993.py`, `test_eurocodes_en1995.py`.
2. **Combination tests** (`test_combinations.py`): materials -> sections -> Eurocode design through the seam (`metku.sections.design_codes`, `metku.common.edition`): provider swap (steel and timber), explicit `design_code=`, edition selection through `get_code`, gen1/gen2 protocol conformance, import-cycle and cross-import checks (subprocess, plus `lint-imports`).
3. **Numerics** only against hand calculations / closed forms / widely published tabulated values (no licensed standard text was read). Standard-dependent values that are fixed here are flagged "needs human verification" below and in the test docstrings; only a human marks a module verified (WP-20).
4. Every defect: a test that fails on the old code, then the fix, in a commit labelled with the defect id (D1..).

## Constraints
- Characterization numbers in `tests/foundation` must not change (fixes only touch behaviour that was wrong or crashing).
- One labelled local commit per logical step, explicit paths only, no push.

## Results
See the section appended after execution.
