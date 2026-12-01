# Test plan: materials, sections, eurocodes (gen1/gen2) and their combinations

Status: executed 2026-12-01 (see "Results" at the end). Scope: `metku.materials`, `metku.sections`, `metku.eurocodes`. Not touched: `metku/optimization*`, `tests/fem_and_optcore`.

## Intent
Systematically test the core domain modules (materials, sections, eurocodes) alone and together, find defects, fix them (test first, failing before the fix), and record the remaining gaps so the next WP-9/WP-4 steps are well defined.

## Approach
1. **Unit tests** per module in `tests/materials_sections_eurocodes/`: `test_materials.py`, `test_sections.py`, `test_eurocodes_en1993.py`, `test_eurocodes_en1995.py`.
2. **Combination tests** (`test_combinations.py`): materials -> sections -> Eurocode design through the seam (`metku.sections.design_codes`, `metku.common.edition`): provider swap (steel and timber), explicit `design_code=`, edition selection through `get_code`, gen1/gen2 protocol conformance, import-cycle and cross-import checks (subprocess, plus `lint-imports`).
3. **Numerics** only against hand calculations / closed forms / widely published tabulated values (no licensed standard text was read). Standard-dependent values that are fixed here are flagged "needs human verification" below and in the test docstrings; only a human marks a module verified (WP-20).
4. Every defect: a test that fails on the old code, then the fix, in a commit labelled with the defect id (D1..).

## Constraints
- Characterization numbers in `tests/characterization` must not change (fixes only touch behaviour that was wrong or crashing).
- One labelled local commit per logical step, explicit paths only, no push.

## Results

**Tests added** (`tests/materials_sections_eurocodes/`, ~270 cases): `test_materials`, `test_sections`, `test_eurocodes_en1993` (1-1, 1-5), `test_eurocodes_en1995` (1-1, 1-2 charring, fire protection), `test_combinations` (materials -> sections -> design through `metku.sections.design_codes`; steel and timber provider swap; explicit `design_code`; edition selection and `get_code`; gen1/gen2 protocol conformance; national annex selection; layering checked in fresh interpreters). The seam itself had no defects.

**Defects fixed** (each test failed before its fix; two `tests/characterization` characterization pins that encoded old bugs were updated deliberately):

| id | defect | fix |
|----|--------|-----|
| D1 | `materials.steel.StainlessSteel` E = 200 (MPa) | 200e3 |
| D2 | `steel_data.StainlessSteel.eps` used E/200000 | E/210000 |
| D3 | `Timber(T.D..)` defaulted to softwood | hardwood inferred for D classes |
| D4 | `SteelSection` Iy/Iz/Wpl/Wel setters overwrote both axes when `rotate=True` | else branch |
| D5 | `CHS` Iy/Iz/Wely/Wply IndexError; `torsion_modulus` returned It | per-axis arrays; `torsion_constant()` and Wt |
| D6 | `fy=460` -> KeyError "S460" | grade S460 (= S460M values) |
| D7 | `CustomCHS` called missing methods | uses existing ones |
| D8 | `IPE(301)` -> UnboundLocalError | ValueError |
| D9 | EN 1993-1-1 B.1 class 3/4 `kyy`, `kzz`: min(lambda, 0.6) | min(0.6 lambda, 0.6) **(human verification needed)** |
| D10 | EN 1993-1-5 `buckling_factor_internal(psi<-3)` UnboundLocalError | ValueError |
| D11 | EN 1993-1-5 `buckling_factor_outstand(1, "support")` = 23.8 | 0.43 |
| D12 | EN 1995-1-2 hardwood 290 < rho_k < 450 -> None | `>= 290` |
| D13 | EN 1995-1-2 `d_char_n` discontinuous at t = t_f | `<=` |

**Remaining gaps / xfails**
- `WBSection` (welded box) is not constructible (undefined `Ab`, `tt`, `tb`); `WQSection` only accepts per-flange lists. Both strict xfails; rebuild from geometry in WP-9.
- Open xfails in `tests/characterization`: `Steel.S420.fu` (500 vs 520) and `fy_40` equal to `fy`; need a human decision on the product standard (EN 10025-2/-3/-4).
- Three material systems (`materials.base.Material`, `steel.SteelMaterial`, `steel_data.Steel`) and sections accept only a numeric fy (a `SteelMaterial` object is not accepted); unify in WP-9.
- `Material.density` unit is inconsistent (timber kg/m3, steel kg/mm3).
- `internal_part_comp_bend`/`outstand_part_in_compression` treat `e > 1` as a yield strength: wrong for fy < 235 (eps > 1).
- `epsilon(0)` ZeroDivisionError; `charring_speed` returns None for softwood rho_k < 290; verbose branches use `print`; `SteelSection.stress_ratio` is inconsistent for list `Med`; `TimberSection` has no Iy/Iz.
- Not covered: EN 1993-1-2 beyond reduction factors, EN 1993-1-3 (cold-formed), EN 1993-1-8 (joint toolbox/RHS joints beyond `tests/characterization`), EN 1994, EN 1991, composite sections, gen2 (all skeletons).
- Values taken from memory of public tables (fire reduction factors, Table B.1) are marked "needs human verification"; no licensed text was read.

**Next steps per the plan**: WP-4 finish (gen1 layout + upward imports; `materials <-> eurocodes` lazy import in `steel_data` still exists); WP-5 calculation records (every check function here returns a bare float); WP-9 sections from geometry and unified material model, remove/rebuild `WBSection`/`WQSection`; WP-20 human sign-off checklist for D9 and the fire/charring tables; then WP-10b toolbox tests, WP-11 actions.

Verification: `pytest tests --ignore=tests/fem_and_optcore` 704 passed; `lint-imports` 11 kept, 0 broken. One failure, `tests/packaging/test_clean_install.py::test_optional_solver_without_its_package_names_the_extra`, belongs to the other session's uncommitted `optimization/solvers/ga.py` work.

