# Plan 16: one material model, rebuilt welded sections, calculation records (WP-5 start)

Status: executed 2026-12-01 (results at the end). Continues `13-materials-sections-eurocodes-tests.md` (open items: three material models, `WBSection`/`WQSection`, S420 and `fy_40` xfails) and starts WP-5.

## Step 1: one material model
**Problem.** `materials.steel.SteelMaterial` (dataclass, rho in kg/m3, no `G`), `materials.steel_data.Steel`/`StainlessSteel` (name lookup, rho in kg/mm3, `G`, `eps`, fire temperature methods) and `materials.base.Material` (timber, rho in kg/m3) describe the same thing; sections only accept a numeric fy.

**Design.**
- `metku.materials.steel.SteelMaterial` is the single source of truth: `name, fy, fu, fy_40, fu_40, E, nu, rho` (MPa, kg/m3), derived `G`, `young`, `density` (kg/m3), `eps`, fire methods (lazy import of EN 1993-1-2, no cycle). It subclasses `materials.base.Material`, so steel and timber share E, G, nu and rho semantics.
- The grade table lives only in `materials/steel.py` (`GRADES`, `STAINLESS_GRADES`); `Steel.S235` ... are attributes generated from it, `Steel.get("S355")` looks a grade up.
- Thin shims, not new models: `steel_data.Steel(grade)` / `steel_data.StainlessSteel(grade, product)` return `SteelMaterial` instances with the old attributes (`rho` stays in kg/mm3 there until callers are migrated); `steel_data.steels` / `stainless` are views of the table.
- Units at the API boundary: `SteelMaterial.from_quantities(fy=..., fu=..., E=..., rho=...)` accepts pint quantities or strings (via `metku.units`), stores plain MPa / kg/m3 floats.
- `SteelSection.material` accepts a `SteelMaterial`, a grade name, or a numeric fy that names a catalogued grade (`ValueError` listing grades otherwise).
- S420: fu 520 (EN 10025-3, N/NL up to 40 mm); `fy_40` of S235/S275/S355 = 215/255/335 (EN 10025-2, 40 < t <= 80 mm). **Needs human verification** (values taken from the previously recorded xfail reasons; the standards were not read). Both xfails become real tests.
- Risk: several modules read `steel_data.Steel(...).fy/.E/.rho`; characterization tests and the full suite guard them.

## Step 2: welded sections
- `WQSection` accepts scalar `b`/`tf` (symmetric flanges) as well as per-flange lists.
- `WBSection` (welded box) is rebuilt from geometry, constructible, with closed-form properties (A, I, Wel, Wpl, It by Bredt, shear area), buckling curves, classification and the uniform `draw()` outline. New signature `WBSection(h, tw, b, tf, fy=355, weld_throat=5)`; `b`, `tf` scalar or `[top, bottom]`. The old class (copied from WQ, not constructible) is replaced; the old lip argument is dropped.

## Step 3: calculation records
- `metku.common.records`: plain, serialisable dataclasses `CalcInput(name, value, unit)` and `CalculationRecord(quantity, symbol, result, unit, formula, clause, inputs, intermediates, utilisation, edition, annex, validation_status, notes)` with `to_dict`/`from_dict`/`to_json`/`to_markdown`. No dependency on any other metku package; units are pint-parsable strings (tested against `metku.units`).
- EN 1993-1-1 gen1 gets `*_record` functions next to the existing ones (`tension_resistance`, `compression_resistance`, `bending_resistance`, `shear_resistance`, `slenderness`, `buckling_reduction_factor`, `buckling_strength`), optionally with an action effect to give the utilisation. Existing functions and their results do not change; records are computed from the same functions.
- `SteelSection.resistance_records(...)` collects N, M, V records through the injected provider (`self.code`); a provider without record functions raises `NotImplementedError`.
- `validation_status` is always `unverified`; only humans change it (WP-20). Reports rendering (WP-5 rest: LaTeX/HTML/PDF) is out of scope here; Markdown is the minimum.

## Tests
Materials (single model, shims, units, S420/fy_40), sections (WQ scalar, WB properties against hand calculations and the outline), records (schema, JSON round trip, equality with the plain functions, utilisation, units, Markdown). `lint-imports` must stay green.

## Results

**Step 1 (commit "materials: one SteelMaterial model ...").** `metku.materials.steel` holds the model (`SteelMaterial(Material)`) and the only grade table (`GRADES`, `STAINLESS_GRADES`); `steel_data.Steel/StainlessSteel` are subclasses that keep name construction and a kg/mm3 `rho`; `steels`/`stainless` are generated views. Defect D15: S420 fu 500 -> 520 and `fy_40` 215/255/335 for S235/S275/S355 (both former xfails are tests now; values come from the earlier recorded xfail reasons, **human verification needed**). Sections accept a `SteelMaterial`; an uncatalogued numeric fy raises `ValueError`. The import-linter ignore moved to `materials.steel -> en1993_1_2` (lazy import, still WP-4 debt). Not unified: timber (`Timber(Material)` already shares the base), `Material.density` of the mm-based internals (`SteelSection.density`, eurocode constants stay kg/mm3), `raami`/`ten_bar` use `Material` directly.

**Step 2 (commit "sections: WBSection rebuilt ...").** `WBSection(h, tw, b, tf, fy, weld_throat)` constructible; properties checked against closed forms and outline integration; buckling curves (b; LT c/d by h/b) and the combined-state web class (conservative: compression class) **need human verification**. `WQSection` accepts scalar flanges. All welded-section xfails removed.

**Step 3 (this commit).** `metku.common.records` (`CalcInput`, `CalculationRecord`, JSON/Markdown, `result_quantity()` via pint), seven `*_record` functions in gen1 EN 1993-1-1 (tension, compression, bending, shear, slenderness, chi with Phi, buckling resistance) and `SteelSection.resistance_records()` (N_Rd, M_Rd, V_Rd with utilisation from the section's actions). Plain functions unchanged. Open (WP-5 rest): records for the remaining checks (interaction, classification, LTB, joints, timber), `reports` rendering beyond Markdown (HTML/LaTeX/PDF), validation-status workflow (WP-20), a record-returning variant of `SteelMember` checks, and a gen2 counterpart when gen2 is implemented.
