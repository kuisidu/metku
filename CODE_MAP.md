# metku – Code map (preparation for refactoring)

All source lives in the single top-level Python package `metku/` (~85 k lines of Python, ~190 files). Sub-packages mix several concerns; this document groups them by function and records how the groups depend on each other. Line counts are approximate. Dependencies come from `import metku.*` statements.

## 1. Overview

```mermaid
flowchart TD
    Z[Foundation: settings, helpers, materials, profiles]
    S[Sections: sections, design]
    E[Eurocodes: eurocodes]
    M[Member/joint models: structures]
    F[FEM: framefem]
    R[raami]
    O[Optimization]
    C[Cost]
    Z --> S --> E
    E --> M
    F --> R
    M --> R
    R -. 6 imports .-> O
    O -. 1 import .-> R
    E -. rhs_joints .-> R
    C --> M
    C --> R
```

| Group | Package(s) | ~LOC |
|---|---|---|
| A. Design checks (Eurocodes) | `eurocodes` | 10.3k |
| B. Cross-sections & materials | `sections`, `materials`, `profiles`, `design` | 9.4k |
| C. Structural members & joints (design objects) | `structures` | 8.4k |
| D. FEM solver | `framefem` | 3.7k |
| F. Framework | `raami` | 10.6k |
| G. Optimization | `optimization` | 20.1k |
| H. Cost | `cost` | 1.8k |
| I. Misc / support | `settings`, `helpers`, `sandwich`, `examples`, `tests`, `log_to_file.py` | ~2.2k |

## 2. Groups

### A. Dimensioning / design checks – `metku/eurocodes`
Eurocode formulas and resistance checks. Two generations side by side; the edition is always explicit (no default, no re-exports from `metku.eurocodes`). See `metku/eurocodes/README.md`.
- `common/` ? `EurocodeGen` (GEN1/GEN2), `EditionMismatchError`, `require_same_edition`, `get_code(edition, part)` registry, `EN1993Part1_1` Protocol, `NationalAnnex` dataclass.
- `gen1/` ? first generation (EN 199x:2002-2006 editions); `national_annex.py` holds `FI`.
  - `en1991/` ? actions: `en1991.py`, `en1991_1_4.py` (wind), `loadIDs.py`.
  - `en1992/` ? concrete (`en1992_1_1.py`, `constants.py`).
  - `en1993/` ? steel: `en1993_1_1.py` (members), `en1993_1_2.py` (fire), `en1993_1_5.py` (plates), `en1993_1_3/` (cold-formed), `en1993_1_8/` (joints: `en1993_1_8.py`, `rhs_joints.py`, `component_method.py`).
  - `en1994/` ? composite; `en1995/` ? timber (`en1995_1_1.py`, `en1995_1_2.py` fire, `fire_protection.py`).
- `gen2/` ? second generation (2022 editions): skeleton with the same layout, stubs only (`IMPLEMENTED = False`).

Design objects (`SteelMember`, `TimberMember`, `EndPlateJoint`, `FinPlateJoint`, `ColumnBase`, ...) take a required `code_edition`; mixing generations raises `EditionMismatchError`.

Mostly procedural functions/classes with no FEM dependency. Coupling: `rhs_joints.py` imports `structures.steel.steel_member.SteelMember` and `raami.frame_member.SteelFrameMember` (design layer reaching up into the frame layer – circular risk); `en1993_1_1` etc. import `materials`; `eurocodes` also imports `cost` once.

### B. Cross-sections, materials, profile data
- `sections/` – section classes with geometric properties and per-section checks: `steel/` (`ISection.py`, `wi.py` welded I, `wq.py`, `wbox.py`, `RHS.py`, `CHS.py`, `steel_section.py` base, `catalogue.py` profile tables, `profile_data.py`), `timber/timber_section.py`, `composite/` (`composite_beam.py`, `composite_column.py`), plus `cross_sections.py`, `IPE.py`. Depends on `eurocodes`, `materials`.
- `materials/` – `steel.py` (`SteelMaterial`, `Steel`, `StainlessSteel`), `steel_data.py`, `timber_data.py`. Imports `eurocodes.en1993_1_2` and `framefem` (small bidirectional coupling with A and D).
- `profiles/` – newer, slim `steel/isections.py` + `isection_formulas.py` (+ tests); appears to be a rewrite of I-section handling that overlaps with `sections/steel/ISection.py`.
- `design/` – tiny (126 LOC): `cross_section.py`, `steel_section.py` (`CrossSection`, `SteelSection` dataclasses over EC3-1-1); an early new-style design API, only used by tests. Overlaps with `sections`.

### C. Structural members and joints – `metku/structures`
Design-level objects combining section + material + Eurocode checks:
- `steel/`: `steel_member.py` (`SteelMember`), `tapered_steel_member.py`, `cf_steel_member.py`, `beam.py`, `plates.py`, `stressed_skin.py`, `roof_truss.py`; joints `end_plate_joint.py`, `column_base_joint.py`, `fin_plate_joint.py`.
- `timber/`: `timber_member.py` (`TimberMember`, 1.5k LOC), `clt_slab.py`.
- `truss.py` – truss helper.
Depends on `eurocodes`, `sections`, `materials`, `cost`. `structures` also uses `framefem` directly (to be decoupled for timber).

### D. FEM – `metku/framefem`
Self-contained 2D/3D frame finite-element solver:
- `framefem.py` – `FrameFEM` (assembly/solve), `FEMNode`, `Element`, `Material`, `Section`, `Support`, `Load`, `LoadCase`, etc.
- `elements/` – `ebbeam.py` (`EBBeam`, `EBBeam3D`), `eb_semi_rigid_beam.py`, `rod.py`, `springs.py`.
- `loads/` (`PointLoad`, `LineLoad`), `sections/beamsection.py`.
Only imports itself; used by `raami`, `structures`, `materials`. Note duplicate class names inside (`framefem.py` vs `loads/`, `sections/`).

### E. Removed – `metku/frame2d` and `metku/truss2d`
Deleted at gate G5 (clean break, no shims); `raami` replaces both. The frame2d/truss2d-bound `optimization_problems` modules (benchmarks, calculations, results, most problems) and examples were removed with them.

### F. Framework – `metku/raami`
The single framework (2D and 3D):
- `raami.py` – `Raami` (main frame/FEM model), `frame_member.py` (`FrameMember`, `MultiSpanMember`, `SteelFrameMember`, `MultiSpanSteelMember`, `MemberGroup`), `frame_node.py`, `frame_loads.py`, `frame_supports.py`, `raami_enums.py`, `raami_functions.py`, `exports.py` (Abaqus export).
- Trusses: `raami_plane_truss.py` (`PlaneTruss`, `SlopedTruss`, chords, braces, tubular joints), `raami_portal_truss.py`, `raami_simple_truss.py`, `raami_vierendeel.py`, `raami_truss_opt.py`.
Depends on `framefem` (12 imports), `sections`, `eurocodes`, `cost`, `structures` (1), and `optimization` (6 imports, e.g. in `raami_truss_opt.py`). `optimization/problems/raami_truss_optimization.py` imports `raami` back → circular dependency between F and G.

### G. Optimization – `metku/optimization`
- Core: `structopt.py` (`OptimizationProblem`, variable/constraint classes), `variables.py`, `variable_group.py`, `constraints.py`, `objective.py`, `opt_functions.py`, `constants.py`, `optimzation_enums.py`, `to_csv.py`.
- `solvers/` – `optsolver.py` base; GA, PSO (+`pso_deap`), ACO, VNS, BnB, LP/MILP/MISLP, SLP/SLQP/SLSQP, MMA, CONLIN, ALM, trust region, steepest descent, two-phase, grid search.
- `problems/` – remaining problems: `truss_milp.py`, `raami_truss_optimization.py`, `end_plate.py`, `ibeam_test.py`. The frame2d-bound `benchmarks`, `calculations`, `results` and the other problems were deleted with frame2d.
Generic solver code (solvers, core) is independent of structures; only `raami_truss_optimization.py` and `truss_milp.py` use `raami`. `ibeam_test.py` imports a non-existent `metku.structopt` (stale path).

### H. Cost – `metku/cost`
`cost_calculation.py`, `cost_data.py`, `workshop.py` (fabrication cost centres: blasting, cutting, drilling, welding, painting, assembly). Used by `structures`, `raami`, `eurocodes`. `workshop.py` defines duplicated class names and `cost_calculation.py` partly overlaps.

### I. Support / other
- `settings/` (`settings.py`, `units.py`) – units/parameters, duplicated classes in both files; `helpers/upper_str_enum.py`.
- `sandwich/sandwich.py` – sandwich panel design (`SandwichPanel`, `Face`, `Core`, `SandwichScrew`).
- `examples/` – scripts using raami and optimization.
- `tests/` – tests for `framefem`, steel/sections, `wisection` (raami, optimization, eurocodes tests live in the top-level `tests/`). Others exist in-package (`sections/steel/test_*.py`, `profiles/steel/test`).
- `doc/` (repo root) – three notebooks; `README.md`.

## 3. Dependency matrix (imports of `metku.X` from package row)

| from \ to | eurocodes | sections | materials | structures | framefem | raami | optimization | cost |
|---|---|---|---|---|---|---|---|---|
| eurocodes | ✔ | | ✔ | ✔ | | ✔ | | ✔ |
| sections | ✔ | ✔ | ✔ | | | | | |
| materials | ✔ | | | | ✔ | | | |
| structures | ✔ | ✔ | ✔ | ✔ | ✔ | | | ✔ |
| framefem | | | | | ✔ | | | |
| raami | ✔ | ✔ | | ✔ | ✔ | ✔ | ✔ | ✔ |
| optimization | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | |

## 4. Notable overlaps and coupling (refactoring hotspots)
1. **frame2d/truss2d** (resolved): deleted at G5; `raami` is the only framework.
2. **Layering violations / cycles**: `eurocodes → raami/structures`; `raami ↔ optimization`; `materials ↔ eurocodes/framefem`.
3. **Optimization mixes generic and domain code**: solvers/core could be a stand-alone library.
4. **Duplicate section models**: `sections/steel`, `profiles/steel`, `design/`.
5. **Duplicate class definitions** in `settings/` (`settings.py` vs `units.py`), `cost/` (`cost_calculation.py` vs `workshop.py`), `framefem` (`framefem.py` vs `loads/`, `sections/`).
6. **Wildcard imports** hide actual dependencies (see the allowlist in `tests/architecture/test_no_star_imports.py`).
7. **Misplaced non-library files**: tests and example scripts inside library packages; stale import paths (`metku.structopt`).
8. Test coverage: see the top-level `tests/` (raami, framefem, optimization core, foundation, architecture).
