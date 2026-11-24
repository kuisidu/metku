# Stored Robot reference results (human-generated)

This folder holds reference results for validating both solvers (`NativeSolver`,
`OpenSeesSolver`) against **Autodesk Robot Structural Analysis**. Commercial tools cannot
run in CI, so a human runs the model in Robot once and stores the numbers here.

**No Robot numbers have been added yet. Do not invent or approximate them.** Only a human
who ran Robot may create `robot_*.json` files (project rule: only humans mark a module
verified).

## How to add a reference

1. Build the same structure as a `FEMModel` (SI units: m, N, Pa, N*m, rad; see
   `metku/framefem/interface.py` for axes and sign conventions). Keep Robot's node, bar
   and load-case numbers as ids so that results can be compared one to one.
2. Run the analysis in Robot (linear, second-order/P-Delta, or buckling) and read the
   displacements, support reactions and bar end forces (and critical load factors).
3. Convert units to SI and signs to the metku convention (see below). Write what you did
   in `source.notes` (analysis settings such as P-Delta options, mesh, sign flips).
4. Save as `robot_<short_name>.json` in this folder; set `verified_by` to your name.
   `robot_template.json.example` shows the layout (all values are placeholders, `null`
   or empty; the `.example` suffix keeps it from being picked up).
5. Run `python -m pytest tests/fem_and_optcore/test_robot_references.py`. Every
   `robot_*.json` is validated against the format and solved by the native solver (and by
   OpenSees when `openseespy` is installed); results must agree within `tolerance`.

## Format (`robot_reference.py`, JSON Schema in `reference_format.schema.json`)

| key | meaning |
| --- | --- |
| `name`, `description` | what the case checks |
| `source` | `tool`, `version`, `model_file`, `exported_on`, `notes` |
| `verified_by` | human who compared the stored numbers with Robot (required) |
| `analysis` | `linear`, `second_order` or `buckling` |
| `model` | the `FEMModel` (nodes, materials, sections, elements, supports, load cases, combinations) |
| `load_id` | load case or combination to compare |
| `tolerance` | `rel` (relative to the largest magnitude of each result category) plus absolute floors |
| `expected` | `displacements` / `reactions` / `member_forces` keyed by node/element id, or `critical_factors` (ascending) for `buckling` |

Sign conventions (metku): reactions oppose the loads; member forces `N` tension positive,
`V` positive upward on the start face, `M` positive sagging (2D); in 3D the generic rule in
the interface docstring applies. Robot's local axes/sign choices differ in places: convert
them when storing and note it in `source.notes`.

Second-order and buckling results depend on the analysis theory: the native solver uses
the consistent geometric stiffness, OpenSees the chord (P-Delta) transformation; with a
fine mesh both approach the exact beam-column solution.
