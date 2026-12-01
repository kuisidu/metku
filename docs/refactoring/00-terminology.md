# Terminology note

Older refactoring notes (for example the WP-3 title in `03-plan.md`) say **foundation** for two different things. That word is misleading in a structural-engineering project (it can be read as footings, slabs or piles), so it was dropped:

| Old wording | Now | Meaning |
|---|---|---|
| `tests/foundation/` | `tests/characterization/` | Characterization, reference and import tests that pin the behaviour of materials, sections, eurocodes, members and cost. |
| `tests/foundation_layer/` | `tests/base_layer/` | Tests of the base layer (units, models, logging, progress). |
| "foundation layer", import-linter contract "Foundation imports no domain code" | "base layer", contract "Base layer imports no domain code" | `metku.units`, `metku.models`, `metku.progress`, `metku.log`, `metku.settings`, `metku.helpers`, `metku.common`. The spec calls it `base`. |
| "foundation packages" (circular imports) | "core domain packages" | `materials`, `sections`, `eurocodes`. |

Historical plan documents keep their original titles; read "foundation" there as one of the rows above. A real foundation (footing, base plate on concrete) is only meant in the column-base joint code.
