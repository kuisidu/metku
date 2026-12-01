# WP-9 note: sections -> eurocodes decoupling

**Goal:** `metku.sections` imports nothing from `metku.eurocodes`; all 29 import-linter ignores for it are removed.

**Design (dependency inversion)**
- `metku.common.edition.EurocodeGen`: neutral home of the edition enum (re-exported by `metku.eurocodes.common.edition`). `metku.common` joins the base-layer contract.
- `metku.sections.design_codes`: Protocols (`SteelSectionCode`, `TimberFireCode`, `FireProtectionLike`) plus `get_design_code(kind)` / `set_design_code(kind, provider)`. Default providers are the gen1 modules, resolved lazily by name, so numeric results are unchanged. Another code (e.g. gen2) can be registered without touching sections.
- `metku.eurocodes.gen1.en1993.section_code`: steel provider (EN 1993-1-1/-1-5 rules, `E`, `density`, `gammaM0`); unknown attributes forward to `en1993_1_1`.
- `SteelSection.code` is now a property: explicit `design_code=` wins, otherwise the registered provider.
- Timber: gypsum-F `isinstance` checks became the `tf_from_charring` attribute on fire-protection classes; the wildcard import is gone.

**Breaking changes (v1.0):** `SteelSection(design_code=...)` default is `None` (registry) instead of the `en1993_1_1` module; `__main__` demo blocks removed from `composite_beam.py` and `composite_column.py`; `from metku.sections.timber.timber_section import *` no longer re-exports fire-protection classes.

**Tests:** `tests/characterization/test_sections_design_code_injection.py` pins numerics, checks provider swapping, and checks that importing sections loads no `metku.eurocodes` module.
