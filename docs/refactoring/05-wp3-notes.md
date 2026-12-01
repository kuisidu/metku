# WP-3 notes: units and models base layer (called "foundation" in older notes)

New modules only; no existing package was rewired.

## Public API

**`metku.units`** (pint lives only here; internals use SI-base floats: N, m, Pa, kg, rad)
- `ureg`, `Quantity`, `to_si(value, kind, input_unit=None)`, `from_si(value, kind, unit)`, `to_quantity(value, kind, unit)`, `UnitError`, `KINDS`.
- `to_si` accepts a pint Quantity, a string (`'250 kN'`, `'250kN'`, `'355 N/mm2'`) or a bare number (SI, or `input_unit`).
- `UnitSystem(name, {kind: unit})` with `parse`, `to_display`, `format`, `replace`; presets `SI`, `ENGINEERING` (mm, kN, kN*m, MPa, deg).
- Annotated Pydantic types: `Length, Area, Force, Moment, Stress, LineLoad, Pressure, Mass, Angle`. Stored as plain `float` (SI); JSON output is a unit string (`'250000.0 N'`), or in display units when `unit_system=` is given.

**`metku.models`**
- `MetkuModel`: frozen, `extra='forbid'`, `metadata: Metadata` (`metku_version`, `eurocode_edition` gen1/gen2, `national_annex` e.g. `FI`; defaults gen1 / FI).
- `from_dict/from_json(..., unit_system=None)`, `to_dict/to_json(..., unit_system=None)`, `with_changes(**kw)`, `json_schema()`, `write_schema(path)`.
- Construction errors raise `MetkuValidationError` with `.issues: tuple[ValidationIssue(location, message, suggestion, input_value)]` ("Did you mean 'width'?", allowed values, unit examples).

**`metku.progress`**: `ProgressEvent`, `ProgressCallback` Protocol, `ProgressReporter(task, total, callback, clock)`, `estimate_eta`, `format_duration`.

**`metku.log`**: `get_logger`, `enable_logging`, `disable_logging`; `NullHandler` on the `metku` logger, no `print`. (Named `log`, not `logging`, to avoid shadowing the stdlib.)

**`metku/_version.py`**: `__version__ = "1.0.0.dev0"` used for metadata (`metku/__init__.py` still says 0.1.0 and imports heavy subpackages).

## Dependencies needed (for WP-1)
`pint>=0.24` (tested 0.26.2) and `pydantic>=2` (tested 2.12.2) as core deps. `mypy` for dev.

## Open issues / decisions
1. Bare numbers in Pydantic fields mean SI unless a `unit_system` is given to `from_dict/from_json`. Direct `Model(...)` construction cannot take a unit system.
2. `model_validate(..., context=...)` is bypassed: `MetkuModel` has a custom `__init__` (for error style), so use `from_dict`.
3. Display-unit JSON round trip can differ by 1 ulp (division/multiplication by unit factors).
4. Single version source: `metku/__init__.py.__version__` should read from `_version.py` (WP-1/23).
5. No schema version/`kind` discriminator in JSON yet; add when raami JSON (WP-12) is designed. Version mismatch only logs a warning.
6. Unit shorthand `mm2`/`m3` is normalised by regex; other nonstandard spellings are left to pint.
7. Importing `metku.units` triggers `metku/__init__` (heavy imports); resolved by WP-2/4 layering.
