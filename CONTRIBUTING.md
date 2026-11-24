# Contributing to metku

## Setup

```bash
python -m venv .venv && . .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -e ".[dev]"            # add ",experimental" for legacy optimization code
```

Python >= 3.12 is required (CI runs 3.12-3.15).

## Tests and checks

```bash
python -m pytest tests -q
ruff check .
ruff format --check .
mypy
```

Write a characterization test before refactoring. Keep diffs small.

## Style

- Ruff handles lint and formatting (config in `pyproject.toml`).
- Type hints on new code; `mypy` is strict on the allowlisted modules in `pyproject.toml`.
- Use `logging`, never `print`. No `import *`.
- Eurocode symbols (`N_Ed`, `fy`, `gammaM0`) where they match the standard, PEP 8 otherwise.

## Module boundaries

Layers, lowest first: base -> materials -> sections -> eurocodes -> members/joints -> raami -> problems.
A module may import only from layers below it; `fem` and `optimization` are independent.
No import cycles. `raami` is the only framework; do not add to `frame2d`/`truss2d`.

## Review

Every PR needs co-author review. Changes to Eurocode or design-check code need review by a
person with structural engineering expertise. Log API changes in `CHANGELOG.md`.

## Standards and licensed material

Eurocode PDFs (e.g. from SFS) are licensed. Do not copy their text or tables into the repo, and
do not feed them to AI tools. Verify calculations using public worked examples, manufacturer
tables and your own checklist, and cite the source in the code or docs.

## Verification sign-off

Only a human marks a module as verified (via the `verified` marker/validation status after
checking against an independent source). Contributors and AI assistants must not mark their own
work as verified.

## Conduct

See [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).
