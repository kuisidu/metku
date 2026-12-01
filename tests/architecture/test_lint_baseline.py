"""The ruff/mypy legacy baseline in pyproject.toml must match reality (see scripts/lint_baseline.py).

New and refactored modules are not in the baseline, so they are checked strictly; the baseline may
only shrink. Fails when a module outside the baseline has errors and when a listed module or rule
is already clean (trim it with ``python scripts/lint_baseline.py --write``).
"""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def _load():
    spec = importlib.util.spec_from_file_location(
        "lint_baseline", ROOT / "scripts" / "lint_baseline.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def lb():
    pytest.importorskip("ruff", reason="dev tool (pip install -e .[dev])")
    pytest.importorskip("mypy", reason="dev tool (pip install -e .[dev])")
    return _load()


def test_never_baselined_rules_are_not_listed(lb):
    lint, _, _ = lb.baseline_from_pyproject()
    listed = {c for codes in lint.values() for c in codes}
    assert not [c for c in listed if c.startswith(lb.NEVER_BASELINED)]


def test_baseline_matches_reality(lb):
    problems = lb.drift()
    assert not problems, (
        "lint baseline out of sync (python scripts/lint_baseline.py --write):\n"
        + "\n".join(problems)
    )
