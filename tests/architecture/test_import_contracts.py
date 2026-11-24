"""Run the import-linter contracts from pyproject.toml and prove they can fail."""

from __future__ import annotations

import pytest
from _helpers import REPO_ROOT, importlinter_available, run_lint_imports

pytestmark = pytest.mark.skipif(
    not importlinter_available(), reason="import-linter not installed (pip install -e .[dev])"
)


def test_repo_contracts_pass():
    result = run_lint_imports(REPO_ROOT)
    assert result.returncode == 0, result.stdout + result.stderr


_CONTRACT = """\
[importlinter]
root_package = synth

[importlinter:contract:layers]
name = synthetic layers
type = layers
layers =
    synth.high
    synth.low
"""


def _make_synthetic_package(root, low_imports_high: bool):
    pkg = root / "synth"
    for sub in ("high", "low"):
        (pkg / sub).mkdir(parents=True)
        (pkg / sub / "__init__.py").write_text("")
    (pkg / "__init__.py").write_text("")
    (pkg / "high" / "mod.py").write_text("from synth.low import mod\n")
    (pkg / "low" / "mod.py").write_text(
        "from synth.high import mod\n" if low_imports_high else "X = 1\n"
    )
    (root / ".importlinter").write_text(_CONTRACT)


def test_clean_synthetic_package_passes(tmp_path):
    _make_synthetic_package(tmp_path, low_imports_high=False)
    result = run_lint_imports(tmp_path)
    assert result.returncode == 0, result.stdout + result.stderr


def test_injected_upward_import_fails(tmp_path):
    _make_synthetic_package(tmp_path, low_imports_high=True)
    result = run_lint_imports(tmp_path)
    assert result.returncode != 0
    assert "BROKEN" in result.stdout
