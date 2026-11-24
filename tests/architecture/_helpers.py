"""Shared helpers for architecture tests."""

from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

# Works without the console script being on PATH.
_RUNNER = (
    "import sys; sys.argv = ['lint-imports'] + sys.argv[1:]; "
    "from importlinter.cli import lint_imports_command; lint_imports_command()"
)


def importlinter_available() -> bool:
    return importlib.util.find_spec("importlinter") is not None


def run_lint_imports(cwd: Path, *args: str) -> subprocess.CompletedProcess[str]:
    """Run import-linter in ``cwd`` with ``cwd`` first on the import path."""
    env = dict(os.environ, PYTHONPATH=str(cwd), PYTHONIOENCODING="utf-8")
    return subprocess.run(
        [sys.executable, "-c", _RUNNER, *args],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=600,
    )
