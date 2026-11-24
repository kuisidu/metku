"""``metku.eurocodes`` has no default edition: generation must always be explicit."""

from __future__ import annotations

import ast
import importlib
import inspect

import pytest
from _helpers import REPO_ROOT


def test_eurocodes_init_reexports_nothing():
    tree = ast.parse((REPO_ROOT / "metku/eurocodes/__init__.py").read_text(encoding="utf-8"))
    imports = [n for n in ast.walk(tree) if isinstance(n, (ast.Import, ast.ImportFrom))]
    assert not imports, "metku/eurocodes/__init__.py must not import or re-export any edition"
    assigned = {
        t.id
        for n in tree.body
        if isinstance(n, ast.Assign)
        for t in n.targets
        if isinstance(t, ast.Name)
    }
    assert not assigned, f"no module-level names (e.g. DEFAULT_EDITION) allowed: {assigned}"


@pytest.mark.parametrize("name", ["en1990", "en1991", "en1992", "en1993", "en1995"])
def test_unqualified_part_import_fails(name):
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module(f"metku.eurocodes.{name}")


def test_get_code_requires_edition():
    from metku.eurocodes.common import get_code

    param = inspect.signature(get_code).parameters["edition"]
    assert param.default is inspect.Parameter.empty
