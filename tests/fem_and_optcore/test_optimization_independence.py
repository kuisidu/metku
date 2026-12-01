"""The generic optimization core must not depend on any domain package."""

import ast
import importlib.util
import pkgutil
import subprocess
import sys
from pathlib import Path

import pytest

import metku.optimization as opt_pkg

DOMAIN = (
    "frame2d",
    "truss2d",
    "raami",
    "structures",
    "sections",
    "eurocodes",
    "framefem",
    "materials",
    "members",
    "joints",
    "cost",
    "optimization_problems",
)
OPTIONAL_DEPS = ("gurobipy", "deap", "ortools", "treelib", "colorama", "sympy")
ROOT = Path(opt_pkg.__file__).parent

MODULES = sorted(m.name for m in pkgutil.walk_packages(opt_pkg.__path__, "metku.optimization."))

CHECK = """
import importlib, sys
try:
    importlib.import_module({name!r})
except ModuleNotFoundError as exc:
    if (exc.name or '').split('.')[0] in {optional!r}:
        print('MISSING:' + exc.name)
        sys.exit(0)
    raise
bad = sorted(m for m in sys.modules
             if any(m == 'metku.' + d or m.startswith('metku.' + d + '.') for d in {domain!r}))
print('DOMAIN:' + ','.join(bad))
"""


@pytest.mark.parametrize("name", MODULES)
def test_cold_import_pulls_in_no_domain_package(name):
    code = CHECK.format(name=name, optional=OPTIONAL_DEPS, domain=DOMAIN)
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr[-2000:]
    last = out.stdout.strip().splitlines()[-1]
    if last.startswith("MISSING:"):
        dep = last.split(":", 1)[1].split(".")[0]
        assert importlib.util.find_spec(dep) is None  # only skip for a truly absent dependency
        pytest.skip(f"optional dependency {dep} not installed")
    assert last == "DOMAIN:", last


def _imported_modules(tree):
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            yield node.module


@pytest.mark.parametrize("path", sorted(ROOT.rglob("*.py")), ids=lambda p: str(p.relative_to(ROOT)))
def test_source_has_no_domain_or_wildcard_imports(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            assert all(a.name != "*" for a in node.names), f"wildcard import at line {node.lineno}"
    for mod in _imported_modules(tree):
        parts = mod.split(".")
        if parts[0] == "metku" and len(parts) > 1:
            assert parts[1] not in DOMAIN, f"{mod} imported in {path.name}"
        assert parts[0] not in DOMAIN, f"top-level legacy import {mod} in {path.name}"
