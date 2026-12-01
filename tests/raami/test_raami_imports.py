"""Import smoke test for metku.raami and a record of imports that reach outside raami.

The dependency record is pinned at package level (metku.<package>) per module, so that a
refactoring that moves or removes a dependency is visible. Module-level detail (e.g. the
eurocodes.gen1 paths) is recorded in the test as well but only the top-level packages are
asserted to avoid breaking when other sessions move code inside a package.
"""

import ast
import os
import subprocess
import sys

import pytest

import raami_helpers  # noqa: F401

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RAAMI_DIR = os.path.join(ROOT, "metku", "raami")

MODULES = [
    "raami",
    "frame_member",
    "frame_loads",
    "frame_supports",
    "frame_node",
    "raami_functions",
    "exports",
    "raami_enums",
    "raami_plane_truss",
    "raami_simple_truss",
    "raami_portal_truss",
    "raami_vierendeel",
    "raami_truss_opt",
    "fem_bridge",
    "frame_builders",
]

# Packages outside raami that raami modules import (per module), as of this characterization.
# The FEM is reached only through fem_bridge (framefem.interface / framefem.native).
EXTERNAL_PACKAGES = {
    "fem_bridge.py": {"framefem"},
    "frame_member.py": {"eurocodes", "materials", "sections", "structures"},
    "raami.py": {"sections"},
    "raami_enums.py": {"helpers"},
    "raami_plane_truss.py": {"cost", "eurocodes", "sections"},
    "raami_portal_truss.py": {"sections"},
    "raami_simple_truss.py": {"sections"},
    "raami_truss_opt.py": {"eurocodes", "optimization"},
    "frame_builders.py": {"sections"},
    "raami_vierendeel.py": {"cost", "eurocodes", "sections"},
}


def external_imports():
    result = {}
    for fn in sorted(os.listdir(RAAMI_DIR)):
        if not fn.endswith(".py"):
            continue
        with open(os.path.join(RAAMI_DIR, fn), encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        mods = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                mods.add(node.module)
            elif isinstance(node, ast.Import):
                mods.update(a.name for a in node.names)
        ext = {m for m in mods if m.startswith("metku.") and not m.startswith("metku.raami")}
        if ext:
            result[fn] = ext
    return result


@pytest.mark.parametrize("module", MODULES)
def test_module_imports_in_fresh_interpreter(module):
    """Every raami module must import on its own (no bootstrap import order needed)."""
    proc = subprocess.run(
        [sys.executable, "-c", f"import metku.raami.{module}"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, proc.stderr[-2000:]


def test_package_init_imports_nothing():
    code = (
        "import sys, metku.raami; "
        "sys.exit(1 if any(m.startswith('metku.raami.') for m in sys.modules) else 0)"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=300
    )
    assert proc.returncode == 0, proc.stderr[-2000:]


def test_all_raami_modules_are_covered():
    on_disk = {
        fn[:-3] for fn in os.listdir(RAAMI_DIR) if fn.endswith(".py") and fn != "__init__.py"
    }
    assert on_disk == set(MODULES)


def test_external_package_dependencies_are_pinned():
    found = {fn: {m.split(".")[1] for m in mods} for fn, mods in external_imports().items()}
    assert found == EXTERNAL_PACKAGES


def test_external_package_union():
    union = set().union(*EXTERNAL_PACKAGES.values())
    assert union == {
        "cost",
        "eurocodes",
        "framefem",
        "helpers",
        "materials",
        "optimization",
        "sections",
        "structures",
    }
    # no raami module imports 'frame2d' / 'truss2d' (the deleted legacy packages)
    assert not any(
        m.startswith(("metku.frame2d", "metku.truss2d"))
        for mods in external_imports().values()
        for m in mods
    )


def test_imported_external_modules_exist():
    """Every recorded external import resolves (catches half-moved eurocodes paths etc.)."""
    import importlib

    for fn, mods in external_imports().items():
        for m in mods:
            try:
                importlib.import_module(m)
            except ImportError as exc:  # pragma: no cover - reported, not edited
                pytest.fail(f"{fn}: cannot import {m}: {exc}")
