"""Packaging checks: the core install (numpy, scipy, pandas, matplotlib, pydantic, pint) must be
enough for raami, the FEM layer, member checks and the demo; optional packages belong to extras.

* ``test_features_work_without_optional_packages`` blocks every optional package and runs the
  core features (fast, offline, always on).
* ``test_all_third_party_imports_are_declared`` guards against undeclared dependencies.
* ``test_clean_venv_install_runs_the_demo`` builds a fresh venv, installs the package with
  ``pip install .`` (no extras) and runs the demo headless. It needs network access for the
  dependencies, so it only runs with ``METKU_CLEAN_INSTALL=1`` (CI job ``clean-install``).
"""

import ast
import os
import subprocess
import sys
import tomllib
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
DEMO = ROOT / "examples" / "demo_portal_frame.py"

# Optional packages: every one of them belongs to an extra in pyproject.toml.
OPTIONAL = ["deap", "ortools", "treelib", "colorama", "sympy", "openpyxl", "xlsxwriter",
            "pygame", "plotly", "pyautocad", "gurobipy", "openseespy"]  # fmt: skip

# Modules that raami / FEM / member checks / cost / curated solvers import: all must work
# in a core install.
CORE_MODULES = [
    "metku", "metku.units", "metku.models", "metku.materials", "metku.sections",
    "metku.eurocodes", "metku.structures", "metku.cost.workshop", "metku.framefem.interface",
    "metku.framefem.native", "metku.framefem.native3d",
    "metku.framefem.opensees", "metku.raami.raami", "metku.raami.frame_member",
    "metku.raami.frame_loads", "metku.raami.fem_bridge", "metku.raami.raami_simple_truss",
    "metku.raami.raami_plane_truss", "metku.raami.raami_portal_truss",
    "metku.raami.raami_vierendeel", "metku.raami.raami_truss_opt",
    "metku.structures.steel.end_plate_joint", "metku.structures.steel.column_base_joint",
    "metku.optimization.solvers", "metku.optimization.solvers.slsqp",
    "metku.optimization.solvers.trust_region",
]  # fmt: skip

# Bare (non-package) imports in legacy code that are broken independently of dependencies.
LEGACY_BARE_IMPORTS = {
    "ISection", "RHS", "cross_section", "eb_semi_rigid_beam", "ebbeam", "eurocode3", "fem",
        "framefem", "loadIDs", "materials", "optimization", "rod", "sections",
    "structures", "eurocodes", "mpl_toolkits",
}  # fmt: skip


def run(code: str, **kwargs):
    return subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True,
                          timeout=600, **kwargs)  # fmt: skip


def test_features_work_without_optional_packages():
    block = "".join(f"sys.modules[{name!r}] = None\n" for name in OPTIONAL)
    imports = "".join(f"import {m}\n" for m in CORE_MODULES)
    demo = (f"import runpy\nsys.argv = ['demo', '--no-plot']\n"
            f"runpy.run_path({str(DEMO)!r}, run_name='__main__')\n")  # fmt: skip
    proc = run("import sys\nimport matplotlib\nmatplotlib.use('Agg')\n" + block + imports + demo)
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert proc.stdout.count("OK") == 6 and "FAIL" not in proc.stdout


def test_optional_solver_without_its_package_names_the_extra():
    # PSO is a deap-backed solver; GA/SLP/MISLP/VNS were rewritten and need no optional package.
    code = ("import sys\nsys.modules['deap'] = None\n"
            "from metku.optimization.solvers import PSO\n")  # fmt: skip
    proc = run(code)
    assert proc.returncode != 0
    assert "metku[experimental]" in proc.stderr and "deap" in proc.stderr


def declared_packages() -> set[str]:
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    specs = list(data["project"]["dependencies"])
    for extra in data["project"]["optional-dependencies"].values():
        specs += extra
    names = set()
    for spec in specs:
        name = spec.split("[")[0]
        for sep in ">=<!~ ;":
            name = name.split(sep)[0]
        names.add(name.lower().replace("-", "_"))
    return names


def test_all_third_party_imports_are_declared():
    declared = declared_packages() | {"mpl_toolkits"}  # part of matplotlib
    stdlib = set(sys.stdlib_module_names)
    undeclared = {}
    for path in (ROOT / "metku").rglob("*.py"):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", SyntaxWarning)  # legacy invalid escapes
                tree = ast.parse(path.read_text(encoding="utf-8", errors="ignore"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                names = [node.module.split(".")[0]]
            else:
                continue
            for name in names:
                if name in stdlib or name == "metku" or name in LEGACY_BARE_IMPORTS:
                    continue
                if name.lower().replace("-", "_") not in declared:
                    undeclared.setdefault(name, set()).add(path.relative_to(ROOT).as_posix())
    assert not undeclared, {k: sorted(v)[:3] for k, v in undeclared.items()}


@pytest.mark.slow
@pytest.mark.skipif(os.environ.get("METKU_CLEAN_INSTALL") != "1",
                    reason="set METKU_CLEAN_INSTALL=1 (needs network): fresh venv + pip install .")  # fmt: skip
def test_clean_venv_install_runs_the_demo(tmp_path):
    venv = tmp_path / "venv"
    subprocess.run([sys.executable, "-m", "venv", str(venv)], check=True)
    python = venv / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    subprocess.run([str(python), "-m", "pip", "install", "--quiet", str(ROOT)], check=True,
                   timeout=1800)  # fmt: skip
    workdir = tmp_path / "elsewhere"  # not the repo root: the installed package must be used
    workdir.mkdir()
    env = {**os.environ, "MPLBACKEND": "Agg"}
    imports = "; ".join(f"import {m}" for m in CORE_MODULES if m != "metku.framefem.opensees")
    check = subprocess.run([str(python), "-c", imports], cwd=workdir, capture_output=True,
                           text=True, env=env)  # fmt: skip
    assert check.returncode == 0, check.stderr[-3000:]
    demo = subprocess.run([str(python), str(DEMO), "--no-plot"], cwd=workdir, capture_output=True,
                          text=True, env=env, timeout=600)  # fmt: skip
    assert demo.returncode == 0, demo.stderr[-3000:]
    assert demo.stdout.count("OK") == 6 and "FAIL" not in demo.stdout
