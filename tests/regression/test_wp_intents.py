"""Fast per-work-package intent checks (``pytest -m wp_regression``).

Each test re-asserts the *original intent* of one work package of
``docs/refactoring/03-plan.md`` against the current code, so that a later WP cannot silently
break an earlier one. The full per-WP procedure (including slow tests and human-only checks)
is in ``docs/refactoring/17-wp-verification-matrix.md``.

Rules for this file:

* One ``test_wpNN_*`` function (or more) per WP, cheap; heavy proofs stay in the owning test
  folder and are only referenced from the matrix.
* WPs that are not built yet appear in ``NOT_STARTED``. The check fails once the module shows
  up, as a reminder to write that WP's intent check and update the matrix.
* Standards numerics are NOT checked here: a green run never means "verified" (WP-20, human).
"""

import ast
import importlib
import importlib.util
import math
import re
import subprocess
import sys
import tomllib
import warnings
from pathlib import Path

import pytest

pytestmark = pytest.mark.wp_regression

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / "metku"
PYPROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))

# WP -> module that will exist when the WP is built.
NOT_STARTED = {
    "WP-5 reports (Markdown/HTML/LaTeX/PDF)": "metku.reports",
    "WP-6 fem package (framefem -> fem)": "metku.fem",
    "WP-10a members package (structures -> members)": "metku.members",
    "WP-10b connection toolbox": "metku.joints",
    "WP-11 EN 1990 combinations": "metku.eurocodes.gen1.en1990",
    "WP-15 problems package (optimization_problems -> problems)": "metku.problems",
    "WP-17 plotting package": "metku.plotting",
    "WP-19 fatigue EN 1993-1-9": "metku.eurocodes.gen1.en1993.en1993_1_9",
}


def fresh(code: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True,
                          text=True, timeout=300)  # fmt: skip


def exists(module: str) -> bool:
    try:
        return importlib.util.find_spec(module) is not None
    except ModuleNotFoundError:
        return False


# ------------------------------------------------------------------ meta / WP-0 / WP-1
def test_repo_code_is_what_is_imported():
    """A stale installed copy of metku must not shadow the checkout (breaks every audit)."""
    import metku

    assert Path(metku.__file__).resolve().is_relative_to(ROOT), metku.__file__


def test_matrix_lists_every_work_package():
    text = (ROOT / "docs" / "refactoring" / "17-wp-verification-matrix.md").read_text(
        encoding="utf-8")  # fmt: skip
    plan = (ROOT / "docs" / "refactoring" / "03-plan.md").read_text(encoding="utf-8")
    plan_ids = set(re.findall(r"^\| (WP-\d+[a-d]?) \|", plan, flags=re.M))
    matrix_ids = set(re.findall(r"^\| (WP-\d+[a-d]?) \|", text, flags=re.M))
    assert plan_ids, "plan table not found"
    assert plan_ids <= matrix_ids, f"matrix lacks rows for {sorted(plan_ids - matrix_ids)}"


def test_wp00_baseline_test_folders_exist():
    for folder in ("characterization", "fem_and_optcore", "base_layer", "architecture"):
        assert list((ROOT / "tests" / folder).glob("test_*.py")), folder


def test_wp01_packaging_intent():
    project = PYPROJECT["project"]
    assert project["requires-python"] == ">=3.12"
    assert project["license"] == "MIT"
    core = {re.split(r"[<>=!~ \[]", d)[0].lower() for d in project["dependencies"]}
    assert core == {"numpy", "scipy", "pandas", "matplotlib", "pydantic", "pint"}
    assert {"experimental", "opensees", "dev", "mcp", "docs"} <= set(
        project["optional-dependencies"])  # fmt: skip
    ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    for token in ("ubuntu-latest", "windows-latest", "macos-latest", '"3.12"', "lint-imports",
                  "ruff check", "pytest"):  # fmt: skip
        assert token in ci, token
    for name in ("CONTRIBUTING.md", "CODE_OF_CONDUCT.md", ".github/PULL_REQUEST_TEMPLATE.md"):
        assert (ROOT / name).is_file(), name


# ------------------------------------------------------------------------------- WP-2
def test_wp02_contracts_present_and_ignore_lists_only_shrink():
    contracts = PYPROJECT["tool"]["importlinter"]["contracts"]
    assert len(contracts) >= 12
    ignored = sum(len(c.get("ignore_imports", [])) for c in contracts)
    # Known violations on 2026-12-01: 2 (layering) + 1 (cost) + 6 (raami). May only shrink.
    assert ignored <= 9, f"ignore_imports grew to {ignored}"


def test_wp02_contracts_are_enforced_by_a_test():
    assert (ROOT / "tests" / "architecture" / "test_import_contracts.py").is_file()
    assert (ROOT / "tests" / "architecture" / "test_no_star_imports.py").is_file()


# ------------------------------------------------------------------------------- WP-3
def test_wp03_base_layer_roundtrip_and_isolation():
    code = (
        "import sys\n"
        "from metku.models.base import MetkuModel\n"
        "import metku.units\n"
        "class M(MetkuModel):\n    x: float = 1.0\n"
        "m = M(x=2.5)\n"
        "assert M.model_validate_json(m.model_dump_json()) == m\n"
        "bad = [k for k in ('metku.materials', 'metku.sections', 'metku.eurocodes',\n"
        "       'metku.structures', 'metku.framefem', 'metku.raami', 'metku.optimization')\n"
        "       if k in sys.modules]\n"
        "assert not bad, bad\n"
    )
    proc = fresh(code)
    assert proc.returncode == 0, proc.stderr[-2000:]


def test_wp03_strict_models_reject_unknown_fields():
    from metku.models.base import MetkuModel
    from metku.models.issues import MetkuValidationError

    class M(MetkuModel):
        x: float = 1.0

    with pytest.raises(MetkuValidationError):
        M(x=1.0, unknown=3)


# ------------------------------------------------------------------------------- WP-4
def test_wp04_eurocodes_layout_and_annex():
    base = PKG / "eurocodes"
    for part in ("common", "gen1", "gen2"):
        assert (base / part).is_dir(), part
    for en in ("en1991", "en1992", "en1993", "en1994", "en1995"):
        assert (base / "gen1" / en).is_dir(), en
    from metku.eurocodes.gen1.national_annex import FI, get_national_annex

    assert get_national_annex("FI") == FI
    for old in ("metku.eurocodes.en1993", "metku.eurocodes.en1995"):
        assert not exists(old), old


def test_wp04_edition_is_explicit_in_checks():
    assert (ROOT / "tests" / "architecture" / "test_eurocodes_no_default_edition.py").is_file()


# ------------------------------------------------------------------------------- WP-5
def test_wp05_calculation_record_roundtrip_and_status():
    from metku.common.records import CalculationRecord
    from metku.eurocodes.gen1.en1993 import en1993_1_1 as ec3

    rec = ec3.tension_resistance_record(A=1000.0, fy=355.0, NEd=100e3)
    assert rec.validation_status == "unverified"
    assert float(rec) > 0
    assert CalculationRecord.from_json(rec.to_json()).to_dict() == rec.to_dict()
    assert rec.clause and rec.formula


# ------------------------------------------------------------------------------- WP-6/7
def _column(P=10e3, L=4.0, E=210e9, I=2e-5, ne=4, horizontal=False):
    from metku.framefem.interface import (Dof, Element, ElementKind, FEMModel, LoadCase,
                                          Material, NodalLoad, Node, Section, Support)  # fmt: skip

    def node(k):
        s = L * k / ne
        return Node(id=k, x=s, y=0.0) if horizontal else Node(id=k, x=0.0, y=s)

    return FEMModel(
        nodes=tuple(node(k) for k in range(ne + 1)),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=1e-2, inertia=I),),
        elements=tuple(Element(id=k, kind=ElementKind.BEAM, node_i=k, node_j=k + 1, section=1,
                               material=1) for k in range(ne)),
        supports=(Support(node=0, fixed=(Dof.UX, Dof.UY, Dof.RZ)),),
        load_cases=(LoadCase(id=1, nodal_loads=(NodalLoad(node=ne, fy=-P),)),),
    )  # fmt: skip


def test_wp06_fem_protocol_and_native_solver():
    from metku.framefem.interface import FEMSolver
    from metku.framefem.native import NativeSolver

    solver = NativeSolver()
    assert isinstance(solver, FEMSolver)
    res = solver.solve_linear(_column(horizontal=True, ne=1))[1]
    assert res.displacements[1].uy == pytest.approx(-10e3 * 4.0**3 / (3 * 210e9 * 2e-5), rel=1e-9)


def test_wp06_fake_solver_satisfies_protocol():
    from metku.framefem.interface import FEMSolver

    class Fake:
        def solve_linear(self, model, load_ids=None): ...
        def solve_second_order(self, model, load_ids=None, options=None): ...
        def buckling(self, model, load_id, n_modes=4): ...

    assert isinstance(Fake(), FEMSolver)


def test_wp07_euler_buckling_of_cantilever_column():
    from metku.framefem.native import NativeSolver

    E, I, L, P = 210e9, 2e-5, 4.0, 10e3
    factor = NativeSolver().buckling(_column(P, L, E, I), 1, n_modes=1).critical_factors[0]
    assert factor * P == pytest.approx(math.pi**2 * E * I / (2 * L) ** 2, rel=5e-3)


# ------------------------------------------------------------------------------- WP-8
def test_wp08_opensees_backend_is_optional_and_conforming():
    from metku.framefem.opensees import OpenSeesSolver

    for name in ("solve_linear", "solve_second_order", "buckling"):
        assert callable(getattr(OpenSeesSolver, name))
    schema = ROOT / "tests" / "fem_and_optcore" / "references" / "reference_format.schema.json"
    assert schema.is_file()


# ------------------------------------------------------------------------------- WP-9
def test_wp09_materials_and_sections():
    from metku.materials.steel import GRADES, StainlessSteel, SteelMaterial
    from metku.sections.steel.ISection import IPE

    assert {"S235", "S355", "S460"} <= {str(g) for g in GRADES}
    assert SteelMaterial(fy=355, fu=510).E == 210e3
    assert StainlessSteel is not None
    assert IPE(300).A == pytest.approx(5381, rel=0.01)  # catalogue value [mm2]


# ------------------------------------------------------------------------------- WP-10
@pytest.mark.parametrize("module", [
    "metku.structures.steel.steel_member",
    "metku.structures.steel.end_plate_joint",
    "metku.structures.steel.fin_plate_joint",
    "metku.structures.steel.column_base_joint",
    "metku.eurocodes.gen1.en1993.en1993_1_8.rhs_joints",
])  # fmt: skip
def test_wp10_member_and_joint_modules_import(module):
    importlib.import_module(module)


def test_wp10d_3d_truss_joint_design_is_out_of_scope():
    assert not exists("metku.joints.space_truss")


# ------------------------------------------------------------------------------- WP-11
def test_wp11_loads_exist():
    importlib.import_module("metku.eurocodes.gen1.en1991.en1991_1_4")
    from metku.eurocodes.gen1.en1991 import en1991

    assert hasattr(en1991, "SnowLoad")


# ------------------------------------------------------------------------------- WP-12/13
def test_wp12_raami_solves_against_beam_formula():
    sys.path.insert(0, str(ROOT / "tests" / "raami"))
    try:
        from raami_helpers import E_STEEL, IPE, simply_supported_beam, solve
    finally:
        sys.path.remove(str(ROOT / "tests" / "raami"))
    L, q = 6000.0, -10.0
    frame, member = simply_supported_beam(L=L, q=q, nel=6)
    solve(frame)
    expected = 5 * q * L**4 / (384 * E_STEEL * IPE(300).Iy)
    assert member.fem_nodes[3].u[0][1] == pytest.approx(expected, rel=1e-9)


def test_wp13_truss_families_import():
    from metku.raami import raami_plane_truss, raami_portal_truss, raami_vierendeel

    assert raami_plane_truss.PlaneTruss and raami_portal_truss.PortalTruss
    assert raami_vierendeel.VierendeelTruss


# ------------------------------------------------------------------------------- WP-14
def test_wp14_frame2d_and_truss2d_are_gone():
    for name in ("frame2d", "truss2d"):
        assert not exists(f"metku.{name}"), name
        assert not (PKG / name).exists()
    offenders = []
    for path in [*PKG.rglob("*.py"), *(ROOT / "tests").rglob("*.py")]:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            if any(re.match(r"metku\.(frame2d|truss2d)\b", n) for n in names):
                offenders.append(str(path.relative_to(ROOT)))
    assert not offenders, offenders


# ------------------------------------------------------------------------------- WP-15
def test_wp15_optimization_core_is_generic():
    code = (
        "import sys\nimport metku.optimization\nimport metku.optimization.solvers\n"
        "bad = [m for m in sys.modules if m.startswith(('metku.materials', 'metku.sections',\n"
        "       'metku.eurocodes', 'metku.structures', 'metku.framefem', 'metku.raami',\n"
        "       'metku.optimization_problems', 'metku.cost'))]\n"
        "assert not bad, bad[:5]\n"
    )
    proc = fresh(code)
    assert proc.returncode == 0, proc.stderr[-2000:]


def test_wp15_curated_solvers_need_no_optional_packages():
    code = (
        "import sys\nfor n in ('deap','ortools','treelib','gurobipy'):\n    sys.modules[n] = None\n"
        "from metku.optimization.solvers import get_solver\n"
        "for n in ('slp', 'mislp', 'ga', 'vns'):\n    assert get_solver(n) is not None\n"
    )
    proc = fresh(code)
    assert proc.returncode == 0, proc.stderr[-2000:]


# ------------------------------------------------------------------------------- WP-16
def test_wp16_cost_imports_in_core_install():
    importlib.import_module("metku.cost.workshop")


# ------------------------------------------------------------------------------- WP-17
def test_wp17_section_drawing_and_viewer():
    import matplotlib

    matplotlib.use("Agg")
    from metku.sections.steel.ISection import IPE
    from metku.visualization import ResultViewer

    assert IPE(200).draw() is not None
    assert ResultViewer is not None


# ------------------------------------------------------------------------------- WP-19..24
def test_wp19_fire_modules_exist():
    importlib.import_module("metku.eurocodes.gen1.en1993.en1993_1_2")
    importlib.import_module("metku.eurocodes.gen1.en1995.en1995_1_2")


def test_wp20_validation_workflow_basics():
    assert (ROOT / "docs" / "concepts" / "verification.md").is_file()
    markers = " ".join(PYPROJECT["tool"]["pytest"]["ini_options"]["markers"])
    assert "verified" in markers and "wp_regression" in markers


def test_wp21_docs_site_skeleton():
    assert (ROOT / "mkdocs.yml").is_file()
    for page in ("index.md", "disclaimer.md", "migration.md"):
        assert (ROOT / "docs" / page).is_file(), page


def test_wp22_no_star_imports_guard_exists():
    assert (ROOT / "tests" / "architecture" / "test_no_star_imports.py").is_file()


def test_wp23_release_metadata():
    assert (ROOT / "CHANGELOG.md").read_text(encoding="utf-8").count("## [Unreleased]") == 1
    assert PYPROJECT["project"]["version"].startswith("1.0.0")


def test_wp24_gen2_skeleton_and_policy():
    assert (PKG / "eurocodes" / "gen2" / "national_annex.py").is_file()
    assert "gen2" in (ROOT / "docs" / "concepts" / "verification.md").read_text(encoding="utf-8")


# ----------------------------------------------------------------------- cross-cutting
@pytest.mark.parametrize("label,module", NOT_STARTED.items())
def test_not_started_wps_are_still_not_started(label, module):
    if exists(module):
        pytest.fail(
            f"{label}: {module} now exists. Add its intent check here, remove it from "
            "NOT_STARTED and update docs/refactoring/17-wp-verification-matrix.md."
        )
    pytest.skip(f"{label}: not started")
