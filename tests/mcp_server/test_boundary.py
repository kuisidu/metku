"""Boundary of the optional extra ``metku[mcp]``: the core never imports the server or the SDK,
works without the SDK, and the server tells the user which extra to install."""

import ast
import subprocess
import sys
import tomllib
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / "metku"


def run(code: str):
    return subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True,
                          timeout=600)


def test_core_never_imports_the_server_or_the_sdk():
    offenders = {}
    for path in PKG.rglob("*.py"):
        rel = path.relative_to(ROOT).as_posix()
        if rel.startswith("metku/mcp_server/"):
            continue
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", SyntaxWarning)  # legacy invalid escapes
                tree = ast.parse(path.read_text(encoding="utf-8", errors="ignore"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                names = [node.module]
            else:
                continue
            for name in names:
                if name.split(".")[0] == "mcp" or name.startswith("metku.mcp_server"):
                    offenders.setdefault(rel, []).append(name)
    assert not offenders, offenders


def test_importing_the_core_does_not_load_the_sdk():
    code = ("import sys, metku.eurocodes.gen1.en1993, metku.materials, metku.sections, "
            "metku.structures, metku.framefem, metku.raami.raami, metku.optimization.solvers, "
            "metku.mcp_server\nassert 'mcp' not in sys.modules, 'SDK imported by the core'\n")
    proc = run(code)
    assert proc.returncode == 0, proc.stderr[-2000:]


def test_core_works_and_server_names_the_extra_without_the_sdk():
    code = (
        "import sys\nsys.modules['mcp'] = None\n"
        "import metku.eurocodes.gen1.en1993, metku.materials, metku.sections, metku.structures\n"
        "from metku.sections.steel.ISection import IPE\n"
        "assert IPE(300).A > 5000\n"
        "from metku.mcp_server import main\n"
        "sys.exit(main([]))\n")
    proc = run(code)
    assert proc.returncode == 2
    assert 'pip install "metku[mcp]"' in proc.stderr
    assert "Traceback" not in proc.stderr


def test_pyproject_declares_the_extra_and_the_script():
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert any(s.startswith("mcp") for s in data["project"]["optional-dependencies"]["mcp"])
    assert data["project"]["scripts"]["metku-mcp"] == "metku.mcp_server:main"
    assert not any(s.lower().startswith("mcp") for s in data["project"]["dependencies"])
    contracts = data["tool"]["importlinter"]["contracts"]
    assert any("MCP" in c["name"] and "mcp" in c["forbidden_modules"] for c in contracts)
