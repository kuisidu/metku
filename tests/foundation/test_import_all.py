"""Cold-import every module under metku/ in a fresh interpreter (WP-0 baseline).

Known-broken modules are listed in KNOWN_BROKEN with the observed reason and are
xfail(strict=True): fixing one makes the test fail until it is removed from the list.
"""
import os
import subprocess
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

KNOWN_BROKEN = {
    "metku.examples.beam": "FrameMember.plot() has no 'color' argument",
    "metku.examples.frame_optimization": "NameError: LoadIDs not defined",
    "metku.examples.trussed_frame": "Frame2D.__init__() has no 'beams' argument",
    "metku.frame2d.frame_example": "imports top-level 'fem'",
    "metku.frame2d.plane_truss": "imports top-level 'loadIDs'",
    "metku.frame2d.robot3D": "imports top-level 'frame2d'",
    "metku.frame2d.test_frame2d": "imports top-level 'frame2d'",
    "metku.framefem.loads": "imports top-level 'eb_semi_rigid_beam' (duplicate framefem/loads package)",
    "metku.framefem.loads.lineload": "imports top-level 'eb_semi_rigid_beam'",
    "metku.framefem.loads.pointload": "imports top-level 'eb_semi_rigid_beam'",
    "metku.framefem.sections": "imports top-level 'eb_semi_rigid_beam' (duplicate framefem/sections package)",
    "metku.framefem.sections.beamsection": "imports top-level 'eb_semi_rigid_beam'",
    "metku.optimization_problems.benchmarks.24m_truss": "module name starts with a digit (not importable)",
    "metku.optimization_problems.problems.column_calculations": "SteelColumn has no 'steel_member' (runs script code at import)",
    "metku.optimization_problems.problems.column_calculations_KM": "SteelColumn has no 'steel_member' (runs script code at import)",
    "metku.optimization_problems.problems.ibeam_test": "stale import metku.structopt",
    "metku.optimization_problems.problems.truss": "NameError: LoadIDs not defined",
    "metku.optimization_problems.results.renderer": "requires pygame (not a dependency)",
    "metku.structures.steel.beam": "imports top-level 'eurocode3' (syntax error fixed in WP-2)",
    "metku.sections.steel.sec2latex": "imports top-level 'sections'",
    "metku.sections.steel.test_ISection": "imports top-level 'ISection'",
    "metku.sections.steel.test_rhs": "imports top-level 'RHS'",
}


def _modules():
    out = []
    for d, _, files in os.walk(os.path.join(ROOT, "metku")):
        if "__pycache__" in d:
            continue
        for f in files:
            if f.endswith(".py"):
                rel = os.path.relpath(os.path.join(d, f[:-3]), ROOT)
                m = rel.replace(os.sep, ".")
                out.append(m[: -len(".__init__")] if m.endswith(".__init__") else m)
    return sorted(out)


PARAMS = [
    pytest.param(m, id=m, marks=pytest.mark.xfail(reason=KNOWN_BROKEN[m], strict=True))
    if m in KNOWN_BROKEN else pytest.param(m, id=m)
    for m in _modules()
]


@pytest.mark.parametrize("module", PARAMS)
def test_cold_import_all(module):
    env = dict(os.environ, MPLBACKEND="Agg")
    res = subprocess.run([sys.executable, "-c", f"import {module}"], cwd=ROOT, env=env,
                         capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-600:]
