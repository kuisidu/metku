"""Import smoke tests; each module is imported in a fresh interpreter.

Modules that currently fail on a cold import are xfail(strict=False) with the observed reason,
so that fixing the coupling turns them into XPASS.
"""
import os
import subprocess
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

CIRC_STEEL = "circular import: materials.steel_data <-> eurocodes.gen1.en1993 (cold import of steel_data first)"
CIRC_TIMBER = "circular import: structures.timber.timber_member <-> frame2d (cold import of timber_member first)"

OK = [
    "metku.materials", "metku.materials.steel", "metku.materials.timber_data",
    "metku.eurocodes", "metku.eurocodes.gen1.en1993", "metku.eurocodes.gen1.en1993.en1993_1_1",
    "metku.eurocodes.gen1.en1993.en1993_1_2", "metku.eurocodes.gen1.en1993.en1993_1_5",
    "metku.eurocodes.gen1.en1993.en1993_1_3.en1993_1_3",
    "metku.eurocodes.gen1.en1993.en1993_1_8.en1993_1_8",
    "metku.eurocodes.gen1.en1993.en1993_1_8.rhs_joints",
    "metku.eurocodes.gen1.en1993.en1993_1_8.component_method",
    "metku.eurocodes.gen1.en1991.en1991", "metku.eurocodes.gen1.en1991.en1991_1_4",
    "metku.eurocodes.gen1.en1994.en1994_1_1",
    "metku.eurocodes.gen1.en1995.en1995_1_1", "metku.eurocodes.gen1.en1995.en1995_1_2",
    "metku.cost", "metku.cost.cost_data", "metku.cost.workshop",
    "metku.sections", "metku.sections.steel.steel_section", "metku.sections.steel.ISection",
    "metku.sections.steel.RHS", "metku.sections.steel.CHS", "metku.sections.steel.wi",
    "metku.sections.timber.timber_section",
    "metku.structures", "metku.structures.steel.steel_member",
    "metku.settings", "metku.settings.settings", "metku.settings.units",
    "metku.cost.cost_calculation", "metku.eurocodes.gen1.en1995.fire_protection",
]

XFAIL = {
    "metku.materials.steel_data": CIRC_STEEL,
    "metku.eurocodes.gen1.en1992.en1992_1_1": CIRC_STEEL,
    "metku.structures.timber.timber_member": CIRC_TIMBER,
}

PARAMS = [pytest.param(m, id=m) for m in OK] + [
    pytest.param(m, id=m, marks=pytest.mark.xfail(reason=r, strict=False)) for m, r in XFAIL.items()
]


@pytest.mark.parametrize("module", PARAMS)
def test_cold_import(module):
    res = subprocess.run([sys.executable, "-c", f"import {module}"], cwd=ROOT,
                         capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-600:]
