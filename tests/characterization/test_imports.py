"""Import smoke tests; each module is imported in a fresh interpreter."""

import os
import subprocess
import sys

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

OK = [
    "metku.materials",
    "metku.materials.steel",
    "metku.materials.timber_data",
    "metku.eurocodes",
    "metku.eurocodes.gen1.en1993",
    "metku.eurocodes.gen1.en1993.en1993_1_1",
    "metku.eurocodes.gen1.en1993.en1993_1_2",
    "metku.eurocodes.gen1.en1993.en1993_1_5",
    "metku.eurocodes.gen1.en1993.en1993_1_3.en1993_1_3",
    "metku.eurocodes.gen1.en1993.en1993_1_8.en1993_1_8",
    "metku.eurocodes.gen1.en1993.en1993_1_8.rhs_joints",
    "metku.eurocodes.gen1.en1993.en1993_1_8.component_method",
    "metku.eurocodes.gen1.en1991.en1991",
    "metku.eurocodes.gen1.en1991.en1991_1_4",
    "metku.eurocodes.gen1.en1994.en1994_1_1",
    "metku.eurocodes.gen1.en1995.en1995_1_1",
    "metku.eurocodes.gen1.en1995.en1995_1_2",
    "metku.cost",
    "metku.cost.cost_data",
    "metku.cost.workshop",
    "metku.sections",
    "metku.sections.steel.steel_section",
    "metku.sections.steel.ISection",
    "metku.sections.steel.RHS",
    "metku.sections.steel.CHS",
    "metku.sections.steel.wi",
    "metku.sections.timber.timber_section",
    "metku.structures",
    "metku.structures.steel.steel_member",
    "metku.structures.timber.timber_member",
    "metku.settings",
    "metku.settings.settings",
    "metku.settings.units",
    "metku.cost.cost_calculation",
    "metku.eurocodes.gen1.en1995.fire_protection",
    "metku.materials.steel_data",
    "metku.eurocodes.gen1.en1992.en1992_1_1",
]

PARAMS = [pytest.param(m, id=m) for m in OK]


@pytest.mark.parametrize("module", PARAMS)
def test_cold_import(module):
    res = subprocess.run(
        [sys.executable, "-c", f"import {module}"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert res.returncode == 0, res.stderr[-600:]
