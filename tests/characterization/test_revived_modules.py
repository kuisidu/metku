"""Modules revived after the frame2d/truss2d/legacy framefem removal run on the current API."""

import runpy

import numpy as np
import pytest

from metku.optimization_problems.aco import AntColonyOptimizer, ten_bar_truss_problem
from metku.sections.steel import WISection
from metku.structures.steel.beam import SteelBeam


def test_steel_beam_uniform_load_matches_closed_form():
    section = WISection(300, 8, [150, 150], [12, 12])
    beam = SteelBeam(section, spans=[6.0e3])
    beam.add_load(-10.0)  # N/mm
    assert beam.max_moment() == pytest.approx(10.0 * 6.0e3**2 / 8, rel=1e-6)
    delta = 5 * 10.0 * 6.0e3**4 / (384 * section.E * float(np.atleast_1d(section.I)[0]))
    assert beam.max_deflection() == pytest.approx(delta, rel=1e-3)


def test_steel_beam_midspan_force_and_continuous_beam():
    section = WISection(300, 8, [150, 150], [12, 12])
    beam = SteelBeam(section, spans=[6.0e3])
    beam.add_force(3.0e3, -20e3)
    assert beam.max_moment() == pytest.approx(20e3 * 6.0e3 / 4, rel=1e-6)

    # two equal spans, UDL: hogging moment at the middle support is q*L^2/8
    two = SteelBeam(section, spans=[4.0e3, 4.0e3], supports=("Hinge", "Y", "Y"))
    two.add_load(-10.0)
    assert two.max_moment() == pytest.approx(10.0 * 4.0e3**2 / 8, rel=1e-6)


def test_ant_colony_on_raami_ten_bar_truss():
    np.random.seed(1)
    problem = ten_bar_truss_problem()
    solver = AntColonyOptimizer(pop_size=20)
    fopt, xopt = solver.solve(problem, maxiter=10)
    assert len(xopt) == len(problem.structure.members)
    assert set(xopt) <= set(problem.vars[0].values)
    assert np.isfinite(fopt)


@pytest.mark.parametrize(
    "module",
    [
        "metku.optimization_problems.problems.ibeam_test",
        "metku.sections.timber.timber_section",
    ],
)
def test_demo_main_runs(module, monkeypatch):
    import importlib.util

    import matplotlib.pyplot as plt

    monkeypatch.setattr(plt, "show", lambda *args, **kwargs: None)
    runpy.run_path(importlib.util.find_spec(module).origin, run_name="__main__")
