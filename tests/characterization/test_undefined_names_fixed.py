"""Regression tests for formerly undefined names (ruff F821) in legacy modules."""

import inspect

import pytest


def test_vierendeel_sloped_truss_constructs_with_heights():
    from metku.raami.raami_vierendeel import SlopedTruss

    t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
    assert t.L1 == 10000 and t.L2 == 10000


def test_pso_deap_defaults_and_update_particle():
    pytest.importorskip("deap")
    from metku.optimization.solvers.pso_deap import PSO

    p = PSO(inertia=0.7, mut_rate=0.3, first_improvement=True)
    assert (p.inertia, p.mut_rate, p.first_improvement) == (0.7, 0.3, True)
    assert "size" in inspect.signature(p.generate).parameters


def test_beam_welding_productive_time_is_explicitly_unimplemented():
    from metku.cost.workshop import BeamWeldingCost

    with pytest.raises(NotImplementedError):
        BeamWeldingCost.ProductiveTime(object(), 1, 1)


def test_optimization_annotations_resolve():
    import typing

    from metku.optimization.constraints import Constraint
    from metku.optimization.objective import ObjectiveFunction

    assert "problem" in typing.get_type_hints(
        Constraint.__init__, localns={"OptimizationProblem": object}
    )
    assert ObjectiveFunction is not None


def test_column_base_joint_module_names_resolve():
    import metku.structures.steel.column_base_joint as m

    assert m.np is not None and m.cm is not None and m.TStubColumnFlange is not None
    assert m.ROW_OUTSIDE_BEAM_TENSION_FLANGE
