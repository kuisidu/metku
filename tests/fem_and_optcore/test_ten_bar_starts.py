"""Start generators of the 10-bar multi-start study and the ``grow_beta`` SLP option."""

import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")

from metku.optimization.solvers import get_solver
from metku.optimization_problems.ten_bar import (
    START_KINDS,
    THESIS_CATALOG,
    THESIS_SI,
    TenBarModel,
    start_points,
)


@pytest.fixture(scope="module")
def model():
    return TenBarModel.create("framefem", THESIS_SI)


@pytest.mark.parametrize("kind", START_KINDS)
def test_starts_have_the_right_shape_stay_in_bounds_and_are_seeded(model, kind):
    a = start_points(kind, 6, model, seed=3)
    assert a.shape == (6, 10)
    assert a.min() >= THESIS_SI.a_min and a.max() <= THESIS_SI.a_max
    assert np.array_equal(a, start_points(kind, 6, model, seed=3))
    assert not np.array_equal(a, start_points(kind, 6, model, seed=4))


def test_catalogue_starts_use_catalogue_values_only(model):
    assert set(start_points("catalogue", 5, model).ravel()) <= set(THESIS_CATALOG)


def test_mix_alternates_feasible_and_infeasible_starts(model):
    a = start_points("mix", 6, model, seed=1)
    feasible = [model.max_violation(x) <= 1e-4 for x in a]
    assert feasible == [True, False] * 3


def test_unknown_start_kind_is_rejected(model):
    with pytest.raises(ValueError):
        start_points("nope", 1, model)


def test_literal_beta_bound_stalls_from_a_very_infeasible_start(model):
    x0 = np.full(10, THESIS_SI.a_min)
    assert model.max_violation(x0) > 10

    def solve(**options):
        solver = get_solver(
            "slp",
            gradient="forward",
            move_limits=(0.1, 0.1),
            gamma=0.01,
            beta=10.0,
            C=2e5,
            adaptive_limits=False,
            penalty_update="monotone",
            **options,
        )
        return solver.solve(model.problem(), x0=x0, maxiter=100, seed=0)

    assert solve().feasible
    stalled = solve(grow_beta=False)
    assert not stalled.feasible and stalled.message == "no improving step"
