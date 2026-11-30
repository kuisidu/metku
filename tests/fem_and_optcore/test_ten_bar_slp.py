"""SLP regression on the 10-bar truss (metku.optimization_problems.ten_bar) and its raami adapter.

Two local optima exist for continuous areas: the published one (5060.85 lb, A6 = 0.551) and a
neighbouring one at 5076.6 lb with A6 at its lower bound; SLSQP shows the same two.
"""
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")

from metku.optimization.solvers import get_solver
from metku.optimization_problems.ten_bar import (A_MAX, A_MIN, PUBLISHED_AREAS, PUBLISHED_WEIGHT,
                                                 TenBarModel)

LOCAL_OPTIMUM_WEIGHT = 5076.6


def solve(gradient, x0, backend="framefem", **options):
    model = TenBarModel.create(backend)
    res = get_solver("slp", gradient=gradient, **options).solve(
        model.problem(), x0=x0, maxiter=300, seed=0)
    return model, res


@pytest.mark.parametrize("gradient, start", [("forward", 1.0), ("central", 1.0),
                                             ("forward", 30.0)])
def test_slp_reaches_the_published_optimum(gradient, start):
    model, res = solve(gradient, np.full(10, start))
    assert res.feasible
    assert res.f == pytest.approx(PUBLISHED_WEIGHT, rel=1e-4)
    assert res.x == pytest.approx(PUBLISHED_AREAS, abs=0.02)
    assert set(model.active_constraints(res.x)) == {"stress5+", "uy1-", "uy2-"}


def test_slp_from_a_random_start_converges_instead_of_creeping():
    """Regression: the penalty of the merit function stayed at its infeasible-start value, so
    nearly every step along a curved constraint was rejected, the move limits collapsed and
    the run used all 300 iterations at 5400 lb or more."""
    x0 = np.random.default_rng(0).uniform(1.0, 35.0, 10)
    _, res = solve("forward", x0)
    assert res.feasible
    assert res.n_iter < 150
    assert PUBLISHED_WEIGHT * 0.9999 <= res.f <= LOCAL_OPTIMUM_WEIGHT * 1.0005
    assert np.all(res.x >= A_MIN - 1e-9) and np.all(res.x <= A_MAX + 1e-9)


def test_slp_without_adaptive_limits_still_solves_it():
    _, res = solve("forward", np.full(10, 1.0), adaptive_limits=False)
    assert res.feasible
    assert res.f == pytest.approx(PUBLISHED_WEIGHT, rel=5e-3)


def test_framefem_reproduces_the_published_weight_and_active_set():
    model = TenBarModel.create("framefem")
    assert model.weight(PUBLISHED_AREAS) == pytest.approx(PUBLISHED_WEIGHT, rel=2e-5)
    assert model.max_violation(PUBLISHED_AREAS) < 5e-3
    assert set(model.active_constraints(PUBLISHED_AREAS)) == {"stress5+", "uy1-", "uy2-"}


def test_raami_adapter_agrees_with_framefem():
    areas = np.array([30.52, 0.1, 23.2, 15.22, 0.1, 0.551, 7.457, 21.04, 21.53, 0.1])
    fem_stress, fem_uy = TenBarModel.create("framefem").response(areas)
    raami_stress, raami_uy = TenBarModel.create("raami").response(areas)
    assert raami_stress == pytest.approx(fem_stress, rel=1e-8, abs=1e-8)
    assert raami_uy == pytest.approx(fem_uy, rel=1e-8, abs=1e-10)
    # the same truss object is re-analysed for a new design
    other = areas * 1.5
    model = TenBarModel.create("raami")
    model.response(areas)
    assert model.response(other)[1] == pytest.approx(
        TenBarModel.create("framefem").response(other)[1], rel=1e-8, abs=1e-10)
