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
                                                 THESIS_AS_PRINTED, THESIS_CATALOG,
                                                 THESIS_DISCRETE_AREAS,
                                                 THESIS_DISCRETE_MASS, THESIS_SI, THESIS_SLP_AREAS,
                                                 THESIS_SLP_MASS, THESIS_X0, TenBarModel)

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


# ---- thesis configuration (SI units, Sec. 5.1 of the master's thesis)
def solve_thesis(m=0.1, backend="framefem", **options):
    model = TenBarModel.create(backend, THESIS_SI)
    solver = get_solver("slp", gradient="forward", move_limits=(m, m), gamma=0.01, beta=10.0,
                        C=2e5, **options)
    return model, solver.solve(model.problem(THESIS_X0), x0=np.full(10, THESIS_X0), maxiter=300,
                               seed=0)


@pytest.mark.parametrize("areas, mass", [(THESIS_SLP_AREAS, THESIS_SLP_MASS),
                                         (THESIS_DISCRETE_AREAS, THESIS_DISCRETE_MASS)])
def test_thesis_model_reproduces_the_thesis_masses(areas, mass):
    model = TenBarModel.create("framefem", THESIS_SI)
    assert model.weight(areas) == pytest.approx(mass, rel=1e-5)
    assert model.max_violation(areas) == 0.0
    assert model.active_constraints(areas) == ["uy2-"]
    assert set(THESIS_DISCRETE_AREAS) <= set(THESIS_CATALOG)


@pytest.mark.parametrize("options", [{}, {"adaptive_limits": False},
                                     {"adaptive_limits": False, "penalty_update": "monotone"}])
def test_slp_from_the_thesis_start_reaches_the_thesis_optimum(options):
    model, res = solve_thesis(**options)
    assert res.feasible
    assert res.f == pytest.approx(THESIS_SLP_MASS, rel=5e-3)
    assert model.max_violation(res.x) <= 1e-4


def test_thesis_config_raami_adapter_agrees_with_framefem():
    areas = np.array(THESIS_DISCRETE_AREAS)
    fem = TenBarModel.create("framefem", THESIS_SI).response(areas)
    raami = TenBarModel.create("raami", THESIS_SI).response(areas)
    assert raami[0] == pytest.approx(fem[0], rel=1e-8)
    assert raami[1] == pytest.approx(fem[1], rel=1e-8, abs=1e-10)


def test_figure_values_as_printed_do_not_reproduce_the_thesis_tables():
    """Fig. 5.1 prints F = 44.537 kN and rho = 2720 kg/m^3. At the thesis areas these give
    1.7 % lower masses (rho) and a displacement limit that is 90 % slack (F), while the thesis
    masses and the active u_y2 limit need 444.82 kN and 2768 kg/m^3 (THESIS_SI)."""
    printed = TenBarModel.create("framefem", THESIS_AS_PRINTED)
    used = TenBarModel.create("framefem", THESIS_SI)
    for areas, mass in ((THESIS_SLP_AREAS, THESIS_SLP_MASS),
                        (THESIS_DISCRETE_AREAS, THESIS_DISCRETE_MASS)):
        assert printed.weight(areas) == pytest.approx(mass * 2720 / 2768, rel=1e-5)
        assert printed.max_violation(areas) == 0.0
        assert printed.constraint_values(areas).max() == pytest.approx(-0.9, abs=1e-3)
        assert printed.active_constraints(areas) == []
        # the displacements scale with F, the stresses too
        assert np.abs(printed.response(areas)[1]).max() == pytest.approx(
            np.abs(used.response(areas)[1]).max() * 44.537 / 444.82, rel=1e-8)


@pytest.mark.parametrize("gradient, first, per_gradient", [("forward", 11, 10), ("central", 21, 20)])
def test_slp_n_evals_counts_every_fe_analysis_including_the_gradient(gradient, first, per_gradient):
    """Thesis start, SI data. ``analyse`` is the real FE solve; each design is solved once, so
    the solver's ``n_evals`` equals the solves, and decomposes into the numerical gradient
    (n + 1 or 2 n + 1 at the start, n or 2 n at each later accepted point) and one analysis per
    trial point. A variable at its bound is differenced one-sidedly (one evaluation instead of
    two), so the central total is an upper bound there (bars 2, 5, 6, 10 sit at the bound)."""
    model = TenBarModel.create("framefem", THESIS_SI)
    solves = []
    inner = model.analyse
    model.analyse = lambda a: solves.append(1) or inner(a)
    solver = get_solver("slp", gradient=gradient, move_limits=(0.1, 0.1), gamma=0.01, beta=10.0,
                        C=2e5)
    res = solver.solve(model.problem(THESIS_X0), x0=np.full(10, THESIS_X0), maxiter=100, seed=0)
    gradient_cost = first + (solver.n_linearizations - 1) * per_gradient
    assert res.n_evals == len(solves) == model.n_analyses == res.n_distinct
    assert res.n_evals == solver.gradient.n_evals
    if gradient == "forward":
        assert res.n_evals == solver.n_trial_evals + gradient_cost
    else:
        assert solver.n_trial_evals + 0.8 * gradient_cost < res.n_evals \
            <= solver.n_trial_evals + gradient_cost
    assert solver.n_linearizations * per_gradient > 0.8 * res.n_evals  # the gradient dominates


def test_discrete_vns_from_the_rounded_slp_point_reaches_the_thesis_discrete_optimum(seed=0):
    """Thesis two-phase scheme: the SLP optimum rounded to the catalogue (2511.17 kg) is one
    catalogue step (A4) from the 2489.95 kg optimum, which the basic VNS finds in about 1000
    analyses."""
    catalog = np.array(THESIS_CATALOG)
    start = catalog[np.argmin(np.abs(catalog[None] - np.array(THESIS_SLP_AREAS)[:, None]), axis=1)]
    model = TenBarModel.create("framefem", THESIS_SI)
    assert model.weight(start) == pytest.approx(2511.17, abs=0.01)
    res = get_solver("discrete-vns", step_length=1, max_neighbourhood=4).solve(
        model.problem(THESIS_X0, THESIS_CATALOG), x0=start, seed=seed, maxiter=100)
    assert res.feasible
    assert res.f == pytest.approx(THESIS_DISCRETE_MASS, abs=0.01)
    assert res.x == pytest.approx(THESIS_DISCRETE_AREAS)
    assert model.n_analyses < 2500