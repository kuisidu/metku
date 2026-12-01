"""Pluggable GA operators: registries, shapes and values, custom callables, determinism, elitism."""

import itertools

import numpy as np
import pytest

from metku.optimization.constraints import NonLinearConstraint
from metku.optimization.objective import ObjectiveFunction
from metku.optimization.solvers import GA, VNS
from metku.optimization.solvers.ga import GAOptions
from metku.optimization.solvers.ga_operators import (
    CROSSOVERS,
    MUTATIONS,
    SELECTIONS,
    GAContext,
    register_crossover,
    register_mutation,
    register_selection,
)
from metku.optimization.structopt import OptimizationProblem
from metku.optimization.variable_space import VariableSpace
from metku.optimization.variables import DiscreteVariable, IntegerVariable, Variable

CATALOGUE = [1.0, 2.0, 3.0, 4.0, 6.0, 8.0]


def mixed_variables():
    return [
        DiscreteVariable("d", values=CATALOGUE, value=1.0),
        IntegerVariable("i", lb=0, ub=5, value=0),
        Variable("c", lb=-1.0, ub=2.0, value=0.0),
        DiscreteVariable("e", values=[0.5, 7.5], value=0.5),
    ]


@pytest.fixture
def ctx():
    return GAContext.from_space(VariableSpace(mixed_variables()), generation=3, max_generations=20)


def valid(ctx, pop):
    assert np.all(np.isfinite(pop))
    assert np.all(pop >= ctx.lb - 1e-12) and np.all(pop <= ctx.ub + 1e-12)
    for i in range(ctx.n):
        if ctx.discrete[i]:
            assert set(pop[:, i]) <= set(ctx.values[i])
        elif ctx.integer[i]:
            assert np.all(pop[:, i] == np.rint(pop[:, i]))


def parents(ctx, seed=0, size=12):
    rng = np.random.default_rng(seed)
    return ctx.sample(rng, size), ctx.sample(rng, size)


def test_registries_list_the_built_in_operators():
    assert {"tournament", "roulette", "rank", "truncation"} <= set(SELECTIONS.names())
    assert {"one_point", "two_point", "uniform", "blend", "mixed"} <= set(CROSSOVERS.names())
    assert {"uniform", "neighbour", "gaussian"} <= set(MUTATIONS.names())


@pytest.mark.parametrize("name", SELECTIONS.names())
def test_selection_returns_valid_parent_indices(name, ctx):
    scores = np.array([5.0, 3.0, -2.0, 8.0, 3.0, 1.0, 9.0, 0.0])
    idx = SELECTIONS.get(name)(scores, 10, np.random.default_rng(1), ctx)
    assert idx.shape == (10,) and np.issubdtype(idx.dtype, np.integer)
    assert idx.min() >= 0 and idx.max() < len(scores)


def test_selection_prefers_better_designs(ctx):
    scores = np.arange(40, dtype=float)  # design 0 is the best
    for name in ("tournament", "rank", "roulette", "truncation"):
        idx = SELECTIONS.get(name)(scores, 2000, np.random.default_rng(2), ctx)
        assert idx.mean() < 19.5, name


@pytest.mark.parametrize("name", CROSSOVERS.names())
def test_crossover_returns_valid_children(name, ctx):
    a, b = parents(ctx)
    c1, c2 = CROSSOVERS.get(name)(a, b, np.random.default_rng(3), ctx)
    assert c1.shape == a.shape and c2.shape == a.shape
    valid(ctx, ctx.snap(c1))
    valid(ctx, ctx.snap(c2))


@pytest.mark.parametrize("name", ["one_point", "two_point", "uniform"])
def test_exchange_crossovers_only_move_genes_between_the_children(name, ctx):
    a, b = parents(ctx)
    c1, c2 = CROSSOVERS.get(name)(a, b, np.random.default_rng(4), ctx)
    assert np.array_equal(np.minimum(c1, c2), np.minimum(a, b))
    assert np.array_equal(np.maximum(c1, c2), np.maximum(a, b))


@pytest.mark.parametrize("name", MUTATIONS.names())
def test_mutation_returns_valid_designs_and_respects_the_rate(name, ctx):
    pop, _ = parents(ctx, size=50)
    op = MUTATIONS.get(name)
    assert np.array_equal(op(pop, np.random.default_rng(5), ctx, 0.0), pop)
    out = ctx.snap(op(pop, np.random.default_rng(5), ctx, 1.0))
    valid(ctx, out)
    assert out.shape == pop.shape and not np.array_equal(out, pop)


def test_neighbour_mutation_moves_one_catalogue_position(ctx):
    pop = np.tile(np.array([3.0, 2.0, 0.5, 0.5]), (200, 1))
    out = ctx.snap(MUTATIONS.get("neighbour")(pop, np.random.default_rng(6), ctx, 1.0))
    assert set(out[:, 0]) == {2.0, 4.0}  # catalogue neighbours of 3.0
    assert set(out[:, 1]) == {1.0, 3.0}
    assert set(out[:, 3]) == {7.5}  # two-value catalogue: the only other value


def test_snap_maps_to_the_nearest_allowed_values(ctx):
    out = ctx.snap(np.array([[5.2, 2.6, 9.0, 3.0], [-4.0, -1.0, -3.0, 6.0]]))
    assert out.tolist() == [[6.0, 3.0, 2.0, 0.5], [1.0, 0.0, -1.0, 7.5]]


@pytest.mark.parametrize(
    "kind,name", [("selection", "tourney"), ("crossover", "three_point"), ("mutation", "swap")]
)
def test_unknown_operator_names_raise_value_error(kind, name):
    with pytest.raises(ValueError, match=name):
        GA(**{kind: name})


def test_operator_names_ignore_case_and_dashes_and_accept_enums():
    from metku.optimization.optimzation_enums import CrossoverMethod

    GA(crossover="Two-Point", selection="RANK", mutation="Uniform")
    GA(crossover=CrossoverMethod.ONE_POINT)
    with pytest.raises(TypeError):
        GA(selection=3)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(pop_size=1),
        dict(elite=99),
        dict(mutation_rate=1.5),
        dict(crossover_rate=-0.1),
        dict(replacement="steady"),
    ],
)
def test_invalid_options_raise_value_error(kwargs):
    with pytest.raises(ValueError):
        GA(**kwargs)


# ------------------------------------------------------------------ problems
def sections():
    """min a1 + 2 a2 s.t. 4/a1 + 4/a2 <= 3 over the catalogue (optimum by enumeration)."""
    p = OptimizationProblem("sections")
    for k in (1, 2):
        p.add(DiscreteVariable(f"a{k}", values=CATALOGUE, value=8.0))
    p.add(ObjectiveFunction("f", lambda v: v[0] + 2 * v[1]))
    p.add(NonLinearConstraint(lambda v: 4 / v[0] + 4 / v[1] - 3, "<", "stiffness"))
    return p


def combinatorial(n=6):
    """min sum_i (i + 1) a_i s.t. sum 1/a_i <= 1.8 over the catalogue (optimum by enumeration)."""
    p = OptimizationProblem("combinatorial")
    for k in range(n):
        p.add(DiscreteVariable(f"a{k}", values=CATALOGUE, value=8.0))
    weights = np.arange(1, n + 1)
    p.add(ObjectiveFunction("f", lambda v: float(np.dot(weights, v))))
    p.add(NonLinearConstraint(lambda v: float(np.sum(1.0 / np.asarray(v))) - 1.8, "<", "stiff"))
    return p, min(
        float(np.dot(weights, c))
        for c in itertools.product(CATALOGUE, repeat=n)
        if np.sum(1.0 / np.asarray(c)) <= 1.8 + 1e-9
    )


def test_ga_solves_a_small_combinatorial_problem_to_its_known_optimum():
    problem, best = combinatorial()
    res = GA(pop_size=30, patience=60).solve(problem, seed=1, maxiter=200)
    assert res.feasible and res.f == pytest.approx(best)


@pytest.mark.parametrize(
    "options",
    [
        dict(selection="rank", crossover="two_point", mutation="neighbour"),
        dict(selection="roulette", crossover="uniform", mutation="uniform", mutation_rate=0.1),
        dict(selection="truncation", crossover="one_point", mutation="gaussian"),
        dict(constraint_handling="static", penalty_factor=100.0),
        dict(replacement="plus"),
        dict(restart_after=8),
    ],
)
def test_operator_and_strategy_combinations_find_the_optimum_of_the_sizing_toy(options):
    res = GA(patience=80, **options).solve(sections(), seed=4, maxiter=200)
    assert res.feasible and tuple(res.x) == (4.0, 2.0) and res.f == pytest.approx(8.0)


# ------------------------------------------------------------ custom operators
def test_custom_operators_are_called_with_documented_arguments_and_shape_the_result():
    seen = {"selection": [], "crossover": [], "mutation": []}

    def select(scores, n, rng, ctx, bias=0):
        seen["selection"].append(
            (
                scores.shape,
                n,
                isinstance(rng, np.random.Generator),
                isinstance(ctx, GAContext),
                bias,
            )
        )
        return np.full(n, int(np.argmin(scores)))  # always the best

    def cross(a, b, rng, ctx, value=3.0):
        seen["crossover"].append((a.shape, ctx.n, value))
        return np.full_like(a, value), np.full_like(b, value)

    def mutate(pop, rng, ctx, rate, shift=0):
        seen["mutation"].append((pop.shape, rate, shift))
        return pop

    visited = []
    problem = sections()
    original = problem.obj
    problem.obj = lambda x: (visited.append(tuple(x)), original(x))[1]
    res = GA(
        pop_size=8,
        selection=select,
        selection_params={"bias": 7},
        crossover=cross,
        crossover_params={"value": 3.0},
        crossover_rate=1.0,
        mutation=mutate,
        mutation_params={"shift": 2},
        mutation_rate=0.3,
        patience=3,
    ).solve(problem, seed=0, maxiter=4)
    assert all(seen.values())
    assert seen["selection"][0][1:] == (6, True, True, 7)  # 3 pairs for 5 offspring
    assert seen["crossover"][0][2] == 3.0 and seen["mutation"][0][1:] == (0.3, 2)
    assert (3.0, 3.0) in visited  # the custom crossover's children were evaluated
    assert res.feasible and res.n_iter >= 1


def test_custom_mutation_decides_the_outcome():
    visited = []
    problem = sections()
    original = problem.obj
    problem.obj = lambda x: (visited.append(tuple(x)), original(x))[1]
    calls = []

    def to_max(pop, rng, ctx, rate):
        calls.append(len(pop))
        return np.tile(ctx.ub, (len(pop), 1))

    GA(pop_size=6, mutation=to_max, mutation_rate=1.0, crossover_rate=0.0, patience=3).solve(
        problem, seed=0, maxiter=4
    )
    assert calls and set(visited[6:]) <= {(8.0, 8.0)}  # offspring are always the maximum design


def test_invalid_custom_operator_output_is_rejected():
    with pytest.raises(ValueError, match="crossover"):
        GA(crossover=lambda a, b, rng, ctx: (a[:1], b[:1]), crossover_rate=1.0).solve(
            sections(), seed=0, maxiter=2
        )
    with pytest.raises(ValueError, match="selection"):
        GA(selection=lambda s, n, rng, ctx: np.full(n, 99)).solve(sections(), seed=0, maxiter=2)
    with pytest.raises(ValueError, match="mutation"):
        GA(mutation=lambda pop, rng, ctx, rate: pop[:1]).solve(sections(), seed=0, maxiter=2)


def test_registered_operators_are_selectable_by_name():
    @register_selection("test_best_only")
    def best_only(scores, n, rng, ctx):
        return np.full(n, int(np.argmin(scores)))

    @register_crossover("test_copy")
    def copy_parents(a, b, rng, ctx):
        return a.copy(), b.copy()

    @register_mutation("test_one_up")
    def one_up(pop, rng, ctx, rate):
        return pop + 1.0

    try:
        res = GA(
            selection="test_best_only", crossover="test_copy", mutation="test_one_up", patience=5
        ).solve(sections(), seed=0, maxiter=10)
        assert res.feasible
        with pytest.raises(ValueError, match="already registered"):
            register_selection("test_best_only", best_only)
        register_selection("test_best_only", best_only, replace=True)
    finally:
        for registry, name in (
            (SELECTIONS, "test_best_only"),
            (CROSSOVERS, "test_copy"),
            (MUTATIONS, "test_one_up"),
        ):
            registry._ops.pop(name, None)


# ------------------------------------------------------- determinism, elitism
def test_same_seed_gives_the_same_run_and_the_options_seed_is_the_default():
    runs = [GA(pop_size=10).solve(sections(), seed=7, maxiter=15) for _ in range(2)]
    assert np.array_equal(runs[0].x, runs[1].x) and runs[0].history == runs[1].history
    by_option = [GA(GAOptions(pop_size=10, seed=7)).solve(sections(), maxiter=15) for _ in range(2)]
    assert by_option[0].history == by_option[1].history == runs[0].history
    other = GA(pop_size=10).solve(sections(), seed=8, maxiter=15)
    assert other.history != runs[0].history


def test_elitism_never_loses_the_best_design():
    best_per_generation = []

    def spy(scores, n, rng, ctx):
        best_per_generation.append(scores.min())
        return rng.integers(0, len(scores), n)

    wreck = lambda pop, rng, ctx, rate: ctx.sample(rng, len(pop))  # noqa: E731 - random designs
    GA(pop_size=10, elite=1, selection=spy, mutation=wreck, mutation_rate=1.0, patience=100).solve(
        sections(), seed=3, maxiter=25
    )
    assert len(best_per_generation) == 25
    assert all(b <= a + 1e-12 for a, b in zip(best_per_generation, best_per_generation[1:]))


def test_without_elitism_the_best_design_can_be_lost():
    best_per_generation = []

    def spy(scores, n, rng, ctx):
        best_per_generation.append(scores.min())
        return rng.integers(0, len(scores), n)

    wreck = lambda pop, rng, ctx, rate: ctx.sample(rng, len(pop))  # noqa: E731
    GA(pop_size=10, elite=0, selection=spy, mutation=wreck, mutation_rate=1.0, patience=100).solve(
        sections(), seed=3, maxiter=25
    )
    assert any(b > a for a, b in zip(best_per_generation, best_per_generation[1:]))


def test_evaluation_budget_and_restarts():
    res = GA(pop_size=10, max_evals=40, patience=1000).solve(
        combinatorial()[0], seed=0, maxiter=500
    )
    assert res.n_evals <= 40 + 10 and "evaluation limit" in res.message
    res = GA(pop_size=6, restart_after=3, patience=1000).solve(sections(), seed=0, maxiter=20)
    assert res.feasible


def test_deb_and_static_handling_return_feasible_catalogue_designs():
    for handling in ("deb", "static"):
        res = GA(constraint_handling=handling, penalty_factor=100.0).solve(
            sections(), seed=2, maxiter=60
        )
        assert res.feasible and all(v in CATALOGUE for v in res.x)


def test_vns_with_a_modular_inner_ga():
    p = sections()
    res = VNS(
        maxiter=5,
        max_expansion=3,
        solver_params=dict(selection="rank", crossover="uniform", mutation="neighbour"),
    ).solve(p, x0=[8.0, 8.0], seed=4, maxiter=20)
    assert res.feasible and all(v in CATALOGUE for v in res.x)
