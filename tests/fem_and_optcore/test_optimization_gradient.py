"""GradientProvider: finite differences and analytic derivatives on plain callables."""
import numpy as np
import pytest

from metku.optimization.gradient import (AnalyticGradient, FiniteDifference, FunctionSet,
                                         GradientError, GradientProvider, resolve_gradient)
from metku.optimization.optimzation_enums import DifferenceScheme

X = np.array([1.3, -0.7, 2.1])


def f(x):
    return float(np.exp(0.3 * x[0]) + x[1] ** 3 * x[2] + np.sin(x[2]))


def grad_f(x):
    return np.array([0.3 * np.exp(0.3 * x[0]), 3 * x[1] ** 2 * x[2], x[1] ** 3 + np.cos(x[2])])


def g(x):
    return np.array([x[0] * x[1] * x[2] - 1.0, x[0] ** 2 + x[2] ** 2 - 3.0])


def jac_g(x):
    return np.array([[x[1] * x[2], x[0] * x[2], x[0] * x[1]], [2 * x[0], 0.0, 2 * x[2]]])


def fset(**kw):
    base = dict(objective=f, constraints=g, n_constraints=2,
                lb=np.full(3, -5.0), ub=np.full(3, 5.0))
    base.update(kw)
    return FunctionSet(**base)


def rel_err(a, b):
    return np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-3))


def test_forward_accuracy_and_count():
    fd = FiniteDifference("forward")
    df, dg = fd.gradients(fset(), X)
    assert rel_err(df, grad_f(X)) < 1e-5 and rel_err(dg, jac_g(X)) < 1e-5
    assert fd.n_evals == 3 + 1


def test_central_accuracy_and_count():
    fd = FiniteDifference("central")
    fs = fset()
    df, dg = fd.gradients(fs, X)
    assert rel_err(df, grad_f(X)) < 1e-8 and rel_err(dg, jac_g(X)) < 1e-8
    assert fd.n_evals == 2 * 3
    fd.linearize(fs, X)  # 2 n again plus f(x) itself; the cache saves time, not count
    assert fd.n_evals == 2 * (2 * 3) + 1


def test_raw_model_calls_match_the_documented_gradient_cost():
    """Forward: n + 1 (base point included), n with ``known``; central: 2 n; never cached away."""
    n = 3
    for scheme, cost, cost_known in (("forward", n + 1, n), ("central", 2 * n, 2 * n)):
        calls = []
        fs = fset(objective=lambda x: calls.append(1) or f(x))
        fd = FiniteDifference(scheme, cache_size=0)
        fd.gradients(fs, X)
        assert len(calls) == fd.n_evals == cost
        calls.clear()
        fd.n_evals = 0
        fd.gradients(fs, X, base=(f(X), g(X)))
        assert len(calls) == fd.n_evals == cost_known
        calls.clear()
        fd.n_evals = 0
        fd.linearize(fs, X, known=(f(X), g(X)))
        assert len(calls) == fd.n_evals == cost_known
        calls.clear()
        fd.n_evals = 0
        fd.linearize(fs, X)
        assert len(calls) == fd.n_evals == cost_known + 1  # f(x) itself: n + 1 or 2 n + 1


def test_linearize_returns_values_and_derivatives():
    lin = FiniteDifference("central").linearize(fset(), X)
    assert lin.f == pytest.approx(f(X)) and lin.g == pytest.approx(g(X))
    assert lin.jac_g.shape == (2, 3)


def test_cache_hits_are_counted_as_requests():
    fd = FiniteDifference("forward")
    fs = fset()
    fd.gradients(fs, X)
    n = fd.n_evals
    assert n == 3 + 1 and fd.n_calls == n and fd.cache_hits == 0
    fd.gradients(fs, X.copy())  # answered from the cache, still n requests
    assert fd.n_evals == 2 * n and fd.n_calls == n and fd.cache_hits == n
    fd.gradients(fset(), X)  # another function set: the memoised values do not apply
    assert fd.n_evals == 3 * n and fd.n_calls == 2 * n
    FiniteDifference("forward", cache_size=0).gradients(fs, X)


def test_cache_hits_are_reported_to_the_function_set():
    hits = []
    fs = fset(on_hit=hits.append)
    fd = FiniteDifference("forward")
    fd.gradients(fs, X)
    fd.gradients(fs, X)
    assert len(hits) == 3 + 1


@pytest.mark.parametrize("scheme", ["forward", "central"])
def test_never_evaluates_outside_bounds_and_stays_accurate_at_limits(scheme):
    seen = []

    def spy(x):
        seen.append(x.copy())
        return f(x)

    lb, ub = X - np.array([0.0, 1.0, 1.0]), X + np.array([1.0, 0.0, 1.0])
    fd = FiniteDifference(scheme)
    df, _ = fd.gradients(fset(objective=spy, lb=lb, ub=ub, constraints=None, n_constraints=0), X)
    assert all(np.all(p >= lb) and np.all(p <= ub) for p in seen)
    assert rel_err(df, grad_f(X)) < 1e-4


def test_variable_with_empty_range_costs_nothing():
    fd = FiniteDifference("forward")
    lb, ub = np.array([-5, X[1], -5.0]), np.array([5, X[1], 5.0])
    df, _ = fd.gradients(fset(lb=lb, ub=ub), X)
    assert df[1] == 0.0 and fd.n_evals == 2 + 1


def test_fixed_step_for_integer_like_variables():
    pts = []

    def spy(x):
        pts.append(x.copy())
        return float(x[0])

    fs = FunctionSet(spy, lb=np.zeros(1), ub=np.array([3.0]), fixed_step=np.array([1.0]))
    df, _ = FiniteDifference("forward").gradients(fs, np.array([3.0]))
    assert df[0] == pytest.approx(1.0)  # flipped to the backward step at the upper bound
    assert sorted(p[0] for p in pts) == [2.0, 3.0]


def test_analytic_gradients_take_precedence_and_cost_nothing():
    fd = FiniteDifference()
    fs = fset(objective_gradient=grad_f, constraint_gradients=[lambda x: jac_g(x)[0],
                                                                 lambda x: jac_g(x)[1]])
    df, dg = fd.gradients(fs, X)
    assert df == pytest.approx(grad_f(X)) and dg == pytest.approx(jac_g(X))
    assert fd.n_evals == 0


def test_partial_analytic_only_differentiates_the_missing_part():
    fd = FiniteDifference("forward")
    fs = fset(objective_gradient=lambda x: np.full(3, 42.0),
              constraint_gradients=[None, lambda x: jac_g(x)[1]])
    df, dg = fd.gradients(fs, X)
    assert df == pytest.approx(42.0)  # analytic objective gradient wins over differences
    assert rel_err(dg[0], jac_g(X)[0]) < 1e-5 and dg[1] == pytest.approx(jac_g(X)[1])
    assert fd.n_evals == 3 + 1


def test_strict_analytic_provider():
    fs = fset(objective_gradient=grad_f,
              constraint_gradients=[lambda x: jac_g(x)[0], lambda x: jac_g(x)[1]])
    prov = AnalyticGradient()
    lin = prov.linearize(fs, X)
    assert lin.grad_f == pytest.approx(grad_f(X)) and prov.n_evals == 1
    with pytest.raises(GradientError):
        prov.gradients(fset(), X)


def test_parallel_map_hook_is_used_for_all_evaluations():
    calls = []

    def pmap(fun, points):
        calls.append(len(points))
        return [fun(p) for p in points]

    fd = FiniteDifference("central", map_fn=pmap)
    df, _ = fd.gradients(fset(), X)
    assert calls == [6] and rel_err(df, grad_f(X)) < 1e-8


def test_resolve_gradient():
    assert resolve_gradient(None).scheme is DifferenceScheme.FORWARD
    assert resolve_gradient("central").scheme is DifferenceScheme.CENTRAL
    prov = AnalyticGradient()
    assert resolve_gradient(prov) is prov and isinstance(prov, GradientProvider)
    with pytest.raises(TypeError):
        resolve_gradient(3.0)
    with pytest.raises(ValueError):
        FiniteDifference("backward")
