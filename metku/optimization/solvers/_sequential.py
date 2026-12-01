"""Shared loop of the sequential linear solvers (SLP, MISLP).

Each iteration linearises the problem with the injected :class:`GradientProvider`, asks the
subclass for the best step inside the move limits, and accepts it if an exact-penalty merit
function ``f + rho * sum(violations)`` decreases; otherwise the move limits shrink. The
subclass supplies only the step subproblem (an LP or a MILP).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Any

import numpy as np

from metku.optimization.adapter import constraint_senses, function_set, normalize
from metku.optimization.constants import POT_ACT_TOL
from metku.optimization.gradient import GradientProvider, Linearization, resolve_gradient
from metku.optimization.optimzation_enums import MoveLimitType
from metku.optimization.solvers.optsolver import DEFAULT_MAXITER, OptSolver
from metku.optimization.variable_space import VariableSpace

logger = logging.getLogger(__name__)

MERIT_TOL = 1e-10
MIN_MOVE_LIMIT = 1e-9
MIN_VAR_SCALE = 1e-3
EXPAND_RATIO = 0.75


@dataclass(slots=True)
class LinearizedStep:
    """Data of one step subproblem: minimise ``grad_f . d`` subject to the rows below.

    ``jac @ d + c <= beta`` for inequalities, ``|jac @ d + c| <= beta`` for equalities, and
    ``dl <= d <= du`` (move limits already intersected with the variable bounds).
    """

    x: np.ndarray
    grad_f: np.ndarray
    c: np.ndarray
    jac: np.ndarray
    is_eq: np.ndarray
    dl: np.ndarray
    du: np.ndarray
    beta_max: float
    penalty: float
    freeze: np.ndarray  # variables that must not move in this step (integer / discrete)


class SequentialLinear(OptSolver):
    """Move-limit driven sequential linear programming; see the module docstring."""

    discrete_aware = False

    def __init__(self, options: Any = None, **overrides: Any) -> None:
        super().__init__(options, **overrides)
        self.move_limit_type = MoveLimitType(self.options.move_limit_type)
        self.move_limits = np.asarray(self.options.move_limits, dtype=float)
        self.move_limits_hist = [self.move_limits.copy()]
        self.beta = float(self.options.beta)
        self.C = float(self.options.C)
        self.gradient: GradientProvider = resolve_gradient(self.options.gradient)
        self.n_trial_evals = self.n_linearizations = 0

    # ---------------------------------------------------------------- subproblem
    def _step(self, data: LinearizedStep, space: VariableSpace):
        """Return ``(d, beta, multipliers)`` or ``None`` when the subproblem is infeasible."""
        raise NotImplementedError

    # ---------------------------------------------------------------------- loop
    def _solve(
        self,
        problem,
        x0=None,
        maxiter: int = -1,
        maxtime: float = -1,
        verb: bool = False,
        **_ignored,
    ):
        opts = self.options
        maxiter = maxiter if maxiter > 0 else DEFAULT_MAXITER
        fs = function_set(problem)
        senses = constraint_senses(problem)
        space = VariableSpace(problem.vars)
        provider = self.gradient
        self.move_limits = np.asarray(opts.move_limits, dtype=float)
        initial_limits = self.move_limits.copy()
        self.move_limits_hist = [self.move_limits.copy()]
        self.beta = float(opts.beta)

        x = self.initial_point(x0)
        x = space.snap(x) if self.discrete_aware else np.clip(x, space.lb, space.ub)
        rho = 1.0
        tol = problem.con_tol

        def evaluate(p):
            f, g = provider.evaluate(fs, p) if hasattr(provider, "evaluate") else fs.evaluate(p)
            self.n_trial_evals += 1
            c, _, is_eq = normalize(senses, g)
            viol = np.where(is_eq, np.abs(c), np.maximum(c, 0.0))
            return f, c, viol, g

        self.n_trial_evals = self.n_linearizations = 0
        lin = self._linearize(problem, fs, senses, x)
        c, jac, is_eq = normalize(senses, lin.g, lin.jac_g)
        viol = np.where(is_eq, np.abs(c), np.maximum(c, 0.0))
        f = lin.f
        self.X = x.copy()
        self.record(x, f, bool(viol.max(initial=0.0) <= tol))
        self.history.append(self.best_f if self.best_x is not None else f)
        previous_rejection = None
        var_scale = np.ones(len(x))
        last_step = np.zeros(len(x))

        for it in range(maxiter):
            if self.time_is_up():
                self.message = "time limit reached"
                break
            self.n_iter = it + 1
            delta = self._range(x, space)
            dl = np.maximum(space.lb - x, -self.move_limits[0] * delta * var_scale)
            du = np.minimum(space.ub - x, self.move_limits[1] * delta * var_scale)
            beta_cap = (
                self.beta
                if self.beta <= 0 or not getattr(opts, "grow_beta", True)
                else max(self.beta, 1.5 * viol.max(initial=0.0))
            )
            freeze_all = space.integer | space.discrete
            modes = (False, True) if self.discrete_aware and freeze_all.any() else (False,)
            accepted = converged = False
            trial = x
            for frozen in modes:
                data = LinearizedStep(
                    x,
                    lin.grad_f,
                    c,
                    jac,
                    is_eq,
                    dl,
                    du,
                    beta_cap,
                    rho,
                    freeze_all if frozen else np.zeros_like(freeze_all),
                )
                sub = self._step(data, space)
                if sub is None:
                    continue
                d, beta_sol, multipliers = sub
                if multipliers is not None and len(multipliers):
                    # Powell's update: follow the multipliers down as well as up, so that a
                    # penalty inflated while the iterate was infeasible does not veto all later steps
                    rho_new = min(2.0 * float(np.max(np.abs(multipliers))), self.C)
                    if getattr(opts, "penalty_update", "powell") == "monotone":
                        rho = max(rho, rho_new)
                    else:
                        rho = max(rho_new, 0.5 * (rho + rho_new), 1.0)
                if opts.update_beta and 0 < beta_sol < 1:
                    self.beta = beta_sol
                trial = (
                    space.snap(x + d) if self.discrete_aware else np.clip(x + d, space.lb, space.ub)
                )
                step = trial - x
                if (
                    np.max(np.abs(step), initial=0.0) <= opts.x_tol * max(1.0, np.max(np.abs(x)))
                    and viol.max(initial=0.0) <= tol
                ):
                    converged = True
                    break
                f_new, c_new, viol_new, g_new = evaluate(trial)
                merit, merit_new = f + rho * viol.sum(), f_new + rho * viol_new.sum()
                lin_c = c + jac @ step
                lin_viol = np.where(is_eq, np.abs(lin_c), np.maximum(lin_c, 0.0)).sum()
                predicted = -float(lin.grad_f @ step) + rho * (viol.sum() - lin_viol)
                ratio = (merit - merit_new) / predicted if predicted > 1e-14 else 0.0
                if merit_new < merit - MERIT_TOL * (1.0 + abs(merit)):
                    accepted = True
                    break
                # A rejected step that changed integer or discrete variables is retried with
                # those variables held, so that a doubtful discrete move cannot block the
                # continuous progress.
                if not np.any(step[freeze_all]):
                    break
            if converged:
                self.message = "step smaller than tolerance"
                self.history.append(self.history[-1])
                break
            if accepted:
                if getattr(opts, "adaptive_limits", False):
                    # a variable whose step reverses its direction is zig-zagging: shorten its
                    # own limit; a variable that keeps its direction recovers the limit
                    flipped = step * last_step < 0
                    var_scale = np.where(
                        flipped, var_scale * opts.shrink, np.minimum(1.0, var_scale * opts.expand)
                    )
                    var_scale = np.maximum(var_scale, MIN_VAR_SCALE)
                    last_step = step
                x, f, viol = trial, f_new, viol_new
                lin = self._linearize(problem, fs, senses, x, known=(f_new, g_new))
                c, jac, is_eq = normalize(senses, lin.g, lin.jac_g)
                self.X = x.copy()
                self.record(x, f, bool(viol.max(initial=0.0) <= tol))
                self.move_limits = self.move_limits * (1.0 - opts.gamma)
                if ratio > EXPAND_RATIO:  # the linear model was good: allow longer steps again
                    self.move_limits = np.minimum(self.move_limits * opts.expand, initial_limits)
                previous_rejection = None
            else:
                if previous_rejection is not None and np.array_equal(previous_rejection, trial):
                    self.message = "no improving step"
                    self.history.append(self.history[-1])
                    break
                previous_rejection = trial
                self._shrink(opts.shrink)
            self.move_limits_hist.append(self.move_limits.copy())
            self.history.append(self.best_f if self.best_x is not None else f)
            if verb:
                logger.info(
                    "iter %d f = %.6g max violation = %.3g", it + 1, f, viol.max(initial=0.0)
                )
            if self.move_limits.max() < MIN_MOVE_LIMIT:
                self.message = "move limits exhausted"
                break
        else:
            self.message = "iteration limit reached"

        if self.best_x is None:
            self.best_x, self.best_f = x.copy(), f
        self.n_iter = len(self.history) - 1
        self.message = self.message or "converged"
        return self.best_f, self.best_x

    def _linearize(
        self, problem, fs, senses, x: np.ndarray, known: tuple[float, np.ndarray] | None = None
    ) -> Linearization:
        """Linearisation at ``x`` (``known = (f, g)`` when the trial evaluation is at hand, so
        that ``x`` is not evaluated again); with ``only_potential`` differentiates the
        near-active constraints only (the other rows stay zero, which keeps them trivially
        satisfied).

        Cost with numerical gradients (n variables): ``n`` evaluations (forward) or ``2 n``
        (central) with ``known``, one more without; ``n_linearizations`` and ``n_trial_evals``
        count the linearisations and the trial/merit evaluations of the run, so that
        ``n_evals = n_trial_evals + (n + 1) + (n_linearizations - 1) * n`` (forward).
        """
        provider = self.gradient
        self.n_linearizations += 1
        if not getattr(self.options, "only_potential", False):
            return provider.linearize(fs, x, known=known)
        f, g = known if known is not None else provider.evaluate(fs, x)
        c, _, is_eq = normalize(senses, g)
        idx = [j for j in range(len(c)) if is_eq[j] or c[j] > -POT_ACT_TOL]
        lin = provider.linearize(
            function_set(problem, idx), x, known=(f, np.asarray(g, dtype=float)[idx])
        )
        jac = np.zeros((len(c), len(x)))
        jac[idx] = lin.jac_g
        return Linearization(lin.f, np.asarray(g, dtype=float), lin.grad_f, jac)

    def _shrink(self, factor: float) -> None:
        self.move_limits = self.move_limits * factor

    def _range(self, x: np.ndarray, space: VariableSpace) -> np.ndarray:
        rng = space.ub - space.lb
        if self.move_limit_type is MoveLimitType.RANGE:
            return rng
        return np.maximum(np.abs(x), 1e-3 * rng)
