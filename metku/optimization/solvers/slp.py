# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
"""Sequential Linear Programming (SLP) with move limits.

Derivatives come from an injected :class:`GradientProvider` (``gradient=``, default forward
finite differences); the LP of each iteration is solved with scipy's HiGHS.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.optimize import linprog

from metku.optimization.gradient import GradientProvider
from metku.optimization.optimzation_enums import DifferenceScheme, MoveLimitType
from metku.optimization.solvers._sequential import LinearizedStep, SequentialLinear
from metku.optimization.variable_space import VariableSpace


@dataclass(slots=True)
class SLPOptions:
    """Options of :class:`SLP` (also of :class:`MISLP`).

    :param move_limits: lower and upper move limit, fractions of the variable range
        (``move_limit_type="range"``) or of the current value (``"relative"``)
    :param gamma: relative reduction of the move limits after every accepted step
    :param C: penalty factor of the feasibility variable ``beta`` in the LP objective
    :param beta: upper bound of ``beta``, the allowed constraint violation of the linearised
        problem; 0 removes ``beta`` (the LP may then be infeasible)
    :param update_beta: tighten the bound of ``beta`` when the LP needs a small violation only
    :param move_limit_type: ``"range"`` or ``"relative"``
    :param gradient: ``GradientProvider``, ``"forward"``/``"central"`` or None (forward)
    :param shrink: factor applied to the move limits when a step is rejected
    :param x_tol: stop when the step is smaller than ``x_tol * max(1, |x|)``
    :param expand: factor that lengthens the move limits (up to their initial values) after a
        step whose actual merit reduction is at least 75 % of the predicted one
    :param adaptive_limits: per-variable move-limit scale: a variable whose step reverses its
        direction (zig-zag) gets a shorter limit, one that keeps its direction recovers it
        (``shrink`` / ``expand`` factors)
    :param penalty_update: ``"powell"`` (default) lets the merit penalty follow the LP
        multipliers down as well as up; ``"monotone"`` only ever raises it (the earlier
        behaviour, kept to reproduce published runs)
    :param grow_beta: let the bound of `beta` grow to 1.5 times the current maximum violation
        (default); False keeps it at `beta`, so the LP is infeasible (the step is rejected)
        when the violation exceeds it, the literal reading of the thesis relaxation
    """

    move_limits: tuple[float, float] = (0.05, 0.05)
    gamma: float = 1e-2
    C: float = 2e5
    beta: float = 10.0
    update_beta: bool = True
    move_limit_type: MoveLimitType | str = MoveLimitType.RANGE
    gradient: GradientProvider | DifferenceScheme | str | None = None
    shrink: float = 0.5
    x_tol: float = 1e-7
    expand: float = 2.0
    adaptive_limits: bool = True
    penalty_update: str = "powell"
    grow_beta: bool = True


class SLP(SequentialLinear):
    """Solver class for the Sequential Linear Programming method (continuous variables)."""

    Options = SLPOptions
    name = "slp"

    def __init__(self, options: SLPOptions | None = None, **overrides: Any) -> None:
        super().__init__(options, **overrides)
        self.update_beta = self.options.update_beta
        self.gamma = self.options.gamma

    def _step(self, data: LinearizedStep, space: VariableSpace):
        n, m = len(data.x), len(data.c)
        use_beta = data.beta_max > 0
        ineq, eq = ~data.is_eq, data.is_eq
        one = -np.ones((m, 1))
        beta_col = (lambda k: one[:k]) if use_beta else (lambda k: np.zeros((k, 0)))
        a_ub = [np.hstack((data.jac[ineq], beta_col(int(ineq.sum()))))]
        b_ub = [-data.c[ineq]]
        a_eq = b_eq = None
        if eq.any():
            if use_beta:
                a_ub += [np.hstack((data.jac[eq], beta_col(int(eq.sum())))),
                         np.hstack((-data.jac[eq], beta_col(int(eq.sum()))))]
                b_ub += [-data.c[eq], data.c[eq]]
            else:
                a_eq, b_eq = data.jac[eq], -data.c[eq]
        a_ub, b_ub = np.vstack(a_ub), np.concatenate(b_ub)
        if not len(b_ub):
            a_ub = b_ub = None

        cost = np.append(data.grad_f, self.C) if use_beta else data.grad_f
        bounds = list(zip(data.dl, data.du))
        if use_beta:
            bounds.append((0.0, data.beta_max))
        res = linprog(cost, A_ub=a_ub, b_ub=b_ub, A_eq=a_eq, b_eq=b_eq, bounds=bounds,
                      method="highs")
        if res.status != 0:
            return None
        duals = np.abs(res.ineqlin.marginals) if a_ub is not None else np.zeros(0)
        return res.x[:n], (float(res.x[n]) if use_beta else 0.0), duals
