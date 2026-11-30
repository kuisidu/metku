# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
"""Mixed-Integer Sequential Linear Programming (MISLP).

Each iteration solves a MILP built from the linearisation of the *continuous relaxation* at the
current point (derivatives from the injected :class:`GradientProvider`; integer-like variables
are differentiated with a unit step). Discreteness is enforced by the MILP itself:

* binary variables are binary,
* integer and index variables are integer with at least the neighbouring values reachable,
* a :class:`DiscreteVariable` selects one allowed value through binary indicators.

The MILP is solved with scipy's HiGHS; designs are snapped to the allowed values on exit.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from metku.optimization.gradient import GradientProvider
from metku.optimization.optimzation_enums import DifferenceScheme, MoveLimitType
from metku.optimization.solvers._sequential import LinearizedStep, SequentialLinear
from metku.optimization.variable_space import VariableSpace


@dataclass(slots=True)
class MISLPOptions:
    """Options of :class:`MISLP`; the fields are those of :class:`SLPOptions` plus
    ``only_potential`` (linearise only the potentially active constraints)."""

    move_limits: tuple[float, float] = (0.1, 0.1)
    gamma: float = 1e-3
    C: float = 2e5
    beta: float = 100.0
    update_beta: bool = False
    move_limit_type: MoveLimitType | str = MoveLimitType.RANGE
    gradient: GradientProvider | DifferenceScheme | str | None = None
    shrink: float = 0.5
    x_tol: float = 1e-7
    expand: float = 2.0
    only_potential: bool = False


class MISLP(SequentialLinear):
    """Solver class for the Mixed-Integer Sequential Linear Programming method."""

    Options = MISLPOptions
    name = "mislp"
    discrete_aware = True

    def __init__(self, options: MISLPOptions | None = None, **overrides: Any) -> None:
        super().__init__(options, **overrides)
        self.only_potential = self.options.only_potential
        self.gamma = self.options.gamma
        self.milp = None
        self.beta_vals: list[float] = []

    def _window(self, data: LinearizedStep, space: VariableSpace, i: int):
        """Move window of variable ``i`` widened so that the neighbouring value is reachable."""
        x, dl, du = data.x[i], data.dl[i], data.du[i]
        if space.discrete[i]:
            lv = space.levels[i]
            pos = int(np.argmin(np.abs(lv - x)))
            if pos > 0:
                dl = min(dl, lv[pos - 1] - x)
            if pos < len(lv) - 1:
                du = max(du, lv[pos + 1] - x)
        elif space.integer[i]:
            dl = min(dl, max(-1.0, space.lb[i] - x))
            du = max(du, min(1.0, space.ub[i] - x))
        return dl, du

    def _step(self, data: LinearizedStep, space: VariableSpace):
        n, m = len(data.x), len(data.c)
        use_beta = data.beta_max > 0
        beta = n  # column of beta (when used)
        first_y = n + (1 if use_beta else 0)

        lo, hi = np.zeros(first_y), np.zeros(first_y)
        integrality = np.zeros(first_y)
        levels: dict[int, tuple[int, np.ndarray]] = {}  # variable -> (first y column, offsets)
        n_y = 0
        for i in range(n):
            if data.freeze[i]:
                continue  # lo = hi = 0: the variable stays where it is
            dl, du = self._window(data, space, i)
            lo[i], hi[i] = dl, du
            if space.integer[i]:
                integrality[i] = 1
            elif space.discrete[i]:
                offsets = space.levels[i] - data.x[i]
                keep = (offsets >= dl - 1e-12) & (offsets <= du + 1e-12)
                levels[i] = (first_y + n_y, offsets[keep])
                n_y += int(keep.sum())
        n_vars = first_y + n_y
        lo = np.concatenate((lo, np.zeros(n_y)))
        hi = np.concatenate((hi, np.ones(n_y)))
        integrality = np.concatenate((integrality, np.ones(n_y)))
        if use_beta:
            lo[beta], hi[beta] = 0.0, data.beta_max

        rows, lbs, ubs = [], [], []
        for j in range(m):
            row = np.zeros(n_vars)
            row[:n] = data.jac[j]
            if use_beta:
                row[beta] = -1.0
            if data.is_eq[j]:
                if use_beta:
                    rows.append(row)
                    lbs.append(-np.inf)
                    ubs.append(-data.c[j])
                    neg = -data.jac[j]
                    row2 = np.zeros(n_vars)
                    row2[:n] = neg
                    row2[beta] = -1.0
                    rows.append(row2)
                    lbs.append(-np.inf)
                    ubs.append(data.c[j])
                else:
                    rows.append(row)
                    lbs.append(-data.c[j])
                    ubs.append(-data.c[j])
            else:
                rows.append(row)
                lbs.append(-np.inf)
                ubs.append(-data.c[j])
        for i, (start, offsets) in levels.items():
            link = np.zeros(n_vars)
            link[i] = 1.0
            link[start:start + len(offsets)] = -offsets
            rows.append(link)
            lbs.append(0.0)
            ubs.append(0.0)
            pick = np.zeros(n_vars)
            pick[start:start + len(offsets)] = 1.0
            rows.append(pick)
            lbs.append(1.0)
            ubs.append(1.0)

        cost = np.zeros(n_vars)
        cost[:n] = data.grad_f
        if use_beta:
            cost[beta] = self.C
        constraints = LinearConstraint(np.array(rows), lbs, ubs) if rows else ()
        res = milp(cost, constraints=constraints, integrality=integrality,
                   bounds=Bounds(lo, hi))
        self.milp = res
        if res.x is None:
            return None
        beta_sol = float(res.x[beta]) if use_beta else 0.0
        self.beta_vals.append(beta_sol)
        d = res.x[:n].copy()
        # no dual values from a MILP: estimate the multiplier scale as |grad f| / |row|
        norms = np.linalg.norm(data.jac, axis=1) if m else np.zeros(0)
        norms = norms[norms > 1e-9]
        scale = np.max(np.abs(data.grad_f)) / max(norms.min(initial=np.inf), 1e-6) if len(norms) \
            else 0.0
        return d, beta_sol, np.array([scale])
