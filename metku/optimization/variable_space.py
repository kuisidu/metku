"""Feasible values, sampling and moves for mixed continuous / integer / discrete variables."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from metku.optimization.variables import DiscreteVariable, IntegerVariable, Variable


class VariableSpace:
    """Search space of a list of problem variables.

    Continuous variables take any value in ``[lb, ub]``; integer, binary and index variables the
    integers in it; a :class:`DiscreteVariable` one of its ``values``.
    """

    def __init__(self, variables: Sequence[Variable]) -> None:
        self.n = len(variables)
        self.lb = np.array([float(v.lb) for v in variables])
        self.ub = np.array([float(v.ub) for v in variables])
        self.integer = np.array([isinstance(v, IntegerVariable) for v in variables], dtype=bool)
        self.levels: list[np.ndarray | None] = [
            self._allowed(v) if isinstance(v, DiscreteVariable) else None for v in variables
        ]
        self.discrete = np.array([lv is not None for lv in self.levels], dtype=bool)

    @staticmethod
    def _allowed(var: DiscreteVariable) -> np.ndarray:
        """Allowed values inside the variable's current ``[lb, ub]`` (which a solver may narrow)."""
        values = np.unique(np.asarray(var.values, dtype=float))
        inside = values[(values >= var.lb - 1e-12) & (values <= var.ub + 1e-12)]
        if len(inside):
            return inside
        return values[[int(np.argmin(np.abs(values - 0.5 * (var.lb + var.ub))))]]

    @property
    def is_mixed_or_discrete(self) -> bool:
        return bool(self.integer.any() or self.discrete.any())

    def snap(self, x: Sequence[float]) -> np.ndarray:
        """Nearest feasible value of every variable (no constraints involved)."""
        x = np.clip(np.asarray(x, dtype=float), self.lb, self.ub)
        for i in range(self.n):
            if self.integer[i]:
                x[i] = np.clip(np.rint(x[i]), np.ceil(self.lb[i]), np.floor(self.ub[i]))
            elif self.discrete[i]:
                lv = self.levels[i]
                x[i] = lv[np.argmin(np.abs(lv - x[i]))]
        return x

    def sample(self, rng: np.random.Generator) -> np.ndarray:
        x = np.empty(self.n)
        for i in range(self.n):
            if self.discrete[i]:
                x[i] = rng.choice(self.levels[i])
            elif self.integer[i]:
                x[i] = rng.integers(int(np.ceil(self.lb[i])), int(np.floor(self.ub[i])) + 1)
            else:
                x[i] = rng.uniform(self.lb[i], self.ub[i])
        return x

    def step(self, x: np.ndarray, i: int, direction: int) -> float:
        """Value of variable ``i`` one allowed value (or 1 % of the range) up or down."""
        if self.discrete[i]:
            lv = self.levels[i]
            pos = int(np.argmin(np.abs(lv - x[i])))
            return float(lv[int(np.clip(pos + direction, 0, len(lv) - 1))])
        if self.integer[i]:
            return float(np.clip(x[i] + direction, np.ceil(self.lb[i]), np.floor(self.ub[i])))
        return float(
            np.clip(x[i] + direction * 0.01 * (self.ub[i] - self.lb[i]), self.lb[i], self.ub[i])
        )

    def move(self, rng: np.random.Generator, x: np.ndarray, i: int, radius: float = 1.0) -> float:
        """Random new value for variable ``i`` near ``x[i]``.

        ``radius`` counts allowed values for discrete and integer variables and is the fraction
        of the range (times 0.1) for continuous ones.
        """
        k = max(1, int(round(radius)))
        if self.discrete[i]:
            lv = self.levels[i]
            pos = int(np.argmin(np.abs(lv - x[i])))
            new = int(np.clip(pos + rng.integers(-k, k + 1), 0, len(lv) - 1))
            return float(lv[new])
        if self.integer[i]:
            val = x[i] + rng.integers(-k, k + 1)
            return float(np.clip(val, np.ceil(self.lb[i]), np.floor(self.ub[i])))
        sigma = 0.1 * radius * (self.ub[i] - self.lb[i])
        return float(np.clip(x[i] + rng.normal(0.0, sigma), self.lb[i], self.ub[i]))
