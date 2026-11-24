# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
from itertools import product


class GridSearch:
    """Runs ``solver`` for every combination of ``solver_params`` on a problem
    built by the callable ``problem``. Results are stored in ``self.results``;
    pass ``on_result(problem, solver)`` to export them (e.g. to CSV)."""

    def __init__(self, problem, solver, solver_params, problem_params=None,
                 problem_kwargs=None, on_result=None):

        self.problem = problem
        self.solver = solver
        self.problem_kwargs = problem_kwargs or {}
        self.on_result = on_result
        self.results = []
        self.solve_kwargs = {}

        self.solver_grid = []
        for p in [solver_params]:
            items = sorted(p.items())
            keys, values = zip(*items)
            for v in product(*values):
                params = dict(zip(keys, v))
                self.solver_grid.append(params)

        self.problem_grid = []
        if problem_params:
            for p in [problem_params]:
                items = sorted(p.items())
                keys, values = zip(*items)
                for v in product(*values):
                    params = dict(zip(keys, v))
                    self.problem_grid.append(params)

    def solve(self, **params):
        """
        :param params:
        :return:
        """
        problem = self.problem(**self.problem_kwargs)
        solver = self.solver(**params)

        solver.solve(problem, **self.solve_kwargs)
        self.results.append({"params": params, "best_f": solver.best_f,
                             "best_x": solver.best_x})
        if self.on_result is not None:
            self.on_result(problem, solver)

    def run(self, **kwargs):
        """
        Runs grid search
        :return: list of result dicts
        """
        self.solve_kwargs = kwargs
        for options in self.solver_grid:
            self.solve(**options)
        return self.results


if __name__ == '__main__':
    from metku.optimization.benchmarks import quadratic_problem
    from metku.optimization.solvers.slp import SLP

    gs = GridSearch(quadratic_problem, SLP, {'gamma': [1e-2, 1e-3]})
    for r in gs.run(maxiter=20, x0=[2.0, 2.0]):
        print(r)
