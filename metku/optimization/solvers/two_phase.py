# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
import numpy as np


from metku.optimization.solvers.optsolver import OptSolver
from metku.optimization.variables import Variable
from metku.optimization.optimzation_enums import ProblemType

"""
phase 1:
- continuous / discrete variables

phase 2:
- discrete / index variables

TwoPhase(solver1, solver2, limits=(1, 3), var_type1='', var_type2="", maxiter1=100, maxiter2=100)

fopt, xopt = solver.solve(problem, x0=x0, maxiter=100, verb=True, log=True)

"""

class TwoPhase:


    def __init__(self, solver1, solver2, limits=(1, 3),
                 var_type1=ProblemType.CONTINUOUS, var_type2=ProblemType.DISCRETE,
                 maxiter1=None, maxiter2=None):
        super().__init__()

        if not isinstance(solver1, OptSolver)\
                and isinstance(solver2, OptSolver):
            raise ValueError("Solvers must be 'OptSolver' class solvers!")

        self.solver1 = solver1
        self.solver2 = solver2
        self.limits = np.asarray(limits)
        self.var_type1 = ProblemType(str(var_type1).lower())
        self.var_type2 = ProblemType(str(var_type2).lower())
        self.maxiter1 = maxiter1
        self.maxiter2 = maxiter2

        self.problem = None

    def discretize(self):
        """
        Discretizes relaxed problem
        :return:
        """
        # Continuous solution
        best_x = self.solver1.X
        # Initialize problem as discrete problem
        self.problem.__init__(prob_type=self.var_type2)
        for i, var in enumerate(self.problem.vars):
            # if isinstance(var, DiscreteVariable):
            #     pass
            if type(var) is Variable:
                pass
            else:
                values = np.asarray(var.values)
                idx = np.argmin((values - best_x[i])**2)
                var.substitute(var.values[idx])
                ll, ul = self.limits
                lb = max(0, idx - ll)
                ub = min(len(values), idx + ul)
                var.__init__(var.name, var.values[lb:ub], var.target)
            
    def solve(self, problem, **kwargs):
        """
        Solves given problem
        :param problem:
        :param kwargs:
        :return:
        """
        self.problem = problem
        if problem.prob_type != self.var_type1:
            problem.__init__(prob_type=self.var_type1)
        print(f"Solving first phase using {type(self.solver1).__name__}")
        if self.maxiter1 is not None:
            kwargs['maxiter'] = self.maxiter1
        self.solver1.solve(problem, **kwargs)
        self.discretize()
        print(f"Discretizing first phase solution using {type(self.solver2).__name__}")
        x0 = [var.lb for var in self.problem.vars]
        kwargs['x0'] = x0
        if self.maxiter2 is not None:
            kwargs['maxiter'] = self.maxiter2
        xopt, fopt = self.solver2.solve(problem, **kwargs)
            
        return xopt, fopt


if __name__ == '__main__':
    from metku.optimization.benchmarks import quadratic_problem
    from metku.optimization.solvers.slp import SLP

    problem = quadratic_problem()
    solver = SLP(move_limits=[0.5, 0.5])
    solver.solve(problem, x0=[2.0, 2.0], maxiter=30)
    print(solver.best_f, solver.best_x)