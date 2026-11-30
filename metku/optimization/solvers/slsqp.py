# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
import time

import numpy as np
from scipy.optimize import Bounds, minimize

from metku.optimization.solvers.optsolver import OptSolver


class SLSQP(OptSolver):

    def __init__(self):
        super().__init__()

    def calc_constraints(self, x=None):
        """
        Calculates constraint values and saves them to numpy array

        Parameters:
        ------------
        :param x: (Optional, default: self.X) Point where constraint values are calculated

        """
        constr_vals = []
        if x is None:
            x = self.X
        # Calculate constraints
        self.constr_vals = self.problem.eval_cons(x)

    def _create_eqcons(self):
        """ Creates a list of equality constraints

        :return: constraints
        """
        eqcons = []

        for con in self.problem.cons:
            if con.type == "=":
                eqcons.append(con)

        return eqcons

    def _create_ieqcons(self):
        """ Creates a list of inequality constraints

        :return: list of equality constraint functions
        """
        ieqcons = []

        for con in self.problem.cons:
            if con.type == "<" or con.type == "<=":
                ieqcons.append(con.neg_call)
            elif con.type == ">" or con.type == ">=":
                ieqcons.append(con)

        return ieqcons

    def _create_bounds(self):
        """ Creates a list of optimization variables' bounds

        :return: list of boundaries (lb, ub)
        """
        bounds = []
        for var in self.problem.vars:
            bound = (var.lb, var.ub)
            bounds.append(bound)

        return bounds

    def _solve(self, problem, x0=None, maxiter=-1, maxtime=-1, verb=False, **_ignored):
        """
        Solves given problem

        :param problem: problem to be solved
        :param maxiter: number of maximum iterations (default 200)
        :param x0: initial guess

        :return: fopt, xopt
        """        
        
        maxiter = maxiter if maxiter > 0 else 200
        self.verb = verb
        self.problem = problem
        self.maxiter = maxiter
        bounds = self._create_bounds()
        eqcons = self._create_eqcons()
        ieqcons = self._create_ieqcons()
        
        x0 = self.initial_point(x0)
        problem.substitute_variables(x0)
        """
            'eps' is the step length in numerical differentiation
        """
        if verb == True:
            iprint = 2
        else:
            iprint = 1
        
        options = {'maxiter': maxiter,
                   'disp': verb,                   
                   'iprint': iprint,
                   'eps': 1e-6,
                   'ftol': 1e-5}

        constraints = []

        for eqcon in eqcons:
            con = {'type': 'eq', 'fun': eqcon}
            constraints.append(con)

        for ineqcon in ieqcons:
            con = {'type': 'ineq', 'fun': ineqcon}
            constraints.append(con)

        self.start = time.time()        
        out = minimize(self.problem.obj,
                       x0,
                       method='slsqp',
                       jac=self.problem.grad,
                       tol=1e-5,
                       bounds=bounds,
                       constraints=constraints,
                       options=options,
                       callback=None,
                       )

        #print(out)

        #print(self.calc_constraints(out.x))
        self.result = out
        self.best_x = out.x
        self.best_f = out.fun
        self.X = out.x
        self.n_iter = int(out.nit)
        return self.best_f, self.best_x

    def callback(self, xk, iterations=[]):
        i = len(iterations)
        iterations.append(1)
        if self.verb:
            fval = self.problem.obj(xk)
            self.calc_constraints(xk)
            end = time.time()
            print(f'\r Iteration {i + 1} / {self.maxiter}: Obj: {fval} Feasible: {self.problem.feasible} ' \
                f'max g: {max(self.constr_vals):.4f}')
            print(f"Iteration took: {end - self.start :.2f} s")
            self.start = end

    def feasibility_stop(self, xk):
        
        self.problem.substitute_variables(xk)
        is_feasible = self.problem.feasible        
        return is_feasible
        
        #self.calc_constraints(xk)
        
class COBYLA(SLSQP):

    def _solve(self, problem, x0=None, maxiter=-1, maxtime=-1, **_ignored):
        """
        Solves given problem

        :param problem: problem to be solved
        :param maxiter: number of maximum iterations (default 100)
        :param x0: initial guess

        :return: fopt, xopt
        """

        maxiter = maxiter if maxiter > 0 else 100
        self.problem = problem
        eqcons = self._create_eqcons()
        ieqcons = self._create_ieqcons()

        x0 = self.initial_point(x0)

        lb, ub = problem.xlb().astype(float), problem.xub().astype(float)
        maxiter = max(maxiter, problem.nvars() + 2)  # COBYLA's minimum; counts evaluations
        options = {'maxiter': maxiter,
                   'disp': False,
                   'rhobeg': float(min(1e2, 0.1 * np.min(ub - lb)))}

        constraints = []

        for eqcon in eqcons:
            con = {'type': 'eq', 'fun': eqcon}
            constraints.append(con)

        for ineqcon in ieqcons:
            con = {'type': 'ineq', 'fun': ineqcon}
            constraints.append(con)

        out = minimize(self.problem.obj,
                       x0,
                       method='COBYLA',
                       bounds=Bounds(lb, ub),
                       constraints=constraints,
                       options=options)
        self.result = out
        self.best_x = out.x
        self.best_f = out.fun
        self.X = out.x
        self.n_iter = int(out.nfev)
        self.feasible = bool(out.success)
        return self.best_f, self.best_x


if __name__ == '__main__':
    from metku.optimization.benchmarks import quadratic_problem

    problem = quadratic_problem()
    solver = SLSQP()
    solver.solve(problem, maxiter=10)
    print(solver.best_f, solver.best_x)
