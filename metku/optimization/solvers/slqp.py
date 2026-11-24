# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""
Sequential programming with quadratic objective function.

At each iteration, the problem

min grad f(x_k)'*(x-xk) + 0.5*||x-x_k||**2
such that grad g_j(x_k)'*(x-xk) + g_j(x_k) <= 0

is solved with scipy's SLSQP.
"""
import numpy as np
import scipy.optimize as sciop

from metku.optimization.solvers.optsolver import OptSolver


class SLQP(OptSolver):

    def __init__(self):
        super().__init__()

    def take_action(self):
        """Solves the quadratic subproblem at X and returns the step."""
        A, B, df, fx = self.problem.linearize(self.X)
        x_k = np.asarray(self.X, dtype=float)

        def qp_fun(x):
            return 0.5 * (x - x_k).dot(x - x_k) + df.dot(x - x_k)

        def qp_jac(x):
            return (x - x_k) + df

        # linearized constraints A x <= B
        qp_con = {"type": "ineq", "fun": lambda x: B - A.dot(x), "jac": lambda x: -A}
        x_bnd = [(var.lb, var.ub) for var in self.problem.vars]

        qp_res = sciop.minimize(qp_fun, x_k, jac=qp_jac, method="SLSQP",
                                constraints=qp_con, bounds=x_bnd)
        return qp_res.x - x_k

    def step(self, action):
        self.X += action
        for i in range(len(self.X)):
            self.X[i] = np.clip(self.X[i], self.problem.vars[i].lb,
                                self.problem.vars[i].ub)

        self.problem.substitute_variables(self.X)

        return self.X.copy(), 1, False, 'INFO'


if __name__ == '__main__':
    from metku.optimization.benchmarks import quadratic_problem

    problem = quadratic_problem()
    solver = SLQP()
    solver.solve(problem, x0=[2.0, 2.0], maxiter=20)
    print(solver.best_f, solver.best_x)
