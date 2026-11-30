"""Optimization solvers.

Every solver is an :class:`OptSolver` with the contract ``solve(problem, ...) ->
OptimizationResult``; ``get_solver`` picks one by name or class (see ``registry``). SLP, MISLP,
GA, VNS and the scipy wrappers need no optional package. Solvers that need one (deap: PSO;
treelib: BnB; gurobi: LP backends; ortools: LP/MILP) are imported on first use, so
``import metku.optimization.solvers`` works in a core install. Using one of them without its
package raises an ImportError naming the extra (``pip install "metku[experimental]"``).
"""

import importlib

from .optsolver import OptSolver
from .registry import SolverInfo, get_solver, list_solvers, register_solver

_SOLVERS = {
    "SLSQP": "slsqp",
    "COBYLA": "slsqp",
    "TwoPhase": "two_phase",
    "GA": "ga",
    "SLP": "slp",
    "MISLP": "mislp",
    "VNS": "vns",
    "DiscreteVNS": "vns",
    "TrustRegionConstr": "trust_region",
    "PSO": "pso",
    "BnB": "bnb",
    "MMA": "mma",
}
_OPTIONAL_PACKAGES = {"deap", "ortools", "treelib", "gurobipy", "colorama", "sympy"}

__all__ = ["OptSolver", "SolverInfo", "get_solver", "list_solvers", "register_solver",
           *_SOLVERS]


def __getattr__(name):
    module = _SOLVERS.get(name)
    if module is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    try:
        loaded = importlib.import_module(f"{__name__}.{module}")
    except ModuleNotFoundError as exc:
        if exc.name and exc.name.split(".")[0] in _OPTIONAL_PACKAGES:
            raise ImportError(
                f"{name} needs the optional package '{exc.name}'; install it with: "
                'pip install "metku[experimental]"'
            ) from exc
        raise
    return getattr(loaded, name)
