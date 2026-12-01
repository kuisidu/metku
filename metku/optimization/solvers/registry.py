"""Solver registry: pick a solver by name or class, with typed options.

>>> solver = get_solver("slp", move_limits=(0.1, 0.1))
>>> result = solver.solve(problem, x0=x0, seed=1)

Every registered solver follows the :class:`OptSolver` contract, so changing the algorithm means
changing the first argument only. Third-party solvers join with :func:`register_solver`.
"""

from __future__ import annotations

import importlib
from dataclasses import dataclass
from typing import Any

from metku.optimization.optimzation_enums import SolverName
from metku.optimization.solvers.optsolver import OptSolver


@dataclass(frozen=True, slots=True)
class SolverInfo:
    """Registry entry; ``target`` is the class or a lazy ``"module:Class"`` reference."""

    name: str
    target: type[OptSolver] | str
    description: str = ""
    discrete: bool = False  # handles integer / discrete / binary variables
    gradient_based: bool = False
    stochastic: bool = False

    @property
    def cls(self) -> type[OptSolver]:
        target = self.target
        if isinstance(target, str):
            module, _, attr = target.partition(":")
            try:
                target = getattr(importlib.import_module(module), attr)
            except ModuleNotFoundError as exc:
                raise ImportError(
                    f"solver {self.name!r} needs the optional package {exc.name!r}; install it "
                    'with: pip install "metku[experimental]"'
                ) from exc
        return target


_REGISTRY: dict[str, SolverInfo] = {}
_PKG = "metku.optimization.solvers"


def _key(name: str) -> str:
    return str(name).strip().lower()


def register_solver(
    name: str,
    target: type[OptSolver] | str,
    *,
    description: str = "",
    discrete: bool = False,
    gradient_based: bool = False,
    stochastic: bool = False,
    replace: bool = False,
) -> SolverInfo:
    """Register ``target`` (an :class:`OptSolver` subclass or ``"module:Class"``) as ``name``."""
    key = _key(name)
    if key in _REGISTRY and not replace:
        raise ValueError(f"solver {name!r} is already registered")
    if not isinstance(target, str) and not (
        isinstance(target, type) and issubclass(target, OptSolver)
    ):
        raise TypeError("target must be an OptSolver subclass or a 'module:Class' string")
    info = SolverInfo(key, target, description, discrete, gradient_based, stochastic)
    _REGISTRY[key] = info
    return info


def list_solvers() -> list[SolverInfo]:
    """All registered solvers, sorted by name."""
    return sorted(_REGISTRY.values(), key=lambda info: info.name)


def solver_info(spec: str | type[OptSolver]) -> SolverInfo:
    if isinstance(spec, type):
        for info in _REGISTRY.values():
            if info.target is spec or (isinstance(info.target, str) and info.cls is spec):
                return info
        raise KeyError(f"{spec.__name__} is not registered")
    try:
        return _REGISTRY[_key(spec)]
    except KeyError:
        raise ValueError(
            f"unknown solver {spec!r}; registered: {', '.join(sorted(_REGISTRY))}"
        ) from None


def get_solver(spec: str | SolverName | type[OptSolver] | OptSolver, **options: Any) -> OptSolver:
    """Solver instance from a registered name, an :class:`OptSolver` class or an instance.

    ``options`` are the solver's option fields (see its ``Options`` dataclass); an ``options=``
    object is passed through. An instance is returned unchanged and takes no options.
    """
    if isinstance(spec, OptSolver):
        if options:
            raise TypeError("options cannot be applied to an existing solver instance")
        return spec
    if isinstance(spec, type) and issubclass(spec, OptSolver):
        return spec(**options)
    return solver_info(spec).cls(**options)


def _register_builtin() -> None:
    reg = register_solver
    reg(
        SolverName.SLP,
        f"{_PKG}.slp:SLP",
        gradient_based=True,
        description="Sequential linear programming with move limits (scipy HiGHS)",
    )
    reg(
        SolverName.MISLP,
        f"{_PKG}.mislp:MISLP",
        gradient_based=True,
        discrete=True,
        description="Mixed-integer SLP: MILP step on the linearised problem (scipy HiGHS)",
    )
    reg(
        SolverName.GA,
        f"{_PKG}.ga:GA",
        discrete=True,
        stochastic=True,
        description="Genetic algorithm for continuous, integer and discrete variables",
    )
    reg(
        SolverName.VNS,
        f"{_PKG}.vns:VNS",
        discrete=True,
        stochastic=True,
        description="Variable neighbourhood search around any registered inner solver",
    )
    reg(
        SolverName.DISCRETE_VNS,
        f"{_PKG}.vns:DiscreteVNS",
        discrete=True,
        stochastic=True,
        description="Basic VNS (shake + local search) for integer and discrete variables",
    )
    reg(SolverName.SLSQP, f"{_PKG}.slsqp:SLSQP", gradient_based=True, description="scipy SLSQP")
    reg(SolverName.COBYLA, f"{_PKG}.slsqp:COBYLA", description="scipy COBYLA (derivative free)")
    reg(
        SolverName.TRUST_CONSTR,
        f"{_PKG}.trust_region:TrustRegionConstr",
        gradient_based=True,
        description="scipy trust-constr",
    )


_register_builtin()
