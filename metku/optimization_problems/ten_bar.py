# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
"""Classic 10-bar planar truss (continuous areas) for testing optimization solvers.

Reference: Haftka & Gurdal, "Elements of Structural Optimization", 3rd ed., Sec. 6.3
(also Schmit & Farshi 1974). Imperial units: bays 360 in, E = 1e4 ksi, rho = 0.1 lb/in^3, 100 kip
downward at nodes 2 and 4, |sigma| <= 25 ksi, |u| <= 2 in, 0.1 <= A <= 40 in^2. Published
continuous optimum W = 5060.85 lb.

Two interchangeable analysis backends build the same :class:`TenBarModel`:

* ``"framefem"`` - ``NativeSolver`` truss elements, no framework in the loop;
* ``"raami"`` - a :class:`RaamiTrussAdapter` around a ``raami.SimpleTruss`` (raami is unit
  agnostic; mm/N/MPa are read as in/kip/ksi).

The model exposes plain callables (weight, smooth stress and displacement constraints), and
:meth:`TenBarModel.problem` wraps them into an ``OptimizationProblem`` for any solver.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np

NODES = [(720, 360), (720, 0), (360, 360), (360, 0), (0, 360), (0, 0)]
ELEMENTS = [(5, 3), (3, 1), (6, 4), (4, 2), (3, 4), (1, 2), (5, 4), (6, 3), (3, 2), (4, 1)]
RHO = 0.1
E_MODULUS = 1e4
LOAD = 100.0
STRESS_LIMIT = 25.0
DISPLACEMENT_LIMIT = 2.0
A_MIN, A_MAX = 0.1, 40.0
PUBLISHED_AREAS = (30.52, 0.1, 23.20, 15.22, 0.1, 0.551, 7.457, 21.04, 21.53, 0.1)
PUBLISHED_WEIGHT = 5060.85
LENGTHS = np.array([np.hypot(NODES[a - 1][0] - NODES[b - 1][0], NODES[a - 1][1] - NODES[b - 1][1])
                    for a, b in ELEMENTS])


def framefem_analysis() -> Callable[[Sequence[float]], tuple[np.ndarray, np.ndarray]]:
    """``analyse(areas) -> (stress [ksi], uy of nodes 1-4 [in])`` with the native FEM solver."""
    from metku.framefem.interface import (Dof, Element, FEMModel, LoadCase, Material,
                                          NodalLoad, Node, Section, Support)
    from metku.framefem.native import NativeSolver

    def analyse(areas):
        model = FEMModel(
            nodes=tuple(Node(id=k, x=x, y=y) for k, (x, y) in enumerate(NODES)),
            materials=(Material(id=1, youngs_modulus=E_MODULUS),),
            sections=tuple(Section(id=k, area=float(a)) for k, a in enumerate(areas)),
            elements=tuple(Element(id=k, kind="truss", node_i=a - 1, node_j=b - 1, section=k,
                                   material=1) for k, (a, b) in enumerate(ELEMENTS)),
            supports=tuple(Support(node=n, fixed=(Dof.UX, Dof.UY)) for n in (4, 5)),
            load_cases=(LoadCase(id=1, nodal_loads=(NodalLoad(node=1, fy=-LOAD),
                                                    NodalLoad(node=3, fy=-LOAD))),),
        )
        res = NativeSolver().solve_linear(model)[1]
        stress = np.array([res.member_forces[k].N[0] / a for k, a in enumerate(areas)])
        uy = np.array([res.displacements[k].uy for k in range(4)])
        return stress, uy

    return analyse


class RaamiTrussAdapter:
    """Turns a raami truss with one area variable per member into ``analyse(areas)``.

    The truss must have one member per area, each with its own section object; the areas are
    written to ``member.cross_section.A`` and the truss is re-analysed (``calculate``). Stress
    is member axial force over area; ``monitored_nodes`` give the vertical displacements.
    """

    def __init__(self, truss, monitored_nodes: Sequence[int]) -> None:
        self.truss = truss
        self.members = list(truss.members.values())
        self.monitored_nodes = list(monitored_nodes)

    def __call__(self, areas):
        for member, area in zip(self.members, areas):
            member.cross_section.A = float(area)
        self.truss.calculate(support_method="REM", design=False)
        forces = np.array([m.nodal_forces[0]["N"][0] for m in self.members])
        stress = forces / np.asarray(areas, dtype=float)
        uy = np.array([self.truss.nodes[i].fem_node.u[0][1] for i in self.monitored_nodes])
        return stress, uy


def raami_analysis() -> RaamiTrussAdapter:
    """The 10-bar truss as a ``raami.SimpleTruss`` (unit-agnostic raami: in/kip/ksi)."""
    from metku.materials.base import Material
    from metku.raami.frame_loads import PointLoad
    from metku.raami.frame_supports import XYHingedSupport
    from metku.raami.raami_simple_truss import SimpleTruss

    material = Material(E=E_MODULUS, rho=RHO, nu=0.3)

    class BarSection:
        """Generic section: area only (raami optimization sections are duck typed)."""

        def __init__(self, area):
            self.A = area
            self.material = material
            self.I = np.zeros(2)
            self.Iy = 0.0
            self.density = RHO

        @property
        def E(self):
            return self.material.young

    nodes = [[float(x), float(y)] for x, y in NODES]
    members = [[a - 1, b - 1] for a, b in ELEMENTS]
    truss = SimpleTruss(nodes, members, [BarSection(10.0) for _ in members], name="10-bar truss")
    truss.add(PointLoad(truss.nodes[1], [0, -LOAD, 0]))
    truss.add(PointLoad(truss.nodes[3], [0, -LOAD, 0]))
    truss.add(XYHingedSupport(truss.nodes[4]))
    truss.add(XYHingedSupport(truss.nodes[5]))
    truss.generate_fem()
    return RaamiTrussAdapter(truss, monitored_nodes=range(4))


@dataclass(slots=True)
class TenBarModel:
    """Weight and smooth constraints of the 10-bar truss on top of an analysis backend.

    Every distinct design is analysed once (the 28 constraints share the analysis).
    ``n_analyses`` counts the real FEM analyses.
    """

    analyse: Callable[[Sequence[float]], tuple[np.ndarray, np.ndarray]]
    n_analyses: int = 0
    _cache: dict = field(default_factory=dict)

    @classmethod
    def create(cls, backend: str = "framefem") -> TenBarModel:
        if backend == "framefem":
            return cls(framefem_analysis())
        if backend == "raami":
            return cls(raami_analysis())
        raise ValueError(f"unknown backend {backend!r}")

    def response(self, areas) -> tuple[np.ndarray, np.ndarray]:
        key = tuple(float(a) for a in areas)
        hit = self._cache.get(key)
        if hit is None:
            if len(self._cache) > 4096:
                self._cache.clear()
            self.n_analyses += 1
            hit = self._cache[key] = self.analyse(key)
        return hit

    @staticmethod
    def weight(areas) -> float:
        return RHO * float(np.dot(areas, LENGTHS))

    def constraint_values(self, areas) -> np.ndarray:
        """``g <= 0`` values: stress +- (10 x 2) then vertical displacement +- (4 x 2)."""
        stress, uy = self.response(areas)
        return np.concatenate(((stress - STRESS_LIMIT), (-stress - STRESS_LIMIT),
                               (uy - DISPLACEMENT_LIMIT), (-uy - DISPLACEMENT_LIMIT)))

    def max_violation(self, areas) -> float:
        return float(max(0.0, np.max(self.constraint_values(areas))))

    def active_constraints(self, areas, tol: float = 1e-2) -> list[str]:
        """Names of the constraints within ``tol`` (relative to their limit) of being active."""
        g = self.constraint_values(areas)
        limits = np.concatenate((np.full(20, STRESS_LIMIT), np.full(8, DISPLACEMENT_LIMIT)))
        names = ([f"stress{i + 1}+" for i in range(10)] + [f"stress{i + 1}-" for i in range(10)]
                 + [f"uy{i + 1}+" for i in range(4)] + [f"uy{i + 1}-" for i in range(4)])
        return [n for n, v, lim in zip(names, g, limits) if v > -tol * lim]

    def problem(self, x0: float = 10.0):
        """``OptimizationProblem`` with the absolute-value limits as pairs of smooth rows."""
        from metku.optimization.constraints import NonLinearConstraint
        from metku.optimization.objective import ObjectiveFunction
        from metku.optimization.structopt import OptimizationProblem
        from metku.optimization.variables import Variable

        p = OptimizationProblem("ten-bar")
        for i in range(10):
            p.add(Variable(f"A{i + 1}", lb=A_MIN, ub=A_MAX, value=x0))
        p.add(ObjectiveFunction("W", self.weight))
        names = ([f"stress{i + 1}+" for i in range(10)] + [f"stress{i + 1}-" for i in range(10)]
                 + [f"uy{i + 1}+" for i in range(4)] + [f"uy{i + 1}-" for i in range(4)])
        for j, name in enumerate(names):
            p.add(NonLinearConstraint((lambda j: lambda x: self.constraint_values(x)[j])(j), "<",
                                      name))
        return p
