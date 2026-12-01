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

A :class:`TenBarConfig` selects the data set: ``IMPERIAL`` (above, default) or ``THESIS_SI``
(Huusko's master's thesis, Sec. 5.1: mm / N / MPa / kg, normalised constraints
``|N|/(fy A) - 1 <= 0`` and ``|u|/u_max - 1 <= 0`` on both displacement components of every
free node, catalogue areas of Table A.1).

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
LENGTHS = np.array(
    [
        np.hypot(NODES[a - 1][0] - NODES[b - 1][0], NODES[a - 1][1] - NODES[b - 1][1])
        for a, b in ELEMENTS
    ]
)


@dataclass(frozen=True, slots=True)
class TenBarConfig:
    """Data set of the 10-bar truss. ``rho`` is the weight density (imperial) or mass density
    (SI); ``normalized`` writes the limits as ``value / limit - 1 <= 0``; ``dofs`` lists the
    displacement components of the free nodes 1-4 that are limited."""

    name: str
    bay: float
    e_modulus: float
    rho: float
    load: float
    stress_limit: float
    displacement_limit: float
    a_min: float
    a_max: float
    normalized: bool = False
    dofs: tuple[str, ...] = ("uy",)

    @property
    def nodes(self):
        b = self.bay
        return [(2 * b, b), (2 * b, 0), (b, b), (b, 0), (0, b), (0, 0)]

    @property
    def lengths(self) -> np.ndarray:
        n = self.nodes
        return np.array(
            [np.hypot(n[a - 1][0] - n[b - 1][0], n[a - 1][1] - n[b - 1][1]) for a, b in ELEMENTS]
        )

    @property
    def constraint_names(self) -> list[str]:
        names = [f"stress{i + 1}{s}" for s in "+-" for i in range(10)]
        return names + [f"{d}{i + 1}{s}" for s in "+-" for d in self.dofs for i in range(4)]


IMPERIAL = TenBarConfig("imperial", 360.0, 1e4, 0.1, 100.0, 25.0, 2.0, 0.1, 40.0)
# Fig. 5.1 of the thesis prints F = 44.537 kN and rho = 2720 kg/m^3, but its tables are the
# imperial problem (100 kip = 444.82 kN, 0.1 lb/in^3 = 2768 kg/m^3): only those values give
# u_y2 = -50.78 mm at the discrete optimum (limit 50.8) and 2489.95 kg; see
# docs/refactoring/12-thesis-ten-bar.md.
THESIS_SI = TenBarConfig(
    "thesis_si",
    9144.0,
    68950.0,
    2768e-9,
    444.82e3,
    172.23,
    50.8,
    1044.9,
    21607.5,
    normalized=True,
    dofs=("ux", "uy"),
)
# Fig. 5.1 literally (F = 44.537 kN, rho = 2720 kg/m^3): kept for documentation only, it does not
# reproduce the thesis tables (masses 1.7 % low, largest constraint value -0.90, i.e. 90 % slack).
THESIS_AS_PRINTED = TenBarConfig(
    "thesis_as_printed",
    9144.0,
    68950.0,
    2720e-9,
    44.537e3,
    172.23,
    50.8,
    1044.9,
    21607.5,
    normalized=True,
    dofs=("ux", "uy"),
)
THESIS_CATALOG = (
    1044.9,
    1161.0,
    1283.55,
    1373.85,
    1535.1,
    1689.9,
    1696.35,
    1857.6,
    1889.85,
    1993.05,
    2018.85,
    2180.1,
    2238.15,
    2289.75,
    2341.35,
    2476.8,
    2496.15,
    2502.6,
    2696.1,
    2721.9,
    2896.05,
    2960.55,
    3096.0,
    3205.65,
    3302.4,
    3702.3,
    4656.9,
    5140.65,
    7417.5,
    8707.5,
    8965.5,
    9159.0,
    9997.5,
    10320.0,
    10900.5,
    12126.0,
    12835.5,
    14190.0,
    14770.5,
    17092.5,
    19350.0,
    21607.5,
)
THESIS_X0 = 12835.5
# thesis Table 5.1: continuous SLP optimum (2487.01 kg) and the discrete optimum (2489.95 kg)
THESIS_SLP_AREAS = (
    20771.91,
    1044.9,
    14977.08,
    9809.49,
    1044.9,
    1044.9,
    5404.22,
    14688.99,
    13910.76,
    1044.9,
)
THESIS_SLP_MASS = 2487.01
THESIS_DISCRETE_AREAS = (
    21607.5,
    1044.9,
    14770.5,
    9159.0,
    1044.9,
    1044.9,
    5140.65,
    14770.5,
    14190.0,
    1044.9,
)
THESIS_DISCRETE_MASS = 2489.95


def framefem_analysis(
    config: TenBarConfig = IMPERIAL,
) -> Callable[[Sequence[float]], tuple[np.ndarray, np.ndarray]]:
    """``analyse(areas) -> (stress, displacements)`` with the native FEM solver; the
    displacements are the ``config.dofs`` components of nodes 1-4 (all ux, then all uy)."""
    from metku.framefem.interface import (
        Dof,
        Element,
        FEMModel,
        LoadCase,
        Material,
        NodalLoad,
        Node,
        Section,
        Support,
    )
    from metku.framefem.native import NativeSolver

    def analyse(areas):
        model = FEMModel(
            nodes=tuple(Node(id=k, x=x, y=y) for k, (x, y) in enumerate(config.nodes)),
            materials=(Material(id=1, youngs_modulus=config.e_modulus),),
            sections=tuple(Section(id=k, area=float(a)) for k, a in enumerate(areas)),
            elements=tuple(
                Element(id=k, kind="truss", node_i=a - 1, node_j=b - 1, section=k, material=1)
                for k, (a, b) in enumerate(ELEMENTS)
            ),
            supports=tuple(Support(node=n, fixed=(Dof.UX, Dof.UY)) for n in (4, 5)),
            load_cases=(
                LoadCase(
                    id=1,
                    nodal_loads=(
                        NodalLoad(node=1, fy=-config.load),
                        NodalLoad(node=3, fy=-config.load),
                    ),
                ),
            ),
        )
        res = NativeSolver().solve_linear(model)[1]
        stress = np.array([res.member_forces[k].N[0] / a for k, a in enumerate(areas)])
        u = np.array([getattr(res.displacements[k], d) for d in config.dofs for k in range(4)])
        return stress, u

    return analyse


class RaamiTrussAdapter:
    """Turns a raami truss with one area variable per member into ``analyse(areas)``.

    The truss must have one member per area, each with its own section object; the areas are
    written to ``member.cross_section.A`` and the truss is re-analysed (``calculate``). Stress
    is member axial force over area; ``monitored_nodes`` give the vertical displacements.
    """

    def __init__(
        self, truss, monitored_nodes: Sequence[int], dofs: Sequence[str] = ("uy",)
    ) -> None:
        self.truss = truss
        self.dofs = list(dofs)
        self.members = list(truss.members.values())
        self.monitored_nodes = list(monitored_nodes)

    def __call__(self, areas):
        for member, area in zip(self.members, areas):
            member.cross_section.A = float(area)
        self.truss.calculate(support_method="REM", design=False)
        forces = np.array([m.nodal_forces[0]["N"][0] for m in self.members])
        stress = forces / np.asarray(areas, dtype=float)
        comp = {"ux": 0, "uy": 1}
        u = np.array(
            [
                self.truss.nodes[i].fem_node.u[0][comp[d]]
                for d in self.dofs
                for i in self.monitored_nodes
            ]
        )
        return stress, u


def raami_analysis(config: TenBarConfig = IMPERIAL) -> RaamiTrussAdapter:
    """The 10-bar truss as a ``raami.SimpleTruss`` (raami is unit agnostic: the units of the
    config are used as they are)."""
    from metku.materials.base import Material
    from metku.raami.frame_loads import PointLoad
    from metku.raami.frame_supports import XYHingedSupport
    from metku.raami.raami_simple_truss import SimpleTruss

    material = Material(E=config.e_modulus, rho=config.rho, nu=0.3)

    class BarSection:
        """Generic section: area only (raami optimization sections are duck typed)."""

        def __init__(self, area):
            self.A = area
            self.material = material
            self.I = np.zeros(2)
            self.Iy = 0.0
            self.density = config.rho

        @property
        def E(self):
            return self.material.young

    nodes = [[float(x), float(y)] for x, y in config.nodes]
    members = [[a - 1, b - 1] for a, b in ELEMENTS]
    truss = SimpleTruss(nodes, members, [BarSection(10.0) for _ in members], name="10-bar truss")
    truss.add(PointLoad(truss.nodes[1], [0, -config.load, 0]))
    truss.add(PointLoad(truss.nodes[3], [0, -config.load, 0]))
    truss.add(XYHingedSupport(truss.nodes[4]))
    truss.add(XYHingedSupport(truss.nodes[5]))
    truss.generate_fem()
    return RaamiTrussAdapter(truss, monitored_nodes=range(4), dofs=config.dofs)


@dataclass(slots=True)
class TenBarModel:
    """Weight (mass) and smooth constraints of the 10-bar truss on top of an analysis backend.

    Every distinct design is analysed once (all constraint rows share the analysis).
    ``n_analyses`` counts those real FEM solves, i.e. the distinct designs; it is not the solver's
    count of requested analyses (``OptimizationResult.n_evals``, which counts repeated requests
    too and is the number to report).
    """

    analyse: Callable[[Sequence[float]], tuple[np.ndarray, np.ndarray]]
    config: TenBarConfig = IMPERIAL
    n_analyses: int = 0
    _cache: dict = field(default_factory=dict)

    @classmethod
    def create(cls, backend: str = "framefem", config: TenBarConfig = IMPERIAL) -> TenBarModel:
        if backend == "framefem":
            return cls(framefem_analysis(config), config)
        if backend == "raami":
            return cls(raami_analysis(config), config)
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

    def weight(self, areas) -> float:
        return self.config.rho * float(np.dot(areas, self.config.lengths))

    def _limits(self) -> np.ndarray:
        c = self.config
        return np.concatenate(
            (np.full(20, c.stress_limit), np.full(8 * len(c.dofs), c.displacement_limit))
        )

    def constraint_values(self, areas) -> np.ndarray:
        """``g <= 0`` values: stress +- (10 x 2) then the limited displacements +- (each dof
        of nodes 1-4); ``value / limit - 1`` when the config is normalised."""
        stress, u = self.response(areas)
        g = np.concatenate((stress, -stress, u, -u))
        limits = self._limits()
        return g / limits - 1.0 if self.config.normalized else g - limits

    def max_violation(self, areas) -> float:
        return float(max(0.0, np.max(self.constraint_values(areas))))

    def active_constraints(self, areas, tol: float = 1e-2) -> list[str]:
        """Names of the constraints within ``tol`` (relative to their limit) of being active."""
        g = self.constraint_values(areas)
        scale = 1.0 if self.config.normalized else self._limits()
        return [
            n
            for n, v, lim in zip(self.config.constraint_names, g, np.broadcast_to(scale, g.shape))
            if v > -tol * lim
        ]

    def problem(self, x0: float = 10.0, catalog: Sequence[float] | None = None):
        """``OptimizationProblem`` with the absolute-value limits as pairs of smooth rows;
        ``catalog`` makes the areas discrete variables (e.g. ``THESIS_CATALOG``)."""
        from metku.optimization.constraints import NonLinearConstraint
        from metku.optimization.objective import ObjectiveFunction
        from metku.optimization.structopt import OptimizationProblem
        from metku.optimization.variables import DiscreteVariable, Variable

        c = self.config
        p = OptimizationProblem("ten-bar")
        for i in range(10):
            if catalog is None:
                p.add(Variable(f"A{i + 1}", lb=c.a_min, ub=c.a_max, value=x0))
            else:
                p.add(DiscreteVariable(f"A{i + 1}", values=list(catalog), value=x0))
        p.add(ObjectiveFunction("W", self.weight))
        for j, name in enumerate(c.constraint_names):
            p.add(
                NonLinearConstraint(
                    (lambda j: lambda x: self.constraint_values(x)[j])(j), "<", name
                )
            )
        return p


START_KINDS = ("uniform", "loguniform", "catalogue", "mix", "upper")


def start_points(
    kind: str, n: int, model: TenBarModel, seed: int = 0, catalog: Sequence[float] = THESIS_CATALOG
) -> np.ndarray:
    """``(n, 10)`` seeded random start designs for multi-start studies.

    * ``uniform`` / ``loguniform`` - every area independently within ``[a_min, a_max]``;
    * ``catalogue`` - every area a random value of ``catalog``;
    * ``mix`` - even rows feasible by construction (a uniform draw scaled up by the smallest
      common factor that satisfies all constraints), odd rows infeasible (uniform in
      ``[a_min, 0.2 a_max]``, redrawn until a constraint is violated);
    * ``upper`` - uniform in ``[0.1, 1] a_max`` (heavy designs).
    """
    c = model.config
    rng = np.random.default_rng(seed)
    if kind == "uniform":
        return rng.uniform(c.a_min, c.a_max, (n, 10))
    if kind == "loguniform":
        return np.exp(rng.uniform(np.log(c.a_min), np.log(c.a_max), (n, 10)))
    if kind == "catalogue":
        return rng.choice(np.asarray(catalog, dtype=float), (n, 10))
    if kind == "upper":
        return rng.uniform(0.1 * c.a_max, c.a_max, (n, 10))
    if kind != "mix":
        raise ValueError(f"unknown start kind {kind!r}; choose from {START_KINDS}")
    tol = 1e-4
    out = np.empty((n, 10))
    for i in range(n):
        while True:
            if i % 2 == 0:
                x = rng.uniform(c.a_min, 0.5 * c.a_max, 10)
                s_hi = c.a_max / x.max()
                if model.max_violation(x * s_hi) > 0.0:
                    continue
                lo, hi = 0.0, s_hi
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    lo, hi = (lo, mid) if model.max_violation(x * mid) <= 0.0 else (mid, hi)
                x = np.clip(x * hi, c.a_min, c.a_max)
            else:
                x = rng.uniform(c.a_min, 0.2 * c.a_max, 10)
            if (model.max_violation(x) <= tol) == (i % 2 == 0):
                break
        out[i] = x
    return out
