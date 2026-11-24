"""Benchmark of the native FEM solver (not part of the test suite).

Run from the repository root:

    python benchmarks/fem_benchmark.py            # table on stdout
    python benchmarks/fem_benchmark.py --json out.json

Measures, per model, FEMModel construction (including Pydantic validation), ``solve_linear``
of ``NativeSolver`` and their total; the first call in the process ("cold") separately from
the repeated ones ("warm", median and min). The solver is dense, so the scaling rows show
how run time grows with the number of DOFs.
"""

from __future__ import annotations

import argparse
import json
import platform
import statistics
import sys
import time
from collections.abc import Callable
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from metku.framefem.interface import (  # noqa: E402
    Dof,
    Element,
    ElementKind,
    FEMModel,
    LineLoad,
    LoadCase,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)
from metku.framefem.native import NativeSolver  # noqa: E402

E = 210e9
FIXED2 = (Dof.UX, Dof.UY, Dof.RZ)


def _beam(eid: int, i: int, j: int) -> Element:
    return Element(id=eid, kind=ElementKind.BEAM, node_i=i, node_j=j, section=1, material=1)


def frame_2d(bays: int, storeys: int, bay_width: float = 6.0, height: float = 3.5) -> FEMModel:
    """Rectangular multi-bay, multi-storey 2D frame: fixed bases, floor UDL, sway loads."""
    nodes, elements = [], []

    def nid(i: int, s: int) -> int:
        return s * (bays + 1) + i

    for s in range(storeys + 1):
        for i in range(bays + 1):
            nodes.append(Node(id=nid(i, s), x=i * bay_width, y=s * height))
    eid = 0
    for s in range(storeys):
        for i in range(bays + 1):
            elements.append(_beam(eid, nid(i, s), nid(i, s + 1)))
            eid += 1
    beams = []
    for s in range(1, storeys + 1):
        for i in range(bays):
            beams.append(eid)
            elements.append(_beam(eid, nid(i, s), nid(i + 1, s)))
            eid += 1
    case = LoadCase(
        id=1,
        nodal_loads=tuple(NodalLoad(node=nid(0, s), fx=10e3) for s in range(1, storeys + 1)),
        line_loads=tuple(
            LineLoad(element=b, q_start=-20e3, q_end=-20e3, direction="y") for b in beams
        ),
    )
    supports = tuple(Support(node=nid(i, 0), fixed=FIXED2) for i in range(bays + 1))
    return FEMModel(
        nodes=tuple(nodes),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=1e-2, inertia=2e-5),),
        elements=tuple(elements),
        supports=supports,
        load_cases=(case,),
    )


def frame_3d(
    bays_x: int, bays_y: int, storeys: int, bay: float = 6.0, height: float = 3.5
) -> FEMModel:
    """Regular space frame: fixed bases, floor line loads on x-beams, sway loads."""
    nx, ny = bays_x + 1, bays_y + 1

    def nid(i: int, j: int, s: int) -> int:
        return (s * ny + j) * nx + i

    nodes = [
        Node(id=nid(i, j, s), x=i * bay, y=j * bay, z=s * height)
        for s in range(storeys + 1)
        for j in range(ny)
        for i in range(nx)
    ]
    elements, xbeams, eid = [], [], 0
    for s in range(storeys):
        for j in range(ny):
            for i in range(nx):
                elements.append(_beam(eid, nid(i, j, s), nid(i, j, s + 1)))
                eid += 1
    for s in range(1, storeys + 1):
        for j in range(ny):
            for i in range(bays_x):
                xbeams.append(eid)
                elements.append(_beam(eid, nid(i, j, s), nid(i + 1, j, s)))
                eid += 1
        for j in range(bays_y):
            for i in range(nx):
                elements.append(_beam(eid, nid(i, j, s), nid(i, j + 1, s)))
                eid += 1
    case = LoadCase(
        id=1,
        nodal_loads=tuple(
            NodalLoad(node=nid(0, 0, s), fx=10e3, fy=5e3) for s in range(1, storeys + 1)
        ),
        line_loads=tuple(
            LineLoad(element=b, q_start=-20e3, q_end=-20e3, direction="z") for b in xbeams
        ),
    )
    supports = tuple(
        Support(node=nid(i, j, 0), fixed=tuple(Dof)) for j in range(ny) for i in range(nx)
    )
    return FEMModel(
        nodes=tuple(nodes),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=1e-2, inertia=2e-5, inertia_y=8e-6, torsion_constant=3e-5),),
        elements=tuple(elements),
        supports=supports,
        load_cases=(case,),
    )


def portal_3d() -> FEMModel:
    """Two columns and a beam in 3D (an x-z portal in 3D space)."""
    nodes = (
        Node(id=0, x=0, y=0, z=0),
        Node(id=1, x=0, y=0, z=4),
        Node(id=2, x=6, y=0, z=4),
        Node(id=3, x=6, y=0, z=0),
    )
    case = LoadCase(
        id=1,
        nodal_loads=(NodalLoad(node=1, fx=10e3, fy=2e3),),
        line_loads=(LineLoad(element=1, q_start=-20e3, q_end=-20e3, direction="z"),),
    )
    return FEMModel(
        nodes=nodes,
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=1e-2, inertia=2e-5, inertia_y=8e-6, torsion_constant=3e-5),),
        elements=(_beam(0, 0, 1), _beam(1, 1, 2), _beam(2, 3, 2)),
        supports=(Support(node=0, fixed=tuple(Dof)), Support(node=3, fixed=tuple(Dof))),
        load_cases=(case,),
    )


CASES: list[tuple[str, Callable[[], FEMModel]]] = [
    ("2D portal (3 elements)", lambda: frame_2d(1, 1)),
    ("3D portal (3 elements)", portal_3d),
    ("2D frame 5 bays x 10 storeys", lambda: frame_2d(5, 10)),
    ("2D frame 10 bays x 10 storeys", lambda: frame_2d(10, 10)),
    ("2D frame 20 bays x 10 storeys", lambda: frame_2d(20, 10)),
    ("3D frame 3x3 bays x 4 storeys", lambda: frame_3d(3, 3, 4)),
    ("3D frame 5x5 bays x 6 storeys", lambda: frame_3d(5, 5, 6)),
]


def time_once(build: Callable[[], FEMModel], solver: NativeSolver) -> tuple[float, float, FEMModel]:
    t0 = time.perf_counter()
    model = build()
    t1 = time.perf_counter()
    solver.solve_linear(model)
    t2 = time.perf_counter()
    return t1 - t0, t2 - t1, model


def benchmark(name: str, build: Callable[[], FEMModel], budget: float, max_reps: int) -> dict:
    solver = NativeSolver()
    # cold = the first call of this model type in the process (includes lazy imports/caches)
    cold_build, cold_solve, model = time_once(build, solver)
    builds, solves = [], []
    start = time.perf_counter()
    reps = 0
    while reps < max_reps and (reps < 5 or time.perf_counter() - start < budget):
        b, s, _ = time_once(build, solver)
        builds.append(b)
        solves.append(s)
        reps += 1
    totals = [b + s for b, s in zip(builds, solves, strict=True)]
    ndof = (3 if model.dimension == 2 else 6) * len(model.nodes)
    ms = 1e3
    return {
        "case": name,
        "dim": model.dimension,
        "elements": len(model.elements),
        "nodes": len(model.nodes),
        "dofs": ndof,
        "reps": reps,
        "cold_ms": {
            "build": cold_build * ms,
            "solve": cold_solve * ms,
            "total": (cold_build + cold_solve) * ms,
        },
        "median_ms": {
            "build": statistics.median(builds) * ms,
            "solve": statistics.median(solves) * ms,
            "total": statistics.median(totals) * ms,
        },
        "min_ms": {"build": min(builds) * ms, "solve": min(solves) * ms, "total": min(totals) * ms},
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--budget", type=float, default=3.0, help="seconds of repetitions per case")
    parser.add_argument("--max-reps", type=int, default=1000)
    parser.add_argument("--json", type=Path, help="also write the results as JSON")
    args = parser.parse_args()
    import numpy as np
    import pydantic
    import scipy

    print(f"python {platform.python_version()} on {platform.platform()}, {platform.processor()}")
    print(f"numpy {np.__version__}, scipy {scipy.__version__}, pydantic {pydantic.__version__}\n")
    header = (
        f"{'case':34s} {'el':>4s} {'dof':>5s} {'reps':>5s} | "
        f"{'cold build':>10s} {'cold solve':>10s} | "
        f"{'build med':>9s} {'build min':>9s} {'solve med':>9s} {'solve min':>9s} "
        f"{'total med':>9s} {'total min':>9s}   [ms]"
    )
    print(header)
    print("-" * len(header))
    rows = []
    for name, build in CASES:
        r = benchmark(name, build, args.budget, args.max_reps)
        rows.append(r)
        print(
            f"{name:34s} {r['elements']:4d} {r['dofs']:5d} {r['reps']:5d} | "
            f"{r['cold_ms']['build']:10.2f} {r['cold_ms']['solve']:10.2f} | "
            f"{r['median_ms']['build']:9.3f} {r['min_ms']['build']:9.3f} "
            f"{r['median_ms']['solve']:9.3f} {r['min_ms']['solve']:9.3f} "
            f"{r['median_ms']['total']:9.3f} {r['min_ms']['total']:9.3f}"
        )
    if args.json:
        args.json.write_text(json.dumps(rows, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
