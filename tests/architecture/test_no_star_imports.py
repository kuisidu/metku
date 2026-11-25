"""No ``from x import *`` in metku, except the shrinking allowlist below.

The allowlist maps file -> number of star imports it still contains. It may only
shrink: new star imports fail, and entries that are cleaned up must be removed
(the test fails on stale entries so the list cannot rot).
Removal is done by WP-22 (modern-Python pass), by the deletion of
frame2d/truss2d (WP-14) and by the move of optimization_problems (WP-15).
"""

from __future__ import annotations

import ast

from _helpers import REPO_ROOT

PACKAGE = REPO_ROOT / "metku"

ALLOWED = {
    "metku/design/__init__.py": 2,
    "metku/eurocodes/gen1/en1993/__init__.py": 5,
    "metku/eurocodes/gen1/en1995/en1995_1_1.py": 2,
    "metku/examples/beam.py": 1,
    "metku/examples/beam_optimization.py": 1,
    "metku/examples/example_raami.py": 1,
    "metku/examples/frame_optimization.py": 2,
    "metku/examples/mathematical_optimization.py": 1,
    "metku/examples/threebartruss_optimization.py": 1,
    "metku/examples/trussed_frame.py": 2,
    "metku/frame2d/__init__.py": 1,
    "metku/frame2d/frame.py": 3,
    "metku/frame2d/frame2d.py": 1,
    "metku/frame2d/geometry.py": 1,
    "metku/frame2d/member.py": 5,
    "metku/frame2d/test_frame2d.py": 1,
    "metku/optimization_problems/benchmarks/24m_truss.py": 2,
    "metku/optimization_problems/benchmarks/benchmark_trusses.py": 3,
    "metku/optimization_problems/benchmarks/fifteen_bar_truss.py": 3,
    "metku/optimization_problems/benchmarks/fifty_two_bar_truss.py": 3,
    "metku/optimization_problems/benchmarks/simple_fifteen_bar_truss.py": 3,
    "metku/optimization_problems/benchmarks/simple_ten_bar_truss.py": 3,
    "metku/optimization_problems/benchmarks/ten_bar_truss.py": 2,
    "metku/optimization_problems/benchmarks/three_bar_truss.py": 2,
    "metku/optimization_problems/calculations/portal_frame_calculations.py": 2,
    "metku/optimization_problems/calculations/truss_calculations.py": 2,
    "metku/optimization_problems/problems/column_calculations.py": 2,
    "metku/optimization_problems/problems/column_calculations_KM.py": 2,
    "metku/optimization_problems/problems/end_plate_cost.py": 5,
    "metku/optimization_problems/problems/structural_problem.py": 1,
    "metku/optimization_problems/problems/truss.py": 1,
    "metku/optimization_problems/problems/wi_column.py": 4,
    "metku/optimization_problems/results/renderer.py": 2,
    "metku/optimization_problems/results/result_creator.py": 2,
    "metku/optimization_problems/results/result_exporter.py": 2,
    "metku/optimization_problems/results/result_plotter.py": 1,
    "metku/optimization_problems/to_csv.py": 2,
    "metku/profiles/steel/__init__.py": 1,
    "metku/sections/steel/__init__.py": 6,
    "metku/sections/timber/timber_section.py": 1,
    "metku/structures/timber/timber_member.py": 1,
    "metku/truss2d/__init__.py": 1,
    "metku/truss2d/truss2d.py": 1,
}


def _count_star_imports() -> dict[str, int]:
    found: dict[str, int] = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        n = sum(
            1
            for node in ast.walk(tree)
            if isinstance(node, ast.ImportFrom) and any(a.name == "*" for a in node.names)
        )
        if n:
            found[path.relative_to(REPO_ROOT).as_posix()] = n
    return found


def test_no_new_star_imports():
    found = _count_star_imports()
    new = {f: n for f, n in found.items() if n > ALLOWED.get(f, 0)}
    assert not new, f"new `import *` (not allowed, fix the import): {new}"


def test_allowlist_has_no_stale_entries():
    found = _count_star_imports()
    stale = {f: n for f, n in ALLOWED.items() if found.get(f, 0) < n}
    assert not stale, f"cleaned up; lower or remove these allowlist entries: {stale}"
