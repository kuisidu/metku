"""Demo scripts in ``examples/`` must keep running headless against the checked-out code.

The long ten-bar studies (``ten_bar_*.py``: minutes each) are not run here; see the verification
matrix (``docs/refactoring/17-wp-verification-matrix.md``) for their manual commands.
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples"

FAST = [
    ("demo_portal_frame.py", ["--no-plot"]),
    ("demo_portal_truss_frame.py", ["--no-plot"]),
    ("demo_result_visualizer.py", ["--no-open", "--out", "results.html"]),
    ("demo_result_visualizer_3d.py", ["--no-open", "--out", "results_3d.html"]),
    ("section_drawing_demo.py", ["--no-show", "--save", "sections.png"]),
]


@pytest.mark.parametrize("script,args", FAST, ids=[s for s, _ in FAST])
def test_example_runs_headless(script, args, tmp_path):
    # Run from a scratch directory so outputs never land in the repository; the checkout is
    # put first on PYTHONPATH so that a stale installed copy cannot be picked up.
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONPATH": str(ROOT)}
    proc = subprocess.run([sys.executable, str(EXAMPLES / script), *args], cwd=tmp_path, env=env,
                          capture_output=True, text=True, timeout=300)  # fmt: skip
    assert proc.returncode == 0, proc.stderr[-3000:]
