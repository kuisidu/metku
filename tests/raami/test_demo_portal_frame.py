"""Smoke test of examples/demo_portal_frame.py (single command, no hidden setup)."""

import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def test_demo_runs_with_one_command_and_prints_all_sections():
    # The demo needs the installed package (pip install -e .); the repo root on PYTHONPATH
    # stands in for it here. tests/packaging runs the demo from a real fresh-venv install.
    env = {**os.environ, "PYTHONPATH": ROOT, "MPLBACKEND": "Agg"}
    proc = subprocess.run(
        [sys.executable, os.path.join("examples", "demo_portal_frame.py"), "--no-plot"],
        cwd=ROOT, capture_output=True, text=True, timeout=300, env=env,
    )  # fmt: skip
    assert proc.returncode == 0, proc.stderr[-2000:]
    out = proc.stdout
    assert out.count("portal frame ====") == 2  # 2D and 3D
    for section in ("Displacements", "Support reactions", "Member end forces", "second-order",
                    "critical load factors", "Member check", "linear analysis"):  # fmt: skip
        assert out.count(section) == 2, section
    assert out.count("OK") == 6 and "FAIL" not in out
