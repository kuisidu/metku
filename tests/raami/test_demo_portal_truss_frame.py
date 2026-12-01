"""Runs examples/demo_portal_truss_frame.py headless and checks its results."""

import importlib.util
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

SCRIPT = Path(__file__).resolve().parents[2] / "examples" / "demo_portal_truss_frame.py"


@pytest.fixture(scope="module")
def demo():
    spec = importlib.util.spec_from_file_location("demo_portal_truss_frame", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def result(demo):
    return demo, demo.analyse(plot=False)


def test_reactions_are_in_equilibrium_with_applied_loads(result):
    demo, res = result
    p = res["frame"]
    base = [p.nodes[0].fem_node.nid, p.nodes[1].fem_node.nid]
    for lid in (demo.SNOW, demo.WIND):
        applied = demo.applied_load(p, lid)
        got = sum(p.fem.reactions(lid)[n][:2] for n in base)
        np.testing.assert_allclose(got, -applied, atol=1e-6 * np.abs(applied).max())


def test_snow_load_is_applied_once(result):
    """Bug B1 regression: vertical reaction = snow load on the chord elements (not doubled)."""
    demo, res = result
    p = res["frame"]
    base = [p.nodes[0].fem_node.nid, p.nodes[1].fem_node.nid]
    vertical = sum(p.fem.reactions(demo.SNOW)[n][1] for n in base)
    full = abs(demo.SNOW_Q) * sum(m.length() for m in p.truss.top_chord)
    assert 0.97 * full < vertical <= full


def test_second_order_buckling_and_checks(result):
    _, res = result
    first, second = res["sway"]
    assert second > first
    assert res["factors"][0] > 1.0
    assert max(res["utilization"].values()) < 1.0


def test_script_main_runs_headless():
    import subprocess
    import sys

    root = SCRIPT.parents[1]
    out = subprocess.run(
        [sys.executable, str(SCRIPT), "--no-plot"],
        capture_output=True,
        text=True,
        cwd=root,
        env={**__import__("os").environ, "PYTHONPATH": str(root)},
        timeout=300,
    )
    assert out.returncode == 0, out.stderr[-2000:]
    assert out.stdout.count("OK") >= 3 and "FAIL" not in out.stdout
