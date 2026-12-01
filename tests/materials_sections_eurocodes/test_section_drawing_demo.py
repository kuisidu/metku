"""The section drawing demo runs headless and draws every example."""

import importlib.util
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DEMO = Path(__file__).resolve().parents[2] / "examples" / "section_drawing_demo.py"


def _load():
    spec = importlib.util.spec_from_file_location("section_drawing_demo", DEMO)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_demo_draws_every_example_and_saves(tmp_path):
    demo = _load()
    out = tmp_path / "sections.png"
    fig = demo.main(["--no-show", "--save", str(out)])
    visible = [ax for ax in fig.axes if ax.get_visible()]
    assert len(visible) == len(demo.build_examples())
    assert all(ax.patches for ax in visible)
    assert out.stat().st_size > 0
    plt.close("all")
