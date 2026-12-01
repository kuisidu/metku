"""The section drawing demo runs headless and draws every example."""

import importlib.util
import inspect
import pkgutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import metku.sections  # noqa: E402
from metku.sections.drawing import SectionDrawing  # noqa: E402

DEMO = Path(__file__).resolve().parents[2] / "examples" / "section_drawing_demo.py"

# Cannot be drawn standalone (needs data from a parent member that is not set up here)
NOT_STANDALONE = {"KaarevaHarjaPalkki"}


def _load():
    spec = importlib.util.spec_from_file_location("section_drawing_demo", DEMO)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _drawable_classes():
    for info in pkgutil.walk_packages(metku.sections.__path__, "metku.sections."):
        try:
            importlib.import_module(info.name)
        except ImportError:  # modules with legacy top-level imports (e.g. sec2latex)
            continue

    def walk(cls):
        for sub in cls.__subclasses__():
            yield sub
            yield from walk(sub)

    return {
        c
        for c in walk(SectionDrawing)
        if c.__module__.startswith("metku.sections")
        and not inspect.isabstract(c)
        and c.__name__ not in NOT_STANDALONE
    }


def test_every_drawable_section_class_has_a_demo_example():
    """Add new section types to examples/section_drawing_demo.py (build_examples)."""
    examples = [section for _, section, _ in _load().build_examples()]
    missing = sorted(
        c.__name__ for c in _drawable_classes() if not any(isinstance(s, c) for s in examples)
    )
    assert not missing, f"section classes without a demo example: {missing}"


def test_demo_draws_every_example_and_saves(tmp_path):
    demo = _load()
    out = tmp_path / "sections.png"
    fig = demo.main(["--no-show", "--save", str(out)])
    visible = [ax for ax in fig.axes if ax.get_visible()]
    assert len(visible) == len(demo.build_examples())
    assert all(ax.patches for ax in visible)
    assert out.stat().st_size > 0
    plt.close("all")
