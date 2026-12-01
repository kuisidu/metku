"""Demo: draw every section type with centroid (G), shear centre (S) and local y/z axes.

Run from the repository root (core install is enough, matplotlib is a core dependency):

    python examples/section_drawing_demo.py                    # opens a window
    python examples/section_drawing_demo.py --save sections.png  # also writes a file (relative path)
    python examples/section_drawing_demo.py --no-show           # no window (e.g. headless)

The last panel of the first rows is the same I section rotated by 30 degrees; the welded box
(``WBSection``) is included. ``WQSection`` has no shear-centre
calculation, so it shows no S marker.
"""

import argparse
import sys
import types
from pathlib import Path

import matplotlib

# Prefer this checkout over any other installed metku when run as a plain script
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from metku.eurocodes.gen1.en1994.constants import Concrete  # noqa: E402
from metku.eurocodes.gen1.en1992.en1992_1_1 import Rebar  # noqa: E402
from metku.materials.timber_data import T  # noqa: E402
from metku.sections.composite.composite_beam import CompositeIBeam, ConcreteSlab  # noqa: E402
from metku.sections.composite.composite_column import ConcreteFilledTube  # noqa: E402
from metku.sections.steel.CHS import CHS  # noqa: E402
from metku.sections.steel.ISection import HEA, IPE  # noqa: E402
from metku.sections.steel.RHS import RHS, SHS  # noqa: E402
from metku.sections.steel.wbox import WBSection  # noqa: E402
from metku.sections.steel.wi import WISection  # noqa: E402
from metku.sections.steel.wq import WQSection  # noqa: E402
from metku.sections.timber.timber_section import TimberSection  # noqa: E402


def build_examples():
    """(title, section, draw kwargs) for every drawable section type."""
    column = ConcreteFilledTube(3000, RHS(200, 200, 8), types.SimpleNamespace(density=2500),
                                rebar=Rebar(16), rebar_pos=[70, 70])
    beam = CompositeIBeam(6000, IPE(300), ConcreteSlab(120, Concrete("C30/37")))
    return [
        ("IPE 300", IPE(300), {}),
        ("IPE 300, theta = 30", IPE(300), {"theta": 30}),
        ("HEA 200", HEA(200), {}),
        ("RHS 200x100x8", RHS(200, 100, 8), {}),
        ("SHS 100x5", SHS(100, 5), {}),
        ("CHS 168.3x6.3", CHS(168.3, 6.3), {}),
        ("WI 500 (200/250)", WISection(500, 8, [200, 250], [12, 15]), {}),
        ("WQ 400 (150/250)", WQSection(400, 8, [150, 250], [10, 12]), {}),
        ("WB 400x200", WBSection(400, 8, 200, 12), {}),
        ("Timber C24 100x200", TimberSection(100, 200, T.C24), {}),
        ("Timber C24, R30 fire", _burnt_timber(), {}),
        ("Composite I beam", beam, {}),
        ("Concrete filled tube", column, {}),
    ]


def _burnt_timber():
    section = TimberSection(100, 200, T.C24)
    section.R = 30
    return section


def make_figure(columns=4):
    import matplotlib.pyplot as plt

    examples = build_examples()
    rows = -(-len(examples) // columns)
    fig, axes = plt.subplots(rows, columns, figsize=(4 * columns, 4 * rows))
    flat = list(axes.flat)
    for ax, (title, section, kwargs) in zip(flat, examples):
        section.draw(ax=ax, **kwargs)
        ax.set_title(title, fontsize=10)
        ax.tick_params(labelsize=7)
    for ax in flat[len(examples):]:
        ax.set_visible(False)
    fig.suptitle("metku sections: centroid G (red circle), shear centre S (blue cross), axes y/z")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--save", metavar="FILE", help="also save the figure to FILE (relative path)")
    parser.add_argument("--no-show", action="store_true", help="do not open a window")
    args = parser.parse_args(argv)

    if args.no_show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = make_figure()
    if args.save:
        fig.savefig(args.save, dpi=150)
        print(f"Saved {args.save}")
    if not args.no_show:
        plt.show()
    return fig


if __name__ == "__main__":
    main()
