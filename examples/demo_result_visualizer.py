"""Demo: interactive result viewer for the portal truss frame (deflections, forces, reactions).

Install once (Windows PowerShell; Python 3.12 or newer), from the repository root:

    python -m venv .venv
    .venv\\Scripts\\python -m pip install -e ".[viz]"

Then run:

    .venv\\Scripts\\python examples/demo_result_visualizer.py            # writes and opens results.html
    .venv\\Scripts\\python examples/demo_result_visualizer.py --no-open  # only writes the file
    .venv\\Scripts\\python examples/demo_result_visualizer.py --out my.html --cdn

In the page: pick the load case (snow, wind, ULS combination), tick "Reaction forces", choose one
component (N, V, M) and toggle diagram/values, drag the two scale sliders (or type a factor), and
use "Auto-fit scales" to reset. Units: mm, kN, kNm.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from demo_portal_truss_frame import build, ULS  # noqa: E402

from metku.visualization import ResultViewer, ResultViewState  # noqa: E402


def make_viewer():
    import contextlib
    import io

    p = build()
    with contextlib.redirect_stdout(io.StringIO()):  # raami prints debug output
        p.generate_fem(truss_eccentricity=True, column_eccentricity=True)
        p.structural_analysis("ALL", "REM", False)
    return p, ResultViewer.from_raami(p, title="Portal truss frame")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default="results.html")
    parser.add_argument("--no-open", action="store_true")
    parser.add_argument(
        "--cdn", action="store_true", help="load plotly.js from a CDN (smaller file)"
    )
    args = parser.parse_args(argv)
    _, viewer = make_viewer()
    start = ResultViewState(case=str(ULS), component="M", show_reactions=True)
    out = viewer.write_html(args.out, start, "cdn" if args.cdn else "inline")
    print(f"wrote {out.resolve()}")
    if not args.no_open:
        import webbrowser

        webbrowser.open(out.resolve().as_uri())
    return 0


if __name__ == "__main__":
    sys.exit(main())
