"""Demo: interactive result viewer for a 3D portal frame (N, Vy, Vz, T, My, Mz and 3D reactions).

Install once, from the repository root:

    python -m venv .venv
    .venv\\Scripts\\python -m pip install -e ".[viz]"

Then run:

    .venv\\Scripts\\python examples/demo_result_visualizer_3d.py            # writes and opens results_3d.html
    .venv\\Scripts\\python examples/demo_result_visualizer_3d.py --no-open  # only writes the file
    .venv\\Scripts\\python examples/demo_result_visualizer_3d.py --out my.html --cdn

Model (mm, N; z is up): two fixed columns and a beam in the x-z plane, a canopy arm in +y at beam
mid-span (its tip load twists the beam), a line load on the beam, a lateral line load on the
left column and a point load with a moment at the left eaves node.
"""

import argparse
import sys

import numpy as np

from metku.raami.fem_bridge import BeamElement3D, FEMModelBuilder, LineLoad, PointLoad
from metku.visualization import ResultViewer, ResultViewState


class Steel:
    young, nu, density = 210000.0, 0.3, 7.85e-6


class Profile:
    A = 6000.0
    I = [3.0e7, 8.0e6]  # noqa: E741  (Iy, Iz)
    It = 4.0e6


H, L, ARM = 4000.0, 8000.0, 3000.0
NSEG = 4


def build():
    """Solved FEMModelBuilder and the member groups of the 3D portal frame."""
    fem = FEMModelBuilder()
    case = 1
    corners = {
        "c1": ((0, 0, 0), (0, 0, H)),
        "beam": ((0, 0, H), (L, 0, H)),
        "c2": ((L, 0, 0), (L, 0, H)),
        "arm": ((L / 2, 0, H), (L / 2, ARM, H)),
    }
    nodes: dict[tuple, object] = {}
    members: dict[str, list] = {}
    for name, (a, b) in corners.items():
        pts = [np.array(a) + (np.array(b) - np.array(a)) * k / NSEG for k in range(NSEG + 1)]
        ns = [nodes.setdefault(tuple(p), fem.add_node(*p)) for p in pts]
        members[name] = []
        for n1, n2 in zip(ns[:-1], ns[1:], strict=True):
            el = BeamElement3D(n1, n2, Profile, Steel)
            fem.add_element(el)
            members[name].append(el)
    for corner in ((0, 0, 0), (L, 0, 0)):
        fem.add_support(1, nodes[corner].nid, [0, 1, 2, 3, 4, 5])
    for el in members["beam"]:
        fem.add_load(LineLoad(case, el, (0, 1), (-15.0, -15.0), "z"))
    for el in members["c1"]:
        fem.add_load(LineLoad(case, el, (0, 1), (3.0, 3.0), "y"))
    fem.add_load(PointLoad(case, nodes[(L / 2, ARM, H)], [0.0, 0.0, -6000.0, 0, 0, 0]))
    fem.add_load(PointLoad(case, nodes[(0, 0, H)], [4000.0, 0.0, 0.0, 0.0, 0.0, 5.0e6]))
    fem.add_loadcase(1, case)
    fem.linear_statics(case)
    return fem, members


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default="results_3d.html")
    parser.add_argument("--no-open", action="store_true")
    parser.add_argument("--cdn", action="store_true", help="load plotly.js from a CDN")
    args = parser.parse_args(argv)
    fem, members = build()
    viewer = ResultViewer(fem, members, title="3D portal frame")
    state = ResultViewState(component="My", show_reactions=True)
    out = viewer.write_html(args.out, state, "cdn" if args.cdn else "inline")
    print(f"wrote {out.resolve()}")
    if not args.no_open:
        import webbrowser

        webbrowser.open(out.resolve().as_uri())
    return 0


if __name__ == "__main__":
    sys.exit(main())
