"""Demo: portal frame in raami (2D and 3D), solved through the FEMSolver interface.

Run from the repository root (no installation needed):

    python examples/demo_portal_frame.py            # tables + plot windows
    python examples/demo_portal_frame.py --save out # also write out_2d.png / out_3d.png
    python examples/demo_portal_frame.py --no-plot  # tables only

Raami units: mm, N, MPa (line loads N/mm). Tables are printed in kN, kNm and mm.
"""

import argparse
import contextlib
import io
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root

# Import order matters until the circular imports between these packages are resolved.
import metku.eurocodes.gen1.en1993  # noqa: E402,F401
import metku.materials  # noqa: E402,F401
import metku.sections  # noqa: E402,F401
import metku.structures  # noqa: E402,F401
import matplotlib  # noqa: E402

from metku.raami.frame_loads import LineLoad, LoadCase, LoadCombination, PointLoad  # noqa: E402
from metku.raami.frame_member import SteelFrameMember as Member  # noqa: E402
from metku.raami.frame_node import FrameNode  # noqa: E402
from metku.raami.frame_supports import FixedSupport, Support  # noqa: E402
from metku.raami.raami import Raami  # noqa: E402
from metku.sections.steel.ISection import HEA, IPE  # noqa: E402

H, L, ULS = 4000.0, 8000.0, 10  # column height, span [mm]; id of the ULS combination
NAMES = ("left column", "right column", "beam")


def timed(label, fn, *args, quiet=True):
    """Run fn, print its wall time. Raami prints debug output; `quiet` hides it."""
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO() if quiet else sys.stdout):
        out = fn(*args)
    print(f"  {label:<34s}{(time.perf_counter() - t0) * 1e3:9.2f} ms")
    return out


def table(title, header, rows):
    print(f"\n{title}\n  " + "".join(f"{h:>13s}" for h in header))
    for r in rows:
        print("  " + "".join(f"{v:>13}" if isinstance(v, str) else f"{v:13.3f}" for v in r))


def build(dim):
    """Portal frame: HEA240 columns, IPE360 beam, fixed bases, dead and wind load cases."""
    f = Raami(f"portal {dim}D")
    f.dim = dim  # 3D: the frame stands in the x-z plane
    pts = [(0, 0), (0, H), (L, H), (L, 0)]
    ns = [FrameNode(*((x, y) if dim == 2 else (x, 0.0, y))) for x, y in pts]
    for n in ns:
        f.add(n)
    members = [Member([ns[0], ns[1]], HEA(240), "column", nel=4),
               Member([ns[3], ns[2]], HEA(240), "column", nel=4),
               Member([ns[1], ns[2]], IPE(360), "beam", nel=8)]  # fmt: skip
    for m in members:
        f.add(m)
    for n in (ns[0], ns[3]):
        f.add(FixedSupport(n) if dim == 2 else Support(n, [0, 1, 2, 3, 4, 5]))
    dead = LoadCase(
        1, [LineLoad(members[2], [-20.0] * 2, "y" if dim == 2 else "z", 1, ltype="dead")]
    )
    wind = LoadCase(2, [PointLoad(ns[1], [30e3] + [0.0] * (2 if dim == 2 else 5), 2, ltype="wind")])
    for case in (dead, wind):
        f.add(case)
    f.add(LoadCombination(ULS, "ULS", [dead, wind]))
    return f, ns, members


def report(f, ns, members):
    dim, nid = f.dim, [n.fem_node.nid for n in ns]
    u = (
        ("ux [mm]", "uy [mm]", "rz [rad]")
        if dim == 2
        else ("ux", "uy", "uz [mm]", "rx", "ry", "rz")
    )
    table("Displacements at the frame corners, ULS combination", ("node", *u),
          [(f"node {i}", *n.fem_node.u[ULS]) for i, n in enumerate(ns)])  # fmt: skip
    cols = ("Fx", "Fy", "Mz") if dim == 2 else ("Fx", "Fy", "Fz", "Mx", "My", "Mz")
    unit = [1e3 if k < dim else 1e6 for k in range(len(cols))]
    table("Support reactions [kN, kNm]", ("", *cols),
          [(f"node {i}", *(v / s for v, s in zip(f.fem.reactions(ULS)[nid[i]], unit))) for i in (0, 3)])  # fmt: skip
    forces = [m.fem_elements[0].fint[ULS] for m in members]  # frame-plane forces at member start
    table("Member end forces, first element [kN, kN, kNm]", ("member", "N", "V", "M"),
          [(nm, e["fx"][0] / 1e3, e["fz"][0] / 1e3, e["my"][0] / 1e6) for nm, e in zip(NAMES, forces)])  # fmt: skip


def analyse(dim, plot, save):
    print(f"\n{'=' * 20} {dim}D portal frame {'=' * 20}")
    f, ns, members = timed("build raami model", build, dim, quiet=False)
    print(f"  solver: {type(f.fem.solver).__name__} (any FEMSolver can be set as f.fem.solver)")
    timed("generate FEM records", f.generate_fem)
    timed("linear analysis + member check", f.structural_analysis, "ALL", "REM", True)
    report(f, ns, members)
    sway = abs(ns[1].fem_node.u[ULS][0])
    timed("second-order (P-delta) analysis", f.second_order_analysis, ULS)
    sway2 = abs(ns[1].fem_node.u2[ULS][0])
    print(f"\n  sway at beam level: {sway:.3f} mm first order, {sway2:.3f} mm second order "
          f"(x{sway2 / sway:.3f})")  # fmt: skip
    factors = timed("buckling analysis", f.buckling_analysis, ULS, 2)
    note = "  (3D: out-of-plane sway governs)" if dim == 3 else ""
    print(f"  critical load factors (ULS loads): {', '.join(f'{a:.2f}' for a in factors)}{note}")
    print("\nMember check (EN 1993-1-1 utilization, ULS):")
    for name, m in zip(NAMES, members):
        print(
            f"  {name:<13s}{m.utilization[ULS]:.3f}  ({'OK' if m.utilization[ULS] <= 1 else 'FAIL'})"
        )
    if plot:
        import matplotlib.pyplot as plt

        ax = None if dim == 3 else plt.figure().add_subplot()
        scale = 0.15 * L / max(abs(n.u[ULS][:dim]).max() for n in f.fem.nodes)
        f.fem.draw(axes=ax, deformed=ULS, scale=scale, nodes=False)
        plt.title(f"{dim}D portal frame, ULS deformed shape (x{scale:.0f})")
        if save:
            plt.savefig(f"{save}_{dim}d.png", dpi=120)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--no-plot", action="store_true")
    parser.add_argument("--save", help="file name prefix for saved figures")
    args = parser.parse_args()
    if args.no_plot:
        matplotlib.use("Agg")
    for d in (2, 3):
        analyse(d, not args.no_plot, args.save)
    if not args.no_plot:
        import matplotlib.pyplot as plt

        plt.show()
