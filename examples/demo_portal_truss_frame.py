"""Demo: portal frame with a plane truss roof (raami PortalTruss), solved via the FEMSolver interface.

Install once (Windows PowerShell; Python 3.12 or newer), from the repository root:

    python -m venv .venv
    .venv\\Scripts\\python -m pip install -e .

Then run (the core install is enough, no extras):

    .venv\\Scripts\\python examples/demo_portal_truss_frame.py            # tables + plot window
    .venv\\Scripts\\python examples/demo_portal_truss_frame.py --no-plot  # tables only
    .venv\\Scripts\\python examples/demo_portal_truss_frame.py --save out # also out.png

Raami units: mm, N, MPa (line loads N/mm). Tables are printed in kN, kNm and mm.
"""

import argparse
import contextlib
import io
import sys
import time

import matplotlib
import numpy as np

from metku.raami.frame_loads import LoadCombination
from metku.raami.raami_portal_truss import PortalTruss
from metku.sections.steel.RHS import SHS

SNOW, WIND, ULS = 1, 2, 10  # load case ids and the id of the ULS combination
SNOW_Q, WIND_Q = -10.0, 2.0  # N/mm on the top chord (down) and on the left column (to +x)


def timed(label, fn, *args, **kwargs):
    """Run fn (raami prints debug output, hidden here) and print its wall time."""
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        out = fn(*args, **kwargs)
    print(f"  {label:<34s}{(time.perf_counter() - t0) * 1e3:9.2f} ms")
    return out


def table(title, header, rows):
    print(f"\n{title}\n  " + "".join(f"{h:>14s}" for h in header))
    for r in rows:
        print("  " + "".join(f"{v:>14}" if isinstance(v, str) else f"{v:14.3f}" for v in r))


def build():
    """K-truss on two SHS columns, snow on the roof, wind on the left column, ULS combination."""
    p = PortalTruss(span=20000, height_eaves=10000)
    p.create_truss(topology="K", ndiv=3, h2=2000, h1=1500, dx=0, nel_chord=6, nel_brace=4,
                   first_diagonal_up=True)  # fmt: skip
    p.generate_uniform_load("truss", q=SNOW_Q, load_id=SNOW, ltype="snow")
    p.create_columns(profile=SHS(250, 8), hinges=[False, False], nel=[8, 4])
    p.create_truss_to_column_joints(y_joint_node=True)
    p.generate_uniform_load("column", q=WIND_Q, member="left", load_id=WIND, ltype="wind")
    p.generate_supports()
    p.symmetry()
    p.add(LoadCombination(ULS, "ULS", [p.load_cases[SNOW], p.load_cases[WIND]]))
    return p


def applied_load(p, lid):
    """Total applied force (N) of a load case, summed from the FEM model that is solved."""
    model = p.fem.to_model()
    case = {c.id: c for c in model.load_cases}[lid]
    total = np.zeros(2)
    for q in case.line_loads:
        el = model.elements[q.element]
        a, b = model.nodes[el.node_i], model.nodes[el.node_j]
        length = np.hypot(b.x - a.x, b.y - a.y)
        total += (
            (q.q_start + q.q_end)
            / 2
            * length
            * (np.array([0.0, 1.0]) if q.direction == "y" else np.array([1.0, 0.0]))
        )
    return total


def analyse(plot=True, save=None):
    print(f"\n{'=' * 20} portal frame with truss roof {'=' * 20}")
    p = timed("build raami model", build)
    print(f"  solver: {type(p.fem.solver).__name__} (any FEMSolver can be set as p.fem.solver)")
    timed("generate FEM records", p.generate_fem, truss_eccentricity=True, column_eccentricity=True)
    print(f"  {len(p.fem.nodes)} nodes, {len(p.fem.elements)} elements")
    timed("linear analysis + member check", p.structural_analysis, "ALL", "REM", True)

    # --- displacements -------------------------------------------------------------------
    nodes = p.fem.nodes
    big = sorted(range(len(nodes)), key=lambda i: -np.abs(nodes[i].u[ULS][:2]).max())[:4]
    table("Largest nodal displacements, ULS combination", ("node", "ux [mm]", "uy [mm]", "rz [rad]"),
          [(f"node {i}", *nodes[i].u[ULS]) for i in big])  # fmt: skip

    # --- reactions and equilibrium check -----------------------------------------------
    react = p.fem.reactions(ULS)
    base = [p.nodes[0].fem_node.nid, p.nodes[1].fem_node.nid]
    table("Support reactions, ULS [kN, kNm]", ("", "Fx", "Fy", "Mz"),
          [(f"base {k}", *(react[n] / np.array([1e3, 1e3, 1e6]))) for k, n in enumerate(base)])  # fmt: skip
    print("\nEquilibrium check per load case (reactions + applied load = 0, unfactored):")
    for name, lid in (("snow", SNOW), ("wind", WIND)):
        applied = applied_load(p, lid)
        got = sum(p.fem.reactions(lid)[n][:2] for n in base)
        err = np.abs(got + applied).max()
        print(
            f"  {name:<5s} applied ({applied[0] / 1e3:9.3f}, {applied[1] / 1e3:9.3f}) kN, "
            f"reactions ({got[0] / 1e3:9.3f}, {got[1] / 1e3:9.3f}) kN, residual {err:.2e} N "
            f"-> {'OK' if err < 1e-6 * np.abs(applied).max() else 'FAIL'}"
        )
    # --- member forces ------------------------------------------------------------------
    rows = []
    for key in ("TC0", "TC3", "BC8", "B15", "COL29"):
        if key in p.members:
            m = p.members[key]
            e = m.fem_elements[0].fint[ULS]
            rows.append((key, e["fx"][0] / 1e3, e["fz"][0] / 1e3, e["my"][0] / 1e6))
    table("Member end forces (first element) [kN, kN, kNm]", ("member", "N", "V", "M"), rows)

    # --- second order and buckling ----------------------------------------------------------
    sway = max(abs(n.u[ULS][0]) for n in nodes)
    timed("second-order (P-delta) analysis", p.second_order_analysis, ULS)
    sway2 = max(abs(n.u2[ULS][0]) for n in nodes)
    print(
        f"\n  max |ux|: {sway:.3f} mm first order, {sway2:.3f} mm second order (x{sway2 / sway:.3f})"
    )
    factors = timed("buckling analysis", p.buckling_analysis, ULS, 2)
    print(f"  critical load factors (ULS loads): {', '.join(f'{a:.2f}' for a in factors)}")

    # --- member check --------------------------------------------------------------------
    util = {k: m.utilization[ULS] for k, m in p.members.items() if ULS in m.utilization}
    worst = sorted(util.items(), key=lambda kv: -kv[1])[:5]
    print("\nMember check (EN 1993-1-1 utilization, ULS), five highest:")
    for k, u in worst:
        print(f"  {k:<8s}{u:.3f}  ({'OK' if u <= 1 else 'FAIL'})")

    if plot:
        import matplotlib.pyplot as plt

        fig = plt.figure(figsize=(10, 6))
        ax = fig.add_subplot()
        scale = 0.1 * p.L / max(np.abs(n.u[ULS][:2]).max() for n in nodes)
        p.fem.draw(axes=ax, deformed=ULS, scale=scale, nodes=False)
        plt.title(f"Portal truss frame, ULS deformed shape (x{scale:.0f})")
        if save:
            plt.savefig(f"{save}.png", dpi=120)
    return {"frame": p, "factors": factors,
            "utilization": util, "sway": (sway, sway2)}  # fmt: skip


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--no-plot", action="store_true")
    parser.add_argument("--save", help="file name prefix for the saved figure")
    args = parser.parse_args()
    if args.no_plot:
        matplotlib.use("Agg")
    analyse(not args.no_plot, args.save)
    if not args.no_plot:
        import matplotlib.pyplot as plt

        plt.show()
    sys.exit(0)
