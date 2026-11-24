"""Cross-check of NativeSolver against OpenSees (optional, skipped without openseespy).

OpenSeesPy wheels exist only for some interpreters (e.g. Windows CPython 3.12 at the time
of writing); on other interpreters this module is skipped. Install with
``pip install "metku[opensees]"``.

Reference frames are 2D and 3D; linear results (displacements, reactions, member end
forces) must agree to round-off. Second-order analysis uses OpenSees' chord (P-Delta)
transformation vs the consistent geometric stiffness of the native solver, so a finer
mesh/looser tolerance is used there; the first buckling load is compared in the same way.
"""

import math

import numpy as np
import pytest

from metku.framefem.interface import (
    CombinationTerm,
    Dof,
    Element,
    ElementKind,
    FEMModel,
    LineLoad,
    LoadCase,
    LoadCombination,
    LoadResult,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)
from metku.framefem.native import NativeSolver
from metku.framefem.opensees import OpenSeesSolver, opensees_available

pytestmark = pytest.mark.skipif(
    not opensees_available(), reason="openseespy is not available for this Python"
)

E = 210e9
NU = 0.3
A = 1.0e-2
IZ = 2.0e-5  # noqa: E741
IY = 5.0e-6
J = 3.0e-5
FIXED3 = tuple(Dof)
FIXED2 = (Dof.UX, Dof.UY, Dof.RZ)


def sec2d():
    return Section(id=1, area=A, inertia=IZ)


def sec3d():
    return Section(id=1, area=A, inertia=IZ, inertia_y=IY, torsion_constant=J)


def beam(i, node_i, node_j, **kw):
    return Element(
        id=i, kind=ElementKind.BEAM, node_i=node_i, node_j=node_j, section=1, material=1, **kw
    )


def truss(i, node_i, node_j):
    return Element(
        id=i, kind=ElementKind.TRUSS, node_i=node_i, node_j=node_j, section=1, material=1
    )


def model(nodes, elements, supports, cases, section, combos=()):
    return FEMModel(
        nodes=tuple(nodes),
        materials=(Material(id=1, youngs_modulus=E, poisson_ratio=NU),),
        sections=(section,),
        elements=tuple(elements),
        supports=tuple(supports),
        load_cases=tuple(cases),
        combinations=tuple(combos),
    )


# ------------------------------------------------------------------ comparison
def deviations(a: LoadResult, b: LoadResult) -> dict[str, float]:
    """Largest difference per result category relative to the largest magnitude."""

    def rel(x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        scale = max(float(np.max(np.abs(x))), float(np.max(np.abs(y))), 1e-300)
        return float(np.max(np.abs(x - y))) / scale

    ids = list(a.displacements)
    out = {
        "translations": rel(
            [[a.displacements[i].ux, a.displacements[i].uy, a.displacements[i].uz] for i in ids],
            [[b.displacements[i].ux, b.displacements[i].uy, b.displacements[i].uz] for i in ids],
        ),
        "rotations": rel(
            [[a.displacements[i].rx, a.displacements[i].ry, a.displacements[i].rz] for i in ids],
            [[b.displacements[i].rx, b.displacements[i].ry, b.displacements[i].rz] for i in ids],
        ),
    }
    r = list(a.reactions)
    comps = ("fx", "fy", "fz", "mx", "my", "mz")
    out["reactions"] = rel(
        [[getattr(a.reactions[i], c) for c in comps] for i in r],
        [[getattr(b.reactions[i], c) for c in comps] for i in r],
    )

    def forces(res):
        rows = []
        for k in sorted(res.member_forces):
            m = res.member_forces[k]
            rows.append(
                [
                    *m.N,
                    *m.V,
                    *m.M,
                    *(m.Vz or (0.0, 0.0)),
                    *(m.T or (0.0, 0.0)),
                    *(m.My or (0.0, 0.0)),
                ]
            )
        return rows

    out["member_forces"] = rel(forces(a), forces(b))
    return out


def assert_agree(m: FEMModel, rel: float, analysis: str = "solve_linear", load_id: int = 1):
    native = getattr(NativeSolver(), analysis)(m)[load_id]
    other = getattr(OpenSeesSolver(), analysis)(m)[load_id]
    dev = deviations(native, other)
    assert max(dev.values()) <= rel, dev
    return dev


# --------------------------------------------------------------- 2D frames
def portal_2d(brace=False, comb=False):
    nodes = [Node(id=0, x=0, y=0), Node(id=1, x=0, y=4), Node(id=2, x=6, y=4), Node(id=3, x=6, y=0)]
    els = [beam(0, 0, 1), beam(1, 1, 2), beam(2, 3, 2)]
    if brace:
        els.append(truss(3, 0, 2))
    case = LoadCase(
        id=1,
        nodal_loads=(NodalLoad(node=1, fx=8e3, mz=1.5e3), NodalLoad(node=2, fy=-5e3)),
        line_loads=(
            LineLoad(element=1, q_start=-7e3, q_end=-7e3, direction="y"),
            LineLoad(element=0, q_start=2e3, q_end=2e3, direction="x", coords="local"),
        ),
    )
    case2 = LoadCase(id=2, nodal_loads=(NodalLoad(node=2, fx=-3e3),))
    combos = ()
    if comb:
        combos = (
            LoadCombination(
                id=10,
                terms=(
                    CombinationTerm(load_case=1, factor=1.35),
                    CombinationTerm(load_case=2, factor=1.5),
                ),
            ),
        )
    sup = [Support(node=0, fixed=FIXED2), Support(node=3, fixed=(Dof.UX, Dof.UY))]
    return model(nodes, els, sup, [case, case2], sec2d(), combos)


def test_linear_2d_portal_frame():
    assert_agree(portal_2d(), 1e-9)


def test_linear_2d_braced_portal_frame_with_truss_member():
    assert_agree(portal_2d(brace=True), 1e-9)


def test_linear_2d_load_combination():
    assert_agree(portal_2d(comb=True), 1e-9, load_id=10)


def test_linear_2d_inclined_member():
    nodes = [Node(id=0, x=0, y=0), Node(id=1, x=3, y=4), Node(id=2, x=8, y=4)]
    case = LoadCase(
        id=1,
        nodal_loads=(NodalLoad(node=2, fx=2e3, fy=-9e3, mz=1e3),),
        line_loads=(LineLoad(element=0, q_start=-4e3, q_end=-4e3, direction="y"),),
    )
    m = model(
        nodes, [beam(0, 0, 1), beam(1, 1, 2)],
        [Support(node=0, fixed=FIXED2), Support(node=2, fixed=(Dof.UY,))], [case], sec2d(),
    )  # fmt: skip
    assert_agree(m, 1e-9)


# --------------------------------------------------------------- 3D frames
def l_frame_3d():
    nodes = [Node(id=0, x=0, y=0, z=0), Node(id=1, x=3, y=0, z=0), Node(id=2, x=3, y=2, z=0)]
    case = LoadCase(
        id=1,
        nodal_loads=(NodalLoad(node=2, fz=-10e3, fx=1e3),),
        line_loads=(LineLoad(element=0, q_start=-3e3, q_end=-3e3, direction="z"),),
    )
    return model(
        nodes, [beam(0, 0, 1), beam(1, 1, 2)], [Support(node=0, fixed=FIXED3)], [case], sec3d()
    )


def space_frame_3d():
    h, w = 3.5, 5.0
    base = [(0, 0), (w, 0), (w, w), (0, w)]
    nodes = [Node(id=k, x=x, y=y, z=0) for k, (x, y) in enumerate(base)]
    nodes += [Node(id=4 + k, x=x, y=y, z=h) for k, (x, y) in enumerate(base)]
    cols = [beam(k, k, 4 + k) for k in range(4)]
    beams = [beam(4 + k, 4 + k, 4 + (k + 1) % 4) for k in range(4)]
    brace = [truss(8, 0, 5)]
    tilted = [beam(9, 0, 4 + 2, orientation=(0.3, -0.5, 0.8))]  # inclined member, explicit axes
    case = LoadCase(
        id=1,
        nodal_loads=(
            NodalLoad(node=4, fx=12e3, mz=3e3),
            NodalLoad(node=6, fy=-4e3, fz=-20e3, mx=1e3, my=-2e3),
        ),
        line_loads=(
            LineLoad(element=4, q_start=-9e3, q_end=-9e3, direction="z"),
            LineLoad(element=5, q_start=3e3, q_end=3e3, direction="y", coords="local"),
            LineLoad(element=6, q_start=2e3, q_end=2e3, direction="x"),
        ),
    )
    sup = [Support(node=k, fixed=FIXED3) for k in range(4)]
    return model(nodes, cols + beams + brace + tilted, sup, [case], sec3d())


def test_linear_3d_l_frame():
    assert_agree(l_frame_3d(), 1e-9)


def test_linear_3d_space_frame_with_brace_and_inclined_member():
    assert_agree(space_frame_3d(), 1e-9)


def test_linear_3d_tripod_truss():
    r0, h = 2.0, 3.0
    base = [(r0 * math.cos(t), r0 * math.sin(t)) for t in (0.0, 2 * math.pi / 3, 4 * math.pi / 3)]
    nodes = [Node(id=k, x=x, y=y, z=0.0) for k, (x, y) in enumerate(base)]
    nodes.append(Node(id=3, x=0.0, y=0.0, z=h))
    case = LoadCase(id=1, nodal_loads=(NodalLoad(node=3, fz=-10e3, fx=2e3),))
    m = model(
        nodes, [truss(k, k, 3) for k in range(3)],
        [Support(node=k, fixed=(Dof.UX, Dof.UY, Dof.UZ)) for k in range(3)], [case], sec3d(),
    )  # fmt: skip
    assert_agree(m, 1e-9)


# --------------------------------------------------------- second order
def column_2d(ne, p_ax, h):
    nodes = [Node(id=k, x=0.0, y=4.0 * k / ne) for k in range(ne + 1)]
    case = LoadCase(id=1, nodal_loads=(NodalLoad(node=ne, fx=h, fy=-p_ax),))
    return model(
        nodes,
        [beam(k, k, k + 1) for k in range(ne)],
        [Support(node=0, fixed=FIXED2)],
        [case],
        sec2d(),
    )


def column_3d(ne, p_ax, hx, hy):
    nodes = [Node(id=k, x=0.0, y=0.0, z=4.0 * k / ne) for k in range(ne + 1)]
    case = LoadCase(id=1, nodal_loads=(NodalLoad(node=ne, fx=hx, fy=hy, fz=-p_ax),))
    return model(
        nodes,
        [beam(k, k, k + 1) for k in range(ne)],
        [Support(node=0, fixed=FIXED3)],
        [case],
        sec3d(),
    )


def pcr(inertia):
    return math.pi**2 * E * inertia / (2 * 4.0) ** 2


def test_second_order_2d_column_matches_closely_with_fine_mesh():
    dev = assert_agree(column_2d(32, 0.5 * pcr(IZ), 2e3), 2e-3, "solve_second_order")
    assert dev["translations"] < 2e-3


def test_second_order_2d_portal_sway():
    m = portal_2d()
    dev = assert_agree(m, 1.0, "solve_second_order")  # sanity: runs; accuracy below
    assert dev["reactions"] < 5e-2


def test_second_order_3d_column_both_axes():
    assert_agree(column_3d(32, 0.4 * pcr(IY), 1.5e3, 2.5e3), 3e-3, "solve_second_order")


# ------------------------------------------------------------------ buckling
def test_buckling_first_mode_2d_and_3d_columns():
    for m, inertia, rel in (
        (column_2d(32, 1.0, 0.0), IZ, 3e-3),
        (column_3d(32, 1.0, 0.0, 0.0), IY, 3e-3),
    ):
        native = NativeSolver().buckling(m, 1, n_modes=1)
        other = OpenSeesSolver().buckling(m, 1, n_modes=1)
        assert other.critical_factors[0] == pytest.approx(native.critical_factors[0], rel=rel)
        assert native.critical_factors[0] == pytest.approx(pcr(inertia), rel=2e-3)
        mode_n = max(native.modes[0].values(), key=lambda d: abs(d.ux))
        mode_o = max(other.modes[0].values(), key=lambda d: abs(d.ux))
        assert abs(mode_o.ux) == pytest.approx(1.0) and abs(mode_n.ux) == pytest.approx(1.0)
