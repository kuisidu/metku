"""Portal-frame analytic references on ``NativeSolver`` (replaces the legacy FrameFEM versions).

Fixed-base portal, equal EI, H = span: slope-deflection antisymmetric sway,
delta = P / (2 k) with k = 6EI/H^2 * theta + 12EI/H^3, theta = -b/a .
"""

import pytest

from metku.framefem.interface import (
    Dof,
    Element,
    FEMModel,
    LineLoad,
    LoadCase,
    Material,
    NodalLoad,
    Node,
    Section,
    Support,
)
from metku.framefem.native import NativeSolver

E, A, I, L, P, Q = 210e9, 1.0e-2, 2.0e-5, 4.0, 10e3, 5e3
FIXED = (Dof.UX, Dof.UY, Dof.RZ)


def portal(nodal=(), beam_q=None):
    lines = () if beam_q is None else (LineLoad(element=1, q_start=beam_q, q_end=beam_q),)
    return FEMModel(
        nodes=tuple(
            Node(id=k, x=x, y=y) for k, (x, y) in enumerate([(0, 0), (0, L), (L, L), (L, 0)])
        ),
        materials=(Material(id=1, youngs_modulus=E),),
        sections=(Section(id=1, area=A, inertia=I),),
        elements=tuple(
            Element(id=k, kind="beam", node_i=k, node_j=k + 1, section=1, material=1)
            for k in range(3)
        ),
        supports=(Support(node=0, fixed=FIXED), Support(node=3, fixed=FIXED)),
        load_cases=(LoadCase(id=1, nodal_loads=tuple(nodal), line_loads=lines),),
    )


def test_portal_frame_sway_slope_deflection():
    r = NativeSolver().solve_linear(portal([NodalLoad(node=1, fx=P)]))[1]
    a = 4 * E * I / L + 6 * E * I / L
    b = 6 * E * I / L**2
    k = 6 * E * I / L**2 * (-b / a) + 12 * E * I / L**3
    delta = P / (2 * k)
    assert r.displacements[2].ux == pytest.approx(delta, rel=0.02)
    assert r.displacements[1].ux == pytest.approx(delta, rel=0.03)


def test_portal_frame_global_equilibrium():
    r = NativeSolver().solve_linear(portal([NodalLoad(node=1, fx=P)], beam_q=-Q))[1]
    assert r.reactions[0].fx + r.reactions[3].fx == pytest.approx(-P, rel=1e-9)
    assert r.reactions[0].fy + r.reactions[3].fy == pytest.approx(Q * L, rel=1e-9)


def test_portal_frame_symmetric_gravity_load():
    r = NativeSolver().solve_linear(portal(beam_q=-Q))[1]
    assert r.displacements[1].ux + r.displacements[2].ux == pytest.approx(0.0, abs=1e-12)
    assert r.reactions[0].fy == pytest.approx(Q * L / 2, rel=1e-9)
    assert r.reactions[3].fy == pytest.approx(Q * L / 2, rel=1e-9)
