"""Analytical verification of the Raami truss classes."""

import numpy as np
import pytest

from raami_helpers import E_STEEL, PointLoad, XYHingedSupport, YHingedSupport, quiet, reaction
from metku.raami.raami_plane_truss import SlopedTruss
from metku.raami.raami_portal_truss import PortalTruss
from metku.raami.raami_simple_truss import SimpleTruss, three_bar_truss
from metku.raami.raami_vierendeel import VierendeelTruss
from metku.sections.steel.RHS import RHS, SHS


def _solved_simple(nodes, members, profs, loads, supports):
    t = SimpleTruss(nodes, members, profs)
    for n, v in loads:
        t.add(PointLoad(t.nodes[n], v))
    for kind, n in supports:
        t.add(kind(t.nodes[n]))
    t.generate_fem()
    t.calculate(support_method="REM", design=False)
    return t


def test_triangle_truss_member_forces_and_apex_deflection():
    L, h, P = 4000.0, 1500.0, 50e3
    prof = RHS(60, 60, 4)
    t = _solved_simple(
        [[0, 0], [L, 0], [L / 2, h]],
        [[0, 1], [0, 2], [1, 2]],
        [prof] * 3,
        [(2, [0, -P, 0])],
        [(XYHingedSupport, 0), (YHingedSupport, 1)],
    )
    Ls = np.hypot(L / 2, h)
    sin_a, tan_a = h / Ls, h / (L / 2)
    N_bottom = P / (2 * tan_a)
    N_sloped = -P / (2 * sin_a)
    forces = [m.nodal_forces[0]["N"][0] for m in t.members.values()]
    assert forces[0] == pytest.approx(N_bottom, rel=1e-8)
    assert forces[1] == pytest.approx(N_sloped, rel=1e-8)
    assert forces[2] == pytest.approx(N_sloped, rel=1e-8)
    # reactions
    assert reaction(t, t.nodes[0], 0)[1] == pytest.approx(P / 2, rel=1e-8)
    assert reaction(t, t.nodes[1], 0)[1] == pytest.approx(P / 2, rel=1e-8)
    assert reaction(t, t.nodes[0], 0)[0] == pytest.approx(0, abs=1e-6)
    # apex deflection by unit-load method: delta = sum(N n L)/EA, n = N/P
    EA = E_STEEL * prof.A
    delta = (N_bottom**2 * L + 2 * N_sloped**2 * Ls) / (P * EA)
    assert t.nodes[2].fem_node.u[0][1] == pytest.approx(-delta, rel=1e-8)


def test_three_bar_truss_equilibrium_and_compatibility():
    L, F1, F2 = 1000.0, 100e3, 100e3
    t = three_bar_truss(L=L, F1=F1, F2=F2)
    N = np.array([m.nodal_forces[0]["N"][0] for m in t.members.values()])
    # bars from the loaded node 0 to supports at (-L,L), (0,L), (sqrt3 L, L)
    dirs = np.array([[-1, 1], [0, 1], [np.sqrt(3), 1]], dtype=float)
    dirs = dirs / np.linalg.norm(dirs, axis=1)[:, None]
    # force acting on the node by a tensile bar points toward the support
    resultant = (N[:, None] * dirs).sum(axis=0)
    np.testing.assert_allclose(resultant, [-F2, -F1], rtol=1e-6)
    # compatibility: node displacement u along the bar direction (node -> support) shortens the bar
    u = t.nodes[0].fem_node.u[0][:2]
    EA = E_STEEL * RHS(50, 50, 3).A
    lengths = np.array([np.sqrt(2) * L, L, 2 * L])
    np.testing.assert_allclose(N, -EA / lengths * (dirs @ u), rtol=1e-6)


def _ten_bar(L=3000.0, F=200e3):
    nodes = [[2 * L, L], [2 * L, 0], [L, L], [L, 0], [0, 0], [0, L]]
    mems = [[4, 2], [2, 0], [5, 3], [3, 1], [2, 3], [0, 1], [4, 3], [5, 2], [2, 1], [3, 0]]
    return (
        _solved_simple(
            nodes,
            mems,
            [RHS(50, 50, 3)] * 10,
            [(1, [0, -F, 0]), (3, [0, -F, 0])],
            [(XYHingedSupport, 4), (XYHingedSupport, 5)],
        ),
        nodes,
        mems,
        F,
    )


def test_ten_bar_truss_node_equilibrium_and_global_statics():
    t, nodes, mems, F = _ten_bar()
    N = [m.nodal_forces[0]["N"][0] for m in t.members.values()]
    balance = np.zeros((6, 2))
    for (a, b), n in zip(mems, N):
        d = np.array(nodes[b], float) - np.array(nodes[a], float)
        d /= np.linalg.norm(d)
        balance[a] += n * d  # tension pulls node a toward b
        balance[b] -= n * d
    ext = np.zeros((6, 2))
    ext[1] = [0, -F]
    ext[3] = [0, -F]
    r = t.fem.reactions(0)
    for node_idx in (4, 5):
        ext[node_idx] += r[t.fem.nodes.index(t.nodes[node_idx].fem_node)][:2]
    np.testing.assert_allclose(balance + ext, 0, atol=1e-6 * F)
    # global: vertical reactions sum to applied load, moment about left supports
    r4 = r[t.fem.nodes.index(t.nodes[4].fem_node)]
    r5 = r[t.fem.nodes.index(t.nodes[5].fem_node)]
    assert r4[1] + r5[1] == pytest.approx(2 * F, rel=1e-9)
    assert r4[0] + r5[0] == pytest.approx(0, abs=1e-6)


def _k_truss(q=-25.0):
    t = SlopedTruss(h2=2000, h1=1500, dx1=1000, dx2=1000)
    t.generate_topology("K", 4)
    t.generate_supports()
    t.generate_joints()
    t.generate_uniform_load(q=q)
    t.generate_fem(model="no_eccentricity")
    t.structural_analysis(load_id=t.load_ids[0], support_method="REM")
    return t


def test_sloped_k_truss_global_statics():
    q = -25.0
    t = _k_truss(q)
    # the load acts per unit length of the top chord members (global y direction)
    total = abs(q) * sum(m.length() for m in t.top_chord)
    r = [reaction(t, n, 0) for n in (t.supports[0].node, t.supports[1].node)]
    assert r[0][1] + r[1][1] == pytest.approx(total, rel=1e-5)
    assert r[0][1] == pytest.approx(r[1][1], rel=1e-6)  # symmetric truss and load
    assert r[0][0] + r[1][0] == pytest.approx(0, abs=1e-5)
    # moment equilibrium about the left support (Rx of the right support is zero: y-roller)
    xs = [t.supports[0].node.x, t.supports[1].node.x]
    span = xs[1] - xs[0]
    xc = np.mean([n.x for n in t.top_nodes])
    assert r[1][1] * span == pytest.approx(total * (xc - xs[0]), rel=1e-6)
    # mid-span deflection is downward and symmetric
    uy = [n.u[0][1] for n in t.fem.nodes]
    assert min(uy) < 0
    mid = t.top_nodes[len(t.top_nodes) // 2]
    assert mid.fem_node.u[0][1] == pytest.approx(min(uy), rel=0.05)


def test_sloped_k_truss_chord_forces_match_bending_analogy():
    """Midspan chord forces ~ M/h (|N_top| = |N_bottom|, coupled)."""
    q = -25.0
    t = _k_truss(q)
    L = t.span
    Mmax = abs(q) * sum(m.length() for m in t.top_chord) * L / 8
    h = t.Hmid  # distance between top chord apex and bottom chord at midspan
    top_mid = [
        m for m in t.top_chord if abs(m.nodes[0].x - L / 2) < 1 or abs(m.nodes[1].x - L / 2) < 1
    ]
    bot_mid = [
        m
        for m in t.bottom_chord
        if m.nodes[0].x < L / 2 < m.nodes[1].x
        or abs(m.nodes[0].x - L / 2) < 1
        or abs(m.nodes[1].x - L / 2) < 1
    ]
    Nt = min(min(m.nodal_forces[0]["N"]) for m in top_mid)
    Nb = max(max(m.nodal_forces[0]["N"]) for m in bot_mid)
    assert Nt < 0 < Nb
    # moment/lever-arm estimate within 15 % (rigid joints and sloped chord ignored)
    assert abs(Nt) == pytest.approx(Mmax / h, rel=0.15)
    assert Nb == pytest.approx(Mmax / h, rel=0.15)


def _vierendeel(span=8000.0, height=1000.0, panels=4, P=-10e3):
    t = VierendeelTruss(span=span, height=height, panels=panels)
    quiet(t.generate_topology, nel_chord=2, nel_brace=2)
    t.generate_supports()
    t.generate_chord_point_load(p=[0.5 * P, P])
    t.generate_fem(model="no_eccentricity")
    t.structural_analysis(load_id=t.load_ids[0], support_method="REM", design=False)
    return t


def test_vierendeel_global_statics_and_symmetry():
    P = -10e3
    t = _vierendeel(P=P)
    total = abs(P) * 4  # two half-loads at the ends + three full loads
    r0 = reaction(t, t.bottom_nodes[0], 0)
    r1 = reaction(t, t.bottom_nodes[-1], 0)
    assert r0[1] + r1[1] == pytest.approx(total, rel=1e-9)
    assert r0[1] == pytest.approx(r1[1], rel=1e-8)
    assert r0[0] == pytest.approx(0, abs=1e-5)
    # symmetric deflections of top nodes
    uy = [n.fem_node.u[0][1] for n in t.top_nodes]
    np.testing.assert_allclose(uy, uy[::-1], rtol=1e-8)


def test_vierendeel_midspan_deflection_vs_composite_beam():
    """Vierendeel lies between a fully composite beam of the chords and non-composite chords.

    Three quarter-point loads P: delta = 19 P L^3 / (384 E I).
    """
    L, h, P = 8000.0, 1000.0, 10e3
    t = _vierendeel(span=L, height=h, P=-P)
    top, bot = t.top_chord[0].cross_section, t.bottom_chord[0].cross_section
    A1, A2 = top.A, bot.A
    I = A1 * A2 / (A1 + A2) * h**2 + top.Iy + bot.Iy
    beam = 19 * P * L**3 / (384 * E_STEEL * I)
    mid = -t.top_nodes[2].fem_node.u[0][1]
    noncomposite = 19 * P * L**3 / (384 * E_STEEL * (top.Iy + bot.Iy))
    assert beam < mid < noncomposite


def _solved_portal_truss():
    p = PortalTruss()
    quiet(
        p.create_truss,
        topology="K",
        ndiv=3,
        h2=2000,
        h1=1500,
        dx=0,
        nel_chord=6,
        nel_brace=4,
        first_diagonal_up=True,
    )
    q = -25.0
    quiet(p.generate_uniform_load, "truss", q=q, ltype="snow")
    quiet(p.create_columns, profile=SHS(250, 8), hinges=[False, False], nel=[8, 4])
    quiet(p.create_truss_to_column_joints, y_joint_node=True)
    quiet(p.generate_supports)
    p.symmetry()
    quiet(p.generate_fem, truss_eccentricity=True, column_eccentricity=True)
    quiet(p.structural_analysis, load_id=p.load_ids[0], support_method="REM")
    return p, [reaction(p, n, 0) for n in p.nodes[:2]]


def test_portal_truss_symmetric_reactions():
    p, r = _solved_portal_truss()
    assert r[0][1] == pytest.approx(r[1][1], rel=1e-6)
    assert r[0][0] + r[1][0] == pytest.approx(0, abs=1e-3)
    assert r[0][2] == pytest.approx(-r[1][2], rel=1e-6)


def test_portal_truss_vertical_reaction_equals_applied_load():
    """Bug B1 fixed: the truss loads are applied once. The model applies them on the chord
    elements only (the eccentricity stubs at the column joints are unloaded), hence ~1.3 % less
    than the full chord length times q."""
    p, r = _solved_portal_truss()
    total = 25.0 * sum(m.length() for m in p.truss.top_chord)
    vertical = r[0][1] + r[1][1]
    assert vertical < total
    assert vertical == pytest.approx(total, rel=0.02)
