"""Analytical verification of the Raami frame model (FEM results vs hand calculations).

Units: mm, N, MPa. Tolerances are tight where the FEM is exact (beam elements
with exact shape functions) and ~1-2 % where the hand formula neglects axial
deformation.
"""
import numpy as np
import pytest

from raami_helpers import (E_STEEL, HEA, IPE, FixedSupport, FrameNode, LineLoad,
                           PointLoad, Raami, SteelFrameMember, XYHingedSupport,
                           YHingedSupport, cantilever, disp, portal_frame,
                           reaction, simply_supported_beam, solve)
from metku.raami.frame_loads import LoadCase, LoadCombination


def test_simply_supported_beam_udl():
    L, q = 6000.0, -10.0
    f, m = simply_supported_beam(L=L, q=q, nel=6)
    solve(f)
    Iy = IPE(300).Iy
    mid = m.fem_nodes[3]
    assert mid.u[0][1] == pytest.approx(5 * q * L**4 / (384 * E_STEEL * Iy), rel=1e-9)
    # end rotations: qL^3/(24EI)
    assert disp(f.nodes[0], 0)[2] == pytest.approx(q * L**3 / (24 * E_STEEL * Iy), rel=1e-9)
    assert disp(f.nodes[1], 0)[2] == pytest.approx(-q * L**3 / (24 * E_STEEL * Iy), rel=1e-9)
    for n in f.nodes:
        assert reaction(f, n, 0)[1] == pytest.approx(-q * L / 2, rel=1e-9)
        assert reaction(f, n, 0)[0] == pytest.approx(0, abs=1e-6)
    # internal forces: M = qL^2/8, V = qL/2, N = 0
    assert m.MyEd[0] == pytest.approx(abs(q) * L**2 / 8, rel=1e-9)
    assert abs(m.VzEd[0]) == pytest.approx(abs(q) * L / 2, rel=1e-9)
    assert m.NEd[0] == pytest.approx(0, abs=1e-6)
    forces = m.nodal_forces[0]
    xs = np.linspace(0, L, 7)
    expected_M = abs(q) * xs * (L - xs) / 2
    np.testing.assert_allclose(forces["My"], expected_M, atol=1e-3 * abs(q) * L**2 / 8 * 1e-3)


def test_cantilever_point_load():
    L, P = 3000.0, -5000.0
    f, m = cantilever(L=L, P=P)
    solve(f)
    Iy = IPE(200).Iy
    tip = disp(f.nodes[1], 0)
    assert tip[1] == pytest.approx(P * L**3 / (3 * E_STEEL * Iy), rel=1e-9)
    assert tip[2] == pytest.approx(P * L**2 / (2 * E_STEEL * Iy), rel=1e-9)
    assert tip[0] == pytest.approx(0, abs=1e-9)
    r = reaction(f, f.nodes[0], 0)
    assert r[1] == pytest.approx(-P, rel=1e-9)
    assert r[2] == pytest.approx(-P * L, rel=1e-9)
    assert abs(m.MyEd[0]) == pytest.approx(abs(P) * L, rel=1e-9)


def test_axial_load_on_column():
    L, N = 2500.0, -80e3
    f = Raami("col")
    n1, n2 = FrameNode(0, 0), FrameNode(0, L)
    f.add(n1)
    f.add(n2)
    prof = HEA(200)
    c = SteelFrameMember([n1, n2], prof, "column", nel=2)
    f.add(c)
    f.add(FixedSupport(n1))
    f.add(PointLoad(n2, [0, N, 0], load_id=0))
    solve(f)
    assert disp(n2, 0)[1] == pytest.approx(N * L / (E_STEEL * prof.A), rel=1e-9)
    assert c.NEd[0] == pytest.approx(N, rel=1e-9)
    assert reaction(f, n1, 0)[1] == pytest.approx(-N, rel=1e-9)


def test_inclined_member_statics():
    """Inclined member pinned at n1, roller (y) at n2, horizontal load at n2.

    The resultant at n2 must act along the member axis (0.6, 0.8): Ry2 = 4/3 Px, N = 5/3 Px.
    """
    f = Raami("incl")
    n1, n2 = FrameNode(0, 0), FrameNode(3000, 4000)
    f.add(n1)
    f.add(n2)
    m = SteelFrameMember([n1, n2], IPE(300), "beam", nel=4)
    f.add(m)
    f.add(XYHingedSupport(n1))
    f.add(YHingedSupport(n2))
    P = 6000.0
    f.add(PointLoad(n2, [P, 0, 0], load_id=0))
    solve(f)
    assert reaction(f, n2, 0)[1] == pytest.approx(4 * P / 3, rel=1e-6)
    assert reaction(f, n1, 0)[0] == pytest.approx(-P, rel=1e-6)
    assert reaction(f, n1, 0)[1] == pytest.approx(-4 * P / 3, rel=1e-6)
    assert m.NEd[0] == pytest.approx(5 * P / 3, rel=1e-6)
    assert m.MyEd[0] == pytest.approx(0, abs=1e-2)

def test_portal_frame_fixed_bases_udl():
    H, L, q = 4000.0, 8000.0, -20.0
    f, ns, (c1, b, c2) = portal_frame(H=H, L=L, q=q)
    solve(f)
    Ic, Ib = HEA(240).Iy, IPE(360).Iy
    w = abs(q)
    # slope-deflection: symmetric joint rotation theta
    theta = w * L**2 / 12 / (4 * E_STEEL * Ic / H + 2 * E_STEEL * Ib / L)
    H_hand = 6 * E_STEEL * Ic * theta / H**2
    M_base_hand = 2 * E_STEEL * Ic / H * theta
    M_top_hand = 4 * E_STEEL * Ic / H * theta
    r1, r2 = reaction(f, ns[0], 0), reaction(f, ns[3], 0)
    # vertical reactions: exact
    assert r1[1] == pytest.approx(w * L / 2, rel=1e-9)
    assert r2[1] == pytest.approx(w * L / 2, rel=1e-9)
    # horizontal thrust: hand calc neglects axial deformation (<1 %)
    assert r1[0] == pytest.approx(H_hand, rel=0.01)
    assert r2[0] == pytest.approx(-H_hand, rel=0.01)
    assert abs(r1[2]) == pytest.approx(M_base_hand, rel=0.02)
    assert abs(r2[2]) == pytest.approx(M_base_hand, rel=0.02)
    # joint rotation
    assert disp(ns[1], 0)[2] == pytest.approx(-theta, rel=0.02)
    assert disp(ns[2], 0)[2] == pytest.approx(theta, rel=0.02)
    # beam midspan moment: wL^2/8 - M_top
    M_mid_hand = w * L**2 / 8 - M_top_hand
    assert b.nodal_forces[0]["My"][4] == pytest.approx(M_mid_hand, rel=0.02)
    # beam midspan deflection: 5wL^4/(384EI) - M_top L^2/(8EI)
    d_hand = -(5 * w * L**4 / (384 * E_STEEL * Ib) - M_top_hand * L**2 / (8 * E_STEEL * Ib))
    assert b.fem_nodes[4].u[0][1] == pytest.approx(d_hand, rel=0.02)
    # symmetry
    assert disp(ns[1], 0)[0] == pytest.approx(-disp(ns[2], 0)[0], abs=1e-9)
    assert disp(ns[1], 0)[1] == pytest.approx(disp(ns[2], 0)[1], rel=1e-9)


def test_portal_frame_hinged_beam_ends():
    """Beam hinged at both ends: acts as simply supported beam, columns carry only axial load."""
    H, L, q = 4000.0, 8000.0, -20.0
    f, ns, (c1, b, c2) = portal_frame(H=H, L=L, q=q)
    b.hinges = [True, True]
    solve(f)
    Ib = IPE(360).Iy
    assert b.fem_nodes[4].u[0][1] == pytest.approx(5 * q * L**4 / (384 * E_STEEL * Ib), rel=0.02)
    assert reaction(f, ns[0], 0)[1] == pytest.approx(abs(q) * L / 2, rel=1e-9)
    assert reaction(f, ns[0], 0)[0] == pytest.approx(0, abs=1e-3)
    assert abs(reaction(f, ns[0], 0)[2]) < 1e-3
    assert b.nodal_forces[0]["My"][0] == pytest.approx(0, abs=1e-3)
    assert b.MyEd[0] == pytest.approx(abs(q) * L**2 / 8, rel=1e-6)


def test_portal_frame_sway_load():
    """Fixed-base portal under horizontal eaves load: slope-deflection solution."""
    H, L, P = 4000.0, 8000.0, 10000.0
    f, ns, (c1, b, c2) = portal_frame(H=H, L=L, q=0.0)
    f.add(PointLoad(ns[1], [P, 0, 0], load_id=0))
    solve(f)
    Ic, Ib = HEA(240).Iy, IPE(360).Iy
    a = 2 * E_STEEL * Ic / H
    c = 6 * E_STEEL * Ib / L
    # unknowns theta, delta. Joint equilibrium: (2a + c) theta - 3a/h delta = 0.
    # Shear equilibrium per column: a (6 delta/h - 3 theta)/h = P/2.
    A = np.array([[2 * a + c, -3 * a / H],
                  [-3 * a / H, 6 * a / H**2]])
    theta, delta = np.linalg.solve(A, [0.0, P / 2])
    assert disp(ns[1], 0)[0] == pytest.approx(delta, rel=0.01)
    assert abs(disp(ns[1], 0)[2]) == pytest.approx(abs(theta), rel=0.02)
    r1, r2 = reaction(f, ns[0], 0), reaction(f, ns[3], 0)
    assert r1[0] + r2[0] == pytest.approx(-P, rel=1e-9)
    assert r1[0] == pytest.approx(-P / 2, rel=0.02)
    # global moment equilibrium about the left base
    assert r1[2] + r2[2] + L * r2[1] == pytest.approx(P * H, rel=1e-9)
    assert r1[1] + r2[1] == pytest.approx(0, abs=1e-6)


def test_two_span_continuous_beam():
    """Two collinear members form a two-span continuous beam: R = 3qL/8, 10qL/8, 3qL/8."""
    L, q = 5000.0, -10.0
    g = Raami("continuous")
    nn = [FrameNode(0, 0), FrameNode(L, 0), FrameNode(2 * L, 0)]
    for n in nn:
        g.add(n)
    m1 = SteelFrameMember(nn[:2], IPE(300), "beam", nel=4)
    m2 = SteelFrameMember(nn[1:], IPE(300), "beam", nel=4)
    g.add(m1)
    g.add(m2)
    g.add(XYHingedSupport(nn[0]))
    g.add(YHingedSupport(nn[1]))
    g.add(YHingedSupport(nn[2]))
    g.add(LineLoad(m1, [q, q], "y", 0))
    g.add(LineLoad(m2, [q, q], "y", 0))
    solve(g)
    w = abs(q)
    assert reaction(g, nn[0], 0)[1] == pytest.approx(3 * w * L / 8, rel=1e-9)
    assert reaction(g, nn[1], 0)[1] == pytest.approx(10 * w * L / 8, rel=1e-9)
    assert reaction(g, nn[2], 0)[1] == pytest.approx(3 * w * L / 8, rel=1e-9)
    # support moment wL^2/8 hogging, shared by both members
    assert m1.MyEd[0] == pytest.approx(-w * L**2 / 8, rel=1e-9)
    assert m2.MyEd[0] == pytest.approx(-w * L**2 / 8, rel=1e-9)
    # rotation at middle support is zero by symmetry
    assert disp(nn[1], 0)[2] == pytest.approx(0, abs=1e-9)


def test_linear_superposition_of_load_cases():
    """Results for a combined case equal the factored sum of the individual cases."""
    L = 6000.0
    f, m = simply_supported_beam(L=L, q=0.0, load_id=1)
    f.loads.clear()
    f.load_cases.clear()
    f.load_ids.clear()
    m.loads.clear()
    dead = LineLoad(m, [-4, -4], "y", 1, ltype="dead", name="G")
    live = LineLoad(m, [-6, -6], "y", 2, ltype="live", name="Q")
    lc1, lc2 = LoadCase(1, [dead]), LoadCase(2, [live])
    f.add(lc1)
    f.add(lc2)
    f.add(LoadCombination(10, "ULS", [lc1, lc2]))
    solve(f, "ALL")
    mid = m.fem_nodes[3]
    d1, d2, dc = mid.u[1][1], mid.u[2][1], mid.u[10][1]
    assert dc == pytest.approx(1.15 * d1 + 1.5 * d2, rel=1e-9)
    # ULS: 1.15*G + 1.5*Q (leading variable) => w = 1.15*4 + 1.5*6 = 13.6
    assert reaction(f, f.nodes[0], 10)[1] == pytest.approx(13.6 * L / 2, rel=1e-9)


@pytest.mark.xfail(strict=True, reason=(
    "BUG (framefem, surfaced via LoadCombination): several LineLoads on one element in the same load "
    "case give wrong internal forces (spurious end moment); reactions/displacements are correct"))
def test_combination_internal_forces_multiple_line_loads():
    L = 6000.0
    f, m = simply_supported_beam(L=L, q=0.0, load_id=1)
    f.loads.clear()
    f.load_cases.clear()
    f.load_ids.clear()
    m.loads.clear()
    lc1 = LoadCase(1, [LineLoad(m, [-4, -4], "y", 1, ltype="dead", name="G")])
    lc2 = LoadCase(2, [LineLoad(m, [-6, -6], "y", 2, ltype="live", name="Q")])
    f.add(lc1)
    f.add(lc2)
    f.add(LoadCombination(10, "ULS", [lc1, lc2]))
    solve(f, "ALL", design=False)
    assert m.nodal_forces[10]["My"][0] == pytest.approx(0, abs=1.0)


@pytest.mark.xfail(strict=True, reason=(
    "BUG (framefem, surfaced via LoadCombination): several LineLoads on one element in the same load "
    "case give wrong internal forces (spurious end moment); reactions/displacements are correct"))
def test_combination_internal_forces_multiple_line_loads():
    L = 6000.0
    f, m = simply_supported_beam(L=L, q=0.0, load_id=1)
    f.loads.clear()
    f.load_cases.clear()
    f.load_ids.clear()
    m.loads.clear()
    lc1 = LoadCase(1, [LineLoad(m, [-4, -4], "y", 1, ltype="dead", name="G")])
    lc2 = LoadCase(2, [LineLoad(m, [-6, -6], "y", 2, ltype="live", name="Q")])
    f.add(lc1)
    f.add(lc2)
    f.add(LoadCombination(10, "ULS", [lc1, lc2]))
    solve(f, "ALL", design=False)
    assert m.nodal_forces[10]["My"][0] == pytest.approx(0, abs=1.0)
    assert m.MyEd[10] == pytest.approx(13.6 * L**2 / 8, rel=1e-9)


def test_non_leading_variable_load_factor():
    """In the combination the second variable load is a companion load (psi0 = 0.7 for 'live')."""
    L = 6000.0
    f, m = simply_supported_beam(L=L, q=0.0, load_id=1)
    f.loads.clear()
    f.load_cases.clear()
    f.load_ids.clear()
    m.loads.clear()
    q1 = LineLoad(m, [-5, -5], "y", 1, ltype="live", name="Q1")
    q2 = LineLoad(m, [-5, -5], "y", 2, ltype="live", name="Q2")
    lc1, lc2 = LoadCase(1, [q1]), LoadCase(2, [q2])
    f.add(lc1)
    f.add(lc2)
    f.add(LoadCombination(10, "ULS", [lc1, lc2]))
    solve(f, "ALL", design=False)
    w = 1.5 * 5 + 1.5 * 0.7 * 5
    assert reaction(f, f.nodes[0], 10)[1] == pytest.approx(w * L / 2, rel=1e-9)


def test_buckling_length_euler_load():
    """SteelMember critical load uses Lcr = lcr_factor * L (Euler)."""
    L = 4000.0
    prof = HEA(200)
    n1, n2 = FrameNode(0, 0), FrameNode(0, L)
    m = SteelFrameMember([n1, n2], prof, "column", lcr=[0.7, 0.5])
    ncr_y, ncr_z = m.member.ncrit()
    assert ncr_y == pytest.approx(np.pi**2 * E_STEEL * prof.Iy / (0.7 * L) ** 2, rel=1e-9)
    assert ncr_z == pytest.approx(np.pi**2 * E_STEEL * prof.Iz / (0.5 * L) ** 2, rel=1e-9)
    # slenderness ratio scales with the buckling length factor
    lam = m.member.slenderness()
    m.lcr = np.array([1.4, 1.0])
    assert m.member.slenderness() == pytest.approx(2 * np.asarray(lam), rel=1e-9)


@pytest.mark.xfail(strict=True, raises=TypeError, reason=(
    "BUG: FrameMember.lcr setter passes a plain list to SteelMember.lcr, which expects an ndarray "
    "(constructor converts with np.array); ncrit/slenderness then raise TypeError"))
def test_lcr_setter_accepts_list():
    n1, n2 = FrameNode(0, 0), FrameNode(0, 4000)
    m = SteelFrameMember([n1, n2], HEA(200), "column")
    m.lcr = [0.7, 0.5]
    m.member.slenderness()


def test_self_weight_reaction():
    L = 6000.0
    f, m = simply_supported_beam(L=L, q=0.0)
    f.add_self_weight()
    solve(f, "ALL", design=False)
    # self weight load case id 100 is added; reaction = half of the member weight (N)
    w_kg = m.weight()
    g = 9.81
    assert reaction(f, f.nodes[0], 100)[1] == pytest.approx(w_kg * g / 2, rel=2e-3)
