"""Semi-rigid member-end joints (frame2d ``Sj1``/``Sj2`` ported to raami).

Sj is the rotational stiffness of the end connection in N*mm/rad (inf = rigid, 0 = hinge).
Reference: cantilever with a rotational spring k at the root, tip load P:
    delta = P L^3 / (3 E I) + P L^2 / k
"""

import numpy as np
import pytest

from raami_helpers import (
    E_STEEL,
    IPE,
    FixedSupport,
    FrameNode,
    PointLoad,
    Raami,
    SteelFrameMember,
    cantilever,
    disp,
    solve,
)


def spring_cantilever(Sj1=np.inf, Sj2=np.inf, L=3000.0, P=-5000.0, nel=4, root_first=True):
    f = Raami("sj")
    n1, n2 = FrameNode(0, 0), FrameNode(L, 0)
    f.add(n1)
    f.add(n2)
    nodes = [n1, n2] if root_first else [n2, n1]
    m = SteelFrameMember(nodes, IPE(200), "beam", nel=nel, Sj1=Sj1, Sj2=Sj2)
    f.add(m)
    f.add(FixedSupport(n1))
    f.add(PointLoad(n2, [0, P, 0], load_id=0))
    return f, m


@pytest.mark.parametrize("k", [1e9, 5e10, 1e12])
def test_root_spring_tip_deflection(k):
    L, P = 3000.0, -5000.0
    f, _ = spring_cantilever(Sj1=k, L=L, P=P)
    solve(f)
    I = IPE(200).Iy
    expected = P * L**3 / (3 * E_STEEL * I) + P * L**2 / k
    assert disp(f.nodes[1], 0)[1] == pytest.approx(expected, rel=1e-9)


def test_end_spring_on_second_end():
    L, P, k = 3000.0, -5000.0, 5e10
    f, _ = spring_cantilever(Sj2=k, root_first=False, L=L, P=P)
    solve(f)
    I = IPE(200).Iy
    # Sj2 is at the root here (member runs tip -> root)
    expected = P * L**3 / (3 * E_STEEL * I) + P * L**2 / k
    assert disp(f.nodes[1], 0)[1] == pytest.approx(expected, rel=1e-9)


def test_infinite_stiffness_is_rigid_and_defaults_are_rigid():
    f, m = cantilever()
    assert m.Sj1 == np.inf and m.Sj2 == np.inf
    solve(f)
    ref = disp(f.nodes[1], 0)[1]
    g, _ = spring_cantilever(Sj1=np.inf)
    solve(g)
    assert disp(g.nodes[1], 0)[1] == pytest.approx(ref, rel=1e-12)


def test_setter_after_fem_generation_updates_the_analysis():
    L, P, k = 3000.0, -5000.0, 5e10
    f, m = spring_cantilever()
    solve(f)
    m.Sj1 = k
    solve(f)
    I = IPE(200).Iy
    assert disp(f.nodes[1], 0)[1] == pytest.approx(
        P * L**3 / (3 * E_STEEL * I) + P * L**2 / k, rel=1e-9
    )


def test_hinge_flag_wins_over_spring():
    f, m = spring_cantilever(Sj1=1e10)
    m.add_hinge(0)
    assert m.hinges[0] is True
    f.generate_fem()
    assert m.fem_elements[0].releases


def test_invalid_stiffness_rejected():
    f, m = spring_cantilever()
    with pytest.raises(ValueError):
        m.Sj1 = -1.0
