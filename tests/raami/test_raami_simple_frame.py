"""simple_frame builder: topology, geometry, supports and analytic checks."""
import pytest

from raami_helpers import (HEA, IPE, FixedSupport, LineLoad, PointLoad,
                           XYHingedSupport, YHingedSupport, reaction, solve)
from metku.raami.frame_builders import simple_frame


@pytest.mark.parametrize("storeys,bays", [(1, 1), (2, 3), (3, 1)])
def test_counts(storeys, bays):
    f = simple_frame(storeys, bays, 3000, 6000)
    assert len(f.nodes) == (storeys + 1) * (bays + 1)
    assert len(f.columns) == storeys * (bays + 1)
    assert len(f.beams) == storeys * bays
    assert len(f.members) == len(f.columns) + len(f.beams)
    assert len(f.supports) == bays + 1


def test_geometry_profiles_and_nel():
    f = simple_frame(2, 2, 3500, 7000, nel=6)
    xs = {n.x for n in f.nodes}
    ys = {n.y for n in f.nodes}
    assert xs == {0, 7000, 14000}
    assert ys == {0, 3500, 7000}
    for c in f.columns:
        assert c.mtype == "column"
        assert c.num_elements == 6
        assert abs(c.length() - 3500) < 1e-9
        assert isinstance(c.cross_section, type(HEA(240)))
    for b in f.beams:
        assert b.mtype == "beam"
        assert abs(b.length() - 7000) < 1e-9
        assert isinstance(b.cross_section, type(IPE(360)))
        x1, x2 = b.coords()
        assert x1[1] == x2[1] > 0


@pytest.mark.parametrize("kind,cls", [("fixed", FixedSupport),
                                      ("xyhinged", XYHingedSupport),
                                      ("yhinged", YHingedSupport)])
def test_support_types(kind, cls):
    f = simple_frame(1, 2, 3000, 5000, supports=kind)
    assert len(f.supports) == 3
    assert all(isinstance(s, cls) for s in f.supports.values())


def test_no_supports_and_invalid():
    assert len(simple_frame(1, 1, 3000, 5000, supports=None).supports) == 0
    with pytest.raises(ValueError):
        simple_frame(1, 1, 3000, 5000, supports="foo")


def test_fixed_portal_horizontal_load_equilibrium():
    H, L, P = 4000.0, 8000.0, 10e3
    f = simple_frame(1, 1, H, L)
    f.add(PointLoad(f.grid[0][1], [P, 0, 0], load_id=0))
    solve(f)
    r0 = reaction(f, f.grid[0][0], 0)
    r1 = reaction(f, f.grid[1][0], 0)
    assert r0[0] + r1[0] == pytest.approx(-P, rel=1e-6)
    assert r0[1] + r1[1] == pytest.approx(0, abs=1e-3)
    # moment about the origin: the load P at height H gives -P*H
    M = r0[2] + r1[2] + r1[1] * L
    assert M - P * H == pytest.approx(0, abs=1e-3 * P * H)
    # equal columns, stiff-ish beam: both columns carry the same sign of shear
    assert r0[0] < 0 and r1[0] < 0


def test_two_bay_symmetric_gravity():
    H, L, q = 3500.0, 6000.0, -20.0
    f = simple_frame(1, 2, H, L)
    for b in f.beams:
        f.add(LineLoad(b, [q, q], "y", 0))
    solve(f)
    r = [reaction(f, f.grid[i][0], 0) for i in range(3)]
    assert sum(x[1] for x in r) == pytest.approx(-q * 2 * L, rel=1e-6)
    assert r[0][1] == pytest.approx(r[2][1], rel=1e-6)
    assert r[0][0] == pytest.approx(-r[2][0], rel=1e-6, abs=1e-6)
    assert r[0][2] == pytest.approx(-r[2][2], rel=1e-6)
    assert r[1][0] == pytest.approx(0, abs=1e-3)
    # continuous beam: the middle support takes more than the end supports
    assert r[1][1] > r[0][1]
