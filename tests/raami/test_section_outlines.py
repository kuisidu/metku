"""Section outline geometry and the section view (pure geometry, no plotly needed)."""

import math

import numpy as np
import pytest

import raami_helpers  # noqa: F401  (import order/backend bootstrap)
from metku.sections.steel.CHS import CHS
from metku.sections.steel.ISection import IPE
from metku.sections.steel.RHS import SHS
from metku.visualization.model_data import profile_info
from metku.visualization.sections import ProfileInfo, section_outline


def area(ring):
    xs, ys = np.array(ring).T
    return 0.5 * float(np.dot(xs[:-1], ys[1:]) - np.dot(xs[1:], ys[:-1]))


def net_area(rings):
    outer, *holes = rings
    return abs(area(outer)) - sum(abs(area(h)) for h in holes)


def test_i_section_outline_is_symmetric_and_has_the_section_area():
    info = ProfileInfo("I", "I", "I", {"h": 300.0, "b": 150.0, "tw": 7.0, "tf": 10.0})
    (ring,) = section_outline(info)
    pts = np.array(ring)
    assert ring[0] == ring[-1] and len(ring) == 13
    assert pts[:, 0].max() == 75 and pts[:, 1].max() == 150
    assert pts[:, 0].min() == -75 and pts[:, 1].min() == -150  # centred bounding box
    assert net_area([ring]) == pytest.approx(2 * 150 * 10 + 280 * 7)


def test_rhs_and_chs_outlines_have_holes_and_the_tube_area():
    rhs = section_outline(ProfileInfo("R", "RHS", "RHS", {"h": 200.0, "b": 100.0, "t": 8.0}))
    assert len(rhs) == 2 and net_area(rhs) == pytest.approx(200 * 100 - 184 * 84)
    chs = section_outline(ProfileInfo("C", "CHS", "CHS", {"d": 200.0, "t": 8.0}))
    assert len(chs) == 2
    assert net_area(chs) == pytest.approx(math.pi * (100**2 - 92**2), rel=0.01)  # 32-gon


@pytest.mark.parametrize(
    "info",
    [
        ProfileInfo("x", "Weird", "generic", {"h": 120.0, "b": 60.0}, 5000.0),
        ProfileInfo("x", "Weird", "generic", {}, 400.0),
        ProfileInfo("x", "I", "I", {"h": 100.0}, 400.0),  # missing dimensions -> fallback
        ProfileInfo("x", "CHS", "CHS", {"d": 10.0, "t": 9.0}),  # solid
    ],
)
def test_unknown_or_incomplete_profiles_fall_back_to_a_closed_shape(info):
    rings = section_outline(info)
    assert rings and all(r[0] == r[-1] and len(r) >= 5 for r in rings)


def test_adapter_recognises_raami_profiles():
    i, shs, chs = profile_info(IPE(300)), profile_info(SHS(250, 8)), profile_info(CHS(200, 8))
    assert (i.kind, shs.kind, chs.kind) == ("I", "RHS", "CHS")
    assert i.name == "IPE 300" and i.depth == 300 and i.area == pytest.approx(IPE(300).A)
    assert chs.dims == {"d": 200.0, "t": 8.0}
    (ring,) = section_outline(i)
    assert net_area([ring]) == pytest.approx(IPE(300).A, rel=0.05)  # root radius ignored
    assert net_area(section_outline(shs)) == pytest.approx(SHS(250, 8).A, rel=0.05)
    assert profile_info(object()).kind == "generic"
