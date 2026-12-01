"""Uniform section drawing: every section draws itself through ``SectionDrawing.draw`` (Agg smoke tests)."""

import types
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402
from pytest import approx  # noqa: E402

import metku.eurocodes.gen1.en1992.en1992_1_1 as ec2  # noqa: E402
from metku.materials.timber_data import T  # noqa: E402
from metku.sections.composite.composite_beam import CompositeIBeam, CompositeSlab, ConcreteSlab  # noqa: E402
from metku.sections.composite.composite_column import ConcreteFilledTube  # noqa: E402
from metku.sections.drawing import OutlinePart, SectionDrawing, signed_area  # noqa: E402
from metku.sections.steel.CHS import CHS  # noqa: E402
from metku.sections.steel.ISection import HEA, IPE  # noqa: E402
from metku.sections.steel.RHS import RHS, SHS  # noqa: E402
from metku.sections.steel.wi import WISection  # noqa: E402
from metku.sections.steel.wq import WQSection  # noqa: E402
from metku.sections.timber.timber_section import TimberSection  # noqa: E402


def _beam():
    mat = types.SimpleNamespace(density=2500, RH=50)
    return CompositeIBeam(6000, IPE(300), ConcreteSlab(120, mat))


def _column():
    return ConcreteFilledTube(3000, RHS(200, 200, 8), types.SimpleNamespace(density=2500),
                              rebar=ec2.Rebar(16), rebar_pos=[70, 70])


MAKERS = {
    "IPE": lambda: IPE(300),
    "HEA": lambda: HEA(200),
    "RHS": lambda: RHS(200, 100, 8),
    "SHS": lambda: SHS(100, 5),
    "CHS": lambda: CHS(168.3, 6.3),
    "WI": lambda: WISection(500, 8, [200, 250], [12, 15]),
    "WQ": lambda: WQSection(400, 8, [150, 250], [10, 12]),
    "timber": lambda: TimberSection(100, 200, T.C24),
    "composite beam": _beam,
    "composite column": _column,
}


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.mark.parametrize("name", MAKERS)
class TestEverySectionDraws:
    def test_is_drawable_and_returns_axes(self, name):
        s = MAKERS[name]()
        assert isinstance(s, SectionDrawing)
        ax = s.draw()
        assert ax.patches and ax.get_aspect() in (1.0, "equal")

    def test_draws_into_given_axes(self, name):
        _, ax = plt.subplots(1)
        assert MAKERS[name]().draw(ax=ax) is ax

    def test_outline_parts_are_closed_simple_rings(self, name):
        for part in MAKERS[name]().outline():
            assert isinstance(part, OutlinePart) and part.rings
            assert all(len(r) >= 3 and abs(signed_area(r)) > 0 for r in part.rings)

    def test_origin_and_rotation_move_the_drawing(self, name):
        s = MAKERS[name]()
        ax0 = s.draw()
        ax1 = s.draw(origin=(1000.0, 500.0), theta=30)
        assert ax1.dataLim.x0 != approx(ax0.dataLim.x0)
        assert ax1.dataLim.y1 > ax0.dataLim.y1

    def test_style_override(self, name):
        ax = MAKERS[name]().draw(facecolor="none", edgecolor="r")
        assert all(p.get_edgecolor()[:3] == (1.0, 0.0, 0.0) for p in ax.patches)


class TestOutlineGeometry:
    def test_rolled_i_outline_area_matches_section_area(self):
        s = IPE(300)
        area = sum(signed_area(r) for r in s.outline()[0].rings)
        assert area == approx(s.A, rel=0.01)  # fillets are approximated by polylines

    def test_welded_i_outline_area_is_exact(self):
        s = WISection(500, 8, [200, 250], [12, 15])
        assert signed_area(s.outline()[0].rings[0]) == approx(s.A)

    def test_rhs_outline_is_ring_with_hole(self):
        s = RHS(200, 100, 8)
        outer, inner = s.outline()[0].rings
        assert abs(signed_area(outer)) - abs(signed_area(inner)) == approx(s.A, rel=0.005)

    def test_chs_outline_area(self):
        c = CHS(168.3, 6.3)
        outer, inner = c.outline()[0].rings
        assert abs(signed_area(outer)) - abs(signed_area(inner)) == approx(c.A, rel=0.01)

    def test_wq_outline_area(self):
        s = WQSection(400, 8, [150, 250], [10, 12])
        assert sum(abs(signed_area(p.rings[0])) for p in s.outline()) == approx(s.A, rel=1e-6)

    def test_timber_outline_follows_fire_reduction(self):
        s = TimberSection(100, 200, T.C24)
        assert abs(signed_area(s.outline()[0].rings[0])) == approx(20000)
        s.R = 30
        assert abs(signed_area(s.outline()[0].rings[0])) == approx(s.B * s.H)

    def test_composite_beam_slab_sits_on_the_steel(self):
        b = _beam()
        steel, slab = b.outline()[0], b.outline()[-1]
        assert min(y for _, y in slab.rings[0]) == approx(max(y for _, y in steel.rings[0]))
        assert slab.kind == "concrete"

    def test_composite_slab_has_deck_and_concrete(self):
        s = CompositeSlab(150, types.SimpleNamespace(density=2500), 50)
        assert [p.label for p in s.outline(0, 1000)] == ["deck", "concrete"]

    def test_column_has_four_rebars(self):
        assert [p.kind for p in _column().outline()].count("rebar") == 4

    def test_rotation_by_90_swaps_extent(self):
        s = RHS(200, 100, 8)
        a, b = s.draw(), s.draw(theta=90)
        assert (b.dataLim.width, b.dataLim.height) == approx((a.dataLim.height, a.dataLim.width), rel=1e-6)


class TestHooksAndLegacy:
    def test_field_overlay_is_reserved(self):
        with pytest.raises(NotImplementedError, match="not implemented"):
            IPE(300).draw(field=lambda x, y: 0.0)

    def test_centroid_marker(self):
        ax = WISection(500, 8, [200, 250], [12, 15]).draw(show_centroid=True)
        (marker,) = ax.lines
        assert marker.get_xdata()[0] == 0.0

    def test_wi_centroid_is_off_mid_depth_for_asymmetric_section(self):
        assert WISection(500, 8, [200, 250], [12, 15]).centroid_offset() != approx(0.0, abs=1.0)

    @pytest.mark.parametrize("kw", [{"axes": True}, {"name": "x"}, {"plot_centroid": True}])
    def test_old_keywords_still_work_with_a_deprecation_warning(self, kw):
        s = WISection(500, 8, [200, 250], [12, 15])
        if "axes" in kw:
            kw = {"axes": plt.subplots(1)[1]}
        with pytest.warns(DeprecationWarning):
            s.draw(**kw)

    def test_old_positional_signature_of_ISection_works(self):
        _, ax = plt.subplots(1)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert IPE(300).draw(ax, [10.0, 20.0], 0) is ax

    def test_legacy_slab_draw_still_works(self):
        _, ax = plt.subplots(1)
        mat = types.SimpleNamespace(density=2500, RH=50)
        assert ConcreteSlab(120, mat).draw(ax, 0, 1000) is ax

    def test_welded_box_is_not_drawable_yet(self):
        with pytest.raises(NotImplementedError):
            SectionDrawing().draw()
