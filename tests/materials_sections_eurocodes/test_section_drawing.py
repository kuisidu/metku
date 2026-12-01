"""Uniform section drawing: every section draws itself through ``SectionDrawing.draw`` (Agg smoke tests)."""

import math
import types
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402
from pytest import approx  # noqa: E402

import metku.eurocodes.gen1.en1992.en1992_1_1 as ec2  # noqa: E402
from metku.eurocodes.gen1.en1994.constants import Concrete  # noqa: E402
from metku.materials.timber_data import T  # noqa: E402
from metku.sections.composite.composite_beam import CompositeIBeam, CompositeSlab, ConcreteSlab  # noqa: E402
from metku.sections.composite.composite_column import ConcreteFilledTube  # noqa: E402
from metku.sections.drawing import (
    OutlinePart,
    SectionDrawing,
    geometric_centroid,
    rectangle,
    signed_area,
)  # noqa: E402
from metku.sections.steel.CHS import CHS  # noqa: E402
from metku.sections.steel.ISection import HEA, IPE  # noqa: E402
from metku.sections.steel.RHS import RHS, SHS  # noqa: E402
from metku.sections.steel.wbox import WBSection  # noqa: E402
from metku.sections.steel.wi import WISection  # noqa: E402
from metku.sections.steel.wq import WQSection  # noqa: E402
from metku.sections.timber.timber_section import (  # noqa: E402
    HarjaPalkki,
    KaarevaPalkki,
    MahaPalkki,
    PulpettiPalkki,
    TimberSection,
)


def _beam():
    return CompositeIBeam(6000, IPE(300), ConcreteSlab(120, Concrete("C30/37")))


def _column():
    return ConcreteFilledTube(
        3000,
        RHS(200, 200, 8),
        types.SimpleNamespace(density=2500),
        rebar=ec2.Rebar(16),
        rebar_pos=[70, 70],
    )


MAKERS = {
    "IPE": lambda: IPE(300),
    "HEA": lambda: HEA(200),
    "RHS": lambda: RHS(200, 100, 8),
    "SHS": lambda: SHS(100, 5),
    "CHS": lambda: CHS(168.3, 6.3),
    "WI": lambda: WISection(500, 8, [200, 250], [12, 15]),
    "WQ": lambda: WQSection(400, 8, [150, 250], [10, 12]),
    "WB": lambda: WBSection(400, 8, 200, 12),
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
        assert [p.kind for p in s.outline()] == ["timber"]
        assert abs(signed_area(s.outline()[0].rings[0])) == approx(20000)
        s.R = 30
        residual = next(p for p in s.outline() if p.kind == "timber")
        assert abs(signed_area(residual.rings[0])) == approx(s.B * s.H)

    @pytest.mark.parametrize(
        "make",
        [
            lambda: TimberSection(100, 200, T.C24),
            lambda: TimberSection(100, 200, T.GL28c),
            lambda: TimberSection(100, 200, T.C24, sides_on_fire=4),
            lambda: PulpettiPalkki(100, 300, 600),
            lambda: HarjaPalkki(100, 300, 600),
            lambda: MahaPalkki(100, 300, 5),
            lambda: KaarevaPalkki(100, 300, 5, 5, 3000),
        ],
        ids=["C24", "GL28c", "four-sides", "Pulpetti", "Harja", "Maha", "Kaareva"],
    )
    @pytest.mark.parametrize("minutes", [15, 30, 60])
    def test_burnt_plus_residual_equals_original_area(self, make, minutes):
        s = make()
        original = s._B * s._H
        s.R = minutes
        parts = {p.kind: p for p in s.outline()}
        residual = abs(signed_area(parts["timber"].rings[0]))
        outer, hole = parts["burnt"].rings
        burnt = abs(signed_area(outer)) - abs(signed_area(hole))
        assert residual == approx(s.B * s.H)
        assert burnt > 0 and burnt + residual == approx(abs(signed_area(outer)))
        assert abs(signed_area(outer)) == approx(original, rel=1e-6)

    def test_burnt_area_matches_charring_depths_by_hand(self):
        # unprotected, fire on bottom and both sides: d = beta_n t + d0 = 0.8*30 + 7 = 31 mm
        s = TimberSection(100, 200, T.C24)
        s.R = 30
        parts = {p.kind: p for p in s.outline()}
        burnt = abs(signed_area(parts["burnt"].rings[0])) - abs(
            signed_area(parts["burnt"].rings[1])
        )
        assert burnt == approx(100 * 200 - (100 - 62) * (200 - 31))
        x0, y0, x1, y1 = (
            min(p[0] for p in parts["timber"].rings[0]),
            min(p[1] for p in parts["timber"].rings[0]),
            max(p[0] for p in parts["timber"].rings[0]),
            max(p[1] for p in parts["timber"].rings[0]),
        )
        assert (x0, x1) == approx((-50 + 31, 50 - 31)) and (y0, y1) == approx((-100 + 31, 100))
        assert "charred depth" in parts["burnt"].note and "R30" in parts["burnt"].note

    def test_burnt_part_is_dark_grey_drawn_below_the_residual_and_centroid_follows(self):
        s = TimberSection(100, 200, T.C24)
        s.R = 30
        ax = s.draw(origin=(10.0, 20.0))
        burnt, residual = ax.patches[0], ax.patches[1]
        assert max(burnt.get_facecolor()[:3]) < 0.4 and residual.get_facecolor()[0] > 0.8
        # the centroid of the residual section sits above the mid-depth (bottom is burnt)
        assert _marker(ax, "centroid") == approx((10.0, 20.0 + 0.5 * 31))
        assert "charred depth" in ax.get_xlabel()

    def test_no_burnt_part_without_fire(self):
        assert all(p.kind != "burnt" for p in TimberSection(100, 200, T.C24).outline())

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

    def test_column_has_grey_concrete_core_inside_the_tube(self):
        parts = _column().outline()
        kinds = [p.kind for p in parts]
        assert kinds.index("concrete") < kinds.index("steel") < kinds.index("rebar")
        core = next(p for p in parts if p.kind == "concrete").rings[0]
        tube_inner = next(p for p in parts if p.kind == "steel").rings[1]
        assert abs(signed_area(core)) == approx(abs(signed_area(tube_inner)))

    def test_concrete_is_grey_and_distinct_and_overridable(self):
        ax = _column().draw()
        colours = {tuple(round(c, 2) for c in p.get_facecolor()[:3]) for p in ax.patches}
        grey = (0.78, 0.78, 0.78)
        assert grey in colours and len(colours) == 3  # concrete, steel, rebar
        slab = _beam().draw().patches[-1]
        assert tuple(round(c, 2) for c in slab.get_facecolor()[:3]) == grey
        assert all(
            p.get_facecolor()[:3] == (1.0, 1.0, 0.0)
            for p in _column().draw(facecolor="yellow").patches
        )

    def test_rotation_by_90_swaps_extent(self):
        s = RHS(200, 100, 8)
        a, b = s.draw(show_axes=False), s.draw(theta=90, show_axes=False)
        assert (b.dataLim.width, b.dataLim.height) == approx(
            (a.dataLim.height, a.dataLim.width), rel=1e-6
        )


def _marker(ax, gid):
    (line,) = [ln for ln in ax.lines if ln.get_gid() == gid]
    return float(line.get_xdata()[0]), float(line.get_ydata()[0])


def _arrow(ax, label):
    (a,) = [t for t in ax.texts if t.get_gid() == f"axis-{label}"]
    return a.xyann, a.xy  # base, tip


class TestCentroidShearCentreAxes:
    @pytest.mark.parametrize("name", MAKERS)
    def test_markers_and_axes_shown_by_default(self, name):
        ax = MAKERS[name]().draw()
        gids = {t.get_gid() for t in ax.texts} | {ln.get_gid() for ln in ax.lines}
        assert {"centroid", "axis-y", "axis-z", "axis-label-y", "axis-label-z"} <= gids
        has_shear_centre = "shear centre" in gids
        assert has_shear_centre == (name not in ("WQ", "composite beam"))

    @pytest.mark.parametrize(
        "name", ["IPE", "HEA", "RHS", "SHS", "CHS", "timber", "composite column"]
    )
    def test_doubly_symmetric_shear_centre_is_centroid_at_origin(self, name):
        ax = MAKERS[name]().draw(origin=(100.0, 50.0), theta=30)
        assert _marker(ax, "centroid") == approx((100.0, 50.0))
        assert _marker(ax, "shear centre") == approx((100.0, 50.0))

    def test_welded_i_markers_match_section_properties(self):
        s = WISection(500, 8, [200, 250], [12, 15])
        ax = s.draw(origin=(10.0, 1000.0))
        cx, cy = _marker(ax, "centroid")
        assert (cx, cy) == approx((10.0, 1000.0 + s.elastic_neutral_axis() - 0.5 * s.h))
        # polygon centroid of the outline agrees with the analytical property
        assert geometric_centroid(s.outline())[1] == approx(
            s.elastic_neutral_axis() - 0.5 * s.h, abs=1e-6
        )
        sx, sy = _marker(ax, "shear centre")
        assert (sx, sy) == approx((10.0, cy + s.shear_centre()))
        assert sy < cy  # towards the larger (bottom) flange
        assert s.shear_centre() < 0.0

    def test_welded_i_symmetric_shear_centre_is_centroid(self):
        s = WISection(500, 8, [250, 250], [12, 12])
        ax = s.draw()
        assert _marker(ax, "shear centre") == approx(_marker(ax, "centroid"), abs=1e-6)

    def test_wq_centroid_matches_property(self):
        # D14: WQSection.elastic_neutral_axis counted only one of the two webs
        s = WQSection(400, 8, [150, 250], [10, 12])
        cy = s.elastic_neutral_axis() - 0.5 * (s.h + s.tb)
        i_poly = sum(
            w * h**3 / 12 + w * h * (yc - cy) ** 2
            for w, h, yc in (
                (
                    max(x for x, _ in r) - min(x for x, _ in r),
                    max(y for _, y in r) - min(y for _, y in r),
                    0.5 * (max(y for _, y in r) + min(y for _, y in r)),
                )
                for r in (p.rings[0] for p in s.outline())
            )
        )
        assert i_poly == approx(s.Iy)
        ax = s.draw()
        assert _marker(ax, "centroid") == approx(
            (0.0, s.elastic_neutral_axis() - 0.5 * (s.h + s.tb))
        )
        assert geometric_centroid(s.outline())[1] == approx(_marker(ax, "centroid")[1], abs=1e-6)

    def test_composite_beam_centroid_matches_property(self):
        b = _beam()
        ax = b.draw()
        assert _marker(ax, "centroid") == approx((0.0, 0.5 * b.steel.h + b.slab.h - b.centroid()))

    @pytest.mark.parametrize("theta", [0.0, 30.0, 90.0])
    def test_axes_are_orthogonal_arrows_from_centroid_rotated_with_theta(self, theta):
        s = WISection(500, 8, [200, 250], [12, 15])
        ax = s.draw(origin=(5.0, 7.0), theta=theta)
        centroid = _marker(ax, "centroid")
        (by, ty), (bz, tz) = _arrow(ax, "y"), _arrow(ax, "z")
        assert by == approx(centroid) and bz == approx(centroid)
        vy = (ty[0] - by[0], ty[1] - by[1])
        vz = (tz[0] - bz[0], tz[1] - bz[1])
        assert math.hypot(*vy) == approx(math.hypot(*vz)) and math.hypot(*vy) > 0
        th = math.radians(theta)
        unit = math.hypot(*vy)
        assert (vy[0] / unit, vy[1] / unit) == approx((math.cos(th), math.sin(th)), abs=1e-9)
        assert (vz[0] / unit, vz[1] / unit) == approx((-math.sin(th), math.cos(th)), abs=1e-9)

    def test_toggles_are_independent(self):
        s = WISection(500, 8, [200, 250], [12, 15])
        only_axes = s.draw(show_centroid=False, show_shear_center=False)
        assert not only_axes.lines and {t.get_gid() for t in only_axes.texts} >= {
            "axis-y",
            "axis-z",
        }
        only_centroid = s.draw(show_shear_center=False, show_axes=False)
        assert [ln.get_gid() for ln in only_centroid.lines] == ["centroid"]
        only_shear = s.draw(show_centroid=False, show_axes=False)
        assert [ln.get_gid() for ln in only_shear.lines] == ["shear centre"]

    def test_geometric_centroid_of_l_shape_and_hole(self):
        l_shape = [OutlinePart([rectangle(0, 0, 10, 2)]), OutlinePart([rectangle(0, 2, 2, 10)])]
        # areas 20 and 16: centroids (5, 1) and (1, 6)
        assert geometric_centroid(l_shape) == approx(
            ((20 * 5 + 16 * 1) / 36, (20 * 1 + 16 * 6) / 36)
        )
        holed = [OutlinePart([rectangle(0, 0, 10, 10), rectangle(0, 0, 4, 10)])]
        assert geometric_centroid(holed) == approx((7.0, 5.0))


class TestHooksAndLegacy:
    def test_field_overlay_is_reserved(self):
        with pytest.raises(NotImplementedError, match="not implemented"):
            IPE(300).draw(field=lambda x, y: 0.0)

    def test_centroid_marker_can_be_switched_off(self):
        ax = WISection(500, 8, [200, 250], [12, 15]).draw(
            show_centroid=False, show_shear_center=False, show_axes=False
        )
        assert not ax.lines and not ax.texts

    def test_wi_centroid_is_off_mid_depth_for_asymmetric_section(self):
        assert WISection(500, 8, [200, 250], [12, 15]).centroid_point()[1] != approx(0.0, abs=1.0)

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

    def test_welded_box_outline_area_and_markers(self):
        s = WBSection(400, 8, 200, 12)
        outer, hole = s.outline()[0].rings
        assert abs(signed_area(outer)) - abs(signed_area(hole)) == approx(s.A)
        ax = s.draw(origin=(5.0, 5.0))
        assert _marker(ax, "centroid") == approx((5.0, 5.0))
        assert _marker(ax, "shear centre") == approx((5.0, 5.0))

    def test_welded_box_with_unequal_flanges_has_no_shear_centre_marker(self):
        ax = WBSection(500, 10, 300, [10, 20]).draw()
        assert "shear centre" not in {ln.get_gid() for ln in ax.lines}
        assert _marker(ax, "centroid")[1] < 0.0  # heavier bottom flange

    def test_base_mixin_without_outline_is_not_drawable(self):
        with pytest.raises(NotImplementedError):
            SectionDrawing().draw()
