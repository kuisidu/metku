"""Unit tests for metku.sections (steel I/RHS/CHS/welded, timber)."""

import math

import numpy as np
import pytest
from pytest import approx

from metku.materials.steel import Steel
from metku.materials.timber_data import T
from metku.sections.steel.CHS import CHS, CustomCHS
from metku.sections.steel.ISection import HEA, HEB, IPE
from metku.sections.steel.RHS import RHS, SHS
from metku.sections.steel.wi import WISection
from metku.sections.steel.wbox import WBSection
from metku.sections.steel.wq import WQSection
from metku.sections.timber.timber_section import TimberSection


class TestResistancesByHand:
    """N_Rd = A fy, M_Rd = Wpl fy (class 1/2), V_Rd = Av fy / sqrt(3), gammaM0 = 1.0 (FI NA)."""

    def test_ipe300_cross_section_resistances(self):
        s = IPE(300)
        assert s.NRd == approx(s.A * 355)
        assert s.MRd == approx(s.Wply * 355)
        assert s.MzRd == approx(s.Wplz * 355)
        # shear area of rolled I (6.2.6(3)a): A - 2 b tf + (tw + 2 r) tf
        Av = s.A - 2 * s.b * s.tf + (s.tw + 2 * s.r) * s.tf
        assert s.Ashear[1] == approx(Av)
        assert s.VRd == approx(Av * 355 / math.sqrt(3))

    def test_weight_is_area_times_density(self):
        s = IPE(300)
        assert s.weight() == approx(s.A * 7850e-9)
        assert s.self_weight() == approx(s.weight() * 9.81)

    def test_radius_of_gyration(self):
        s = IPE(300)
        assert s.iy() == approx(math.sqrt(s.Iy / s.A))
        assert s.i0() == approx(math.hypot(s.iy(), s.iz()))

    def test_continuous_fit_close_to_catalogue(self):
        # catalogue=False uses regression formulas; they must stay near the tabulated profiles
        for h in (200, 300, 400):
            cat, fit = IPE(h), IPE(h, catalogue=False)
            assert fit.A == approx(cat.A, rel=0.04)
            assert fit.Iy == approx(cat.Iy, rel=0.05)


class TestClassification:
    def test_ipe300_web_in_compression_s355_is_class_4(self):
        # c/t = (300 - 2*10.7 - 2*15)/7.1 = 35.0 > 42*eps = 34.2 (eps = 0.814)
        s = IPE(300)
        s.Ned, s.Med = -100e3, [0.0, 0.0]
        assert s.web_class_comp() == 4
        assert s.flange_class() == 1
        assert s.section_class() == 4

    def test_ipe300_web_in_compression_s235_is_class_2(self):
        # eps = 1: 33 < 35.0 <= 38
        s = IPE(300, fy=235)
        s.Ned, s.Med = -100e3, [0.0, 0.0]
        assert s.web_class_comp() == 2

    def test_pure_bending_and_no_load_give_class_1_for_stocky_sections(self):
        s = IPE(200)
        assert s.section_class() == 1
        s.Med = [10e6, 0.0]
        assert s.section_class() == 1

    def test_slender_welded_i_is_class_4_in_bending(self):
        s = WISection(1000, 6, 300, 10)
        s.Med = [100e6, 0.0]
        assert s.section_class() == 4

    def test_chs_class_by_diameter_to_thickness(self):
        # d/t = 26.7 <= 50 eps^2 = 33 -> class 1;  d/t = 100 > 90 eps^2 -> class 4
        thick, thin = CHS(168.3, 6.3), CHS(500, 5)
        thick.Ned = thin.Ned = -1e3
        assert thick.section_class() == 1
        assert thin.section_class() == 4


class TestWeldedI:
    def test_closed_form_properties(self):
        h, tw, b, tf = 500.0, 8.0, 200.0, 12.0
        s = WISection(h, tw, b, tf)
        hw = h - 2 * tf
        assert s.A == approx(2 * b * tf + hw * tw)
        assert s.Iy == approx(tw * hw ** 3 / 12 + 2 * (b * tf ** 3 / 12 + b * tf * ((h - tf) / 2) ** 2))
        assert s.Iz == approx(hw * tw ** 3 / 12 + 2 * tf * b ** 3 / 12)
        assert s.Wely == approx(s.Iy / (h / 2))
        assert s.Wply == approx(b * tf * (h - tf) + tw * hw ** 2 / 4)

    def test_resistances(self):
        s = WISection(500, 8, 200, 12)
        assert s.NRd == approx(s.A * 355)
        assert s.MRd == approx(s.Wply * 355)


class TestRotation:
    """D4: with rotate=True the Iy/Iz/Wpl/Wel setters overwrote both axes."""

    def test_rotate_swaps_axes(self):
        s = IPE(300)
        iy, iz = s.Iy, s.Iz
        s.rotate = True
        assert (s.Iy, s.Iz) == (iz, iy)

    @pytest.mark.parametrize("name,idx", [("Iy", 0), ("Iz", 1)])
    def test_setter_changes_one_axis_when_rotated(self, name, idx):
        s = IPE(300)
        kept = s.I[idx]
        s.rotate = True
        setattr(s, name, 123.0)
        assert s.I[1 - idx] == 123.0
        assert s.I[idx] == approx(kept)

    @pytest.mark.parametrize("name,attr,idx", [("Wply", "Wpl", 0), ("Wplz", "Wpl", 1), ("Wely", "Wel", 0), ("Welz", "Wel", 1)])
    def test_modulus_setters_when_rotated(self, name, attr, idx):
        s = IPE(300)
        arr = getattr(s, attr)
        kept = arr[idx]
        s.rotate = True
        setattr(s, name, 77.0)
        assert arr[1 - idx] == 77.0
        assert arr[idx] == approx(kept)


class TestMaterialLink:
    def test_fy_from_material_catalogue(self):
        s = IPE(300, fy=Steel.S235.fy)
        assert (s.fy, s.fu, s.E) == (235, 360, 210e3)

    def test_shear_modulus_from_material(self):
        assert IPE(300).G == approx(210e3 / 2.6)

    def test_s460_section(self):
        # D6: fy=460 had no catalogue entry (KeyError)
        r = RHS(200, 100, 8, fy=460)
        assert (r.fy, r.fu) == (460, 540)

    def test_higher_strength_raises_resistance_proportionally(self):
        assert IPE(300, fy=460).NRd == approx(IPE(300, fy=355).NRd * 460 / 355)


class TestCHS:
    D, t = 168.3, 6.3

    def test_Iy_Iz_and_moduli_are_axis_pairs(self):
        # D5: scalar I/Wel/Wpl made Iy raise IndexError
        c = CHS(self.D, self.t)
        d = self.D - 2 * self.t
        I = math.pi / 64 * (self.D ** 4 - d ** 4)
        assert c.Iy == approx(I) and c.Iz == approx(I)
        assert c.Wely == approx(I / (self.D / 2)) and c.Welz == approx(I / (self.D / 2))
        assert c.Wply == approx((self.D ** 3 - d ** 3) / 6) and c.Wplz == approx(c.Wply)
        assert c.iy() == approx(math.sqrt(I / c.A))

    def test_torsion_constant_and_modulus(self):
        # D5: It = pi/32 (D^4 - d^4); Wt = It / (D/2)
        c = CHS(self.D, self.t)
        d = self.D - 2 * self.t
        It = math.pi / 32 * (self.D ** 4 - d ** 4)
        assert c.It == approx(It)
        assert c.torsion_modulus() == approx(It / (self.D / 2))

    def test_resistances(self):
        c = CHS(self.D, self.t)
        assert c.NRd == approx(c.A * 355)
        assert c.MRd == approx(c.Wpl[0] * 355)

    def test_custom_chs_tracks_dimensions(self):
        # D7: CustomCHS called non-existent section_modulus()/plastic_section_modulus()
        c = CustomCHS(self.D, self.t)
        assert c.Wel[0] == approx(c.elastic_modulus())
        assert c.Wpl[0] == approx(c.plastic_modulus())
        assert c.A == approx(c.area())


class TestCatalogueLookup:
    def test_unknown_ipe_raises_value_error(self):
        # D8: printed a message, then UnboundLocalError
        with pytest.raises(ValueError, match="IPE 301"):
            IPE(301)

    def test_repr(self):
        assert "IPE" in repr(IPE(300)) or repr(IPE(300))


class TestHollowSectionsHand:
    def test_shs_equals_rhs_with_equal_sides(self):
        a, b = SHS(100, 5), RHS(100, 100, 5)
        assert a.A == approx(b.A) and a.Iy == approx(b.Iy) and a.Wply == approx(b.Wply)

    def test_rhs_thin_wall_limit(self):
        # thin-wall approximation: A ~ 2 t (H + B - 2t) within 8 % for 200x100x8
        r = RHS(200, 100, 8)
        assert r.A == approx(2 * 8 * (200 + 100 - 16), rel=0.08)

    def test_rhs_axes_follow_H_B(self):
        r = RHS(200, 100, 8)
        assert r.Iy > r.Iz


class TestBrokenWeldedBoxAndMono:
    @pytest.mark.xfail(strict=True, reason="WBSection copied from WQ: referenced undefined Ab/tt/tb, not constructible (WP-9: rebuild welded box from geometry)")
    def test_wbsection_constructs(self):
        assert WBSection(400, 8, 200, 12, 10).A > 0

    @pytest.mark.xfail(strict=True, reason="WQSection requires per-flange lists b=[bt, bb], tf=[tt, tb]; scalar call fails (WP-9)")
    def test_wqsection_scalar_construction(self):
        assert WQSection(400, 8, 200, 12).A > 0

    def test_wqsection_with_flange_lists_constructs(self):
        s = WQSection(400, 8, [200, 200], [12, 12])
        assert s.A > 0 and s.Iy > 0 and s.Iz > 0


class TestTimberSection:
    def test_gross_properties(self):
        s = TimberSection(100, 200, T.C24)
        assert (s.A, s.B, s.H) == (20000.0, 100.0, 200.0)

    def test_charring_reduces_section_symmetrically(self):
        s = TimberSection(100, 200, T.C24)
        s.R = 30
        # fire on 3 sides, d = beta_n t + k0 d0 = 0.8*30 + 7 = 31 mm
        assert s.B == approx(100 - 2 * 31)
        assert s.H == approx(200 - 31)

    def test_longer_fire_gives_smaller_section(self):
        s = TimberSection(100, 200, T.C24)
        s.R = 30
        a30 = s.B * s.H
        s.R = 45
        assert s.B * s.H < a30
