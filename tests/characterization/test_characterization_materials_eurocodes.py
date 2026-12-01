"""Characterization tests: pin CURRENT behaviour (not independently verified)."""

import pytest
from pytest import approx

import metku.eurocodes.gen1.en1993.en1993_1_1 as ec3
import metku.eurocodes.gen1.en1991.en1991_1_4 as wind
import metku.eurocodes.gen1.en1995.en1995_1_1 as ec5
import metku.eurocodes.gen1.en1992.en1992_1_1 as ec2
from metku.eurocodes.gen1.en1993.en1993_1_8.en1993_1_8 import Bolt
from metku.materials.steel import Steel, SteelMaterial, StainlessSteel
from metku.materials.timber_data import T, Timber, solid_timber


class TestSteelMaterial:
    def test_defaults(self):
        m = SteelMaterial(fy=235, fu=360)
        assert (m.fy, m.fu, m.fy_40, m.nu, m.E, m.rho) == (235, 360, 235, 0.3, 210e3, 7850)

    def test_fy40_explicit(self):
        assert SteelMaterial(fy=355, fu=510, fy_40=335).fy_40 == 335

    @pytest.mark.parametrize(
        "grade,fy,fu",
        [("S235", 235, 360), ("S275", 275, 430), ("S355", 355, 510), ("S420", 420, 520)],
    )
    def test_catalogue(self, grade, fy, fu):
        m = getattr(Steel, grade)
        assert (m.fy, m.fu) == (fy, fu)

    def test_stainless(self):
        m = StainlessSteel.EN14301_coldstrip
        assert (m.fy, m.fu, m.E) == (
            230,
            540,
            200e3,
        )  # D1: was 200 (unit slip), see docs/refactoring/13


class TestTimberMaterial:
    def test_c24(self):
        t = Timber(T.C24)
        assert t.type == "solid_timber"
        assert (t.fmk, t.ft0k, t.fc0k, t.fvk, t.E0mean, t.rhok) == (24, 14, 21, 4.0, 11000, 350)

    def test_gl28c(self):
        t = Timber(T.GL28c)
        assert t.type == "glt"
        assert (t.fmk, t.E0mean, t.rhok) == (28, 12600, 380)

    def test_table_entry(self):
        assert solid_timber[T.C30]["fmk"] == 30


class TestEC3Functions:
    def test_epsilon(self):
        assert ec3.epsilon(355) == approx(0.81362, rel=1e-4)

    def test_sway_imperfection(self):
        assert ec3.sway_imperfection(6, 2) == approx(0.0035355, rel=1e-4)

    def test_class_limits(self):
        assert ec3.internal_part_in_bending(100, 0.81) == 3
        assert ec3.internal_part_in_compression(30, 0.81) == 2
        assert ec3.outstand_part_in_compression(5, 0.81) == 1
        assert ec3.CHS_class(20, 0.81) == 1

    def test_resistances(self):
        assert ec3.tension_resistance(1000, 355) == approx(355e3)
        assert ec3.net_section_resistance(800, 510) == approx(293760)
        assert ec3.compression_resistance(1000, 355) == approx(355e3)
        assert ec3.bending_resistance(1e5, 355) == approx(35.5e6)
        assert ec3.shear_resistance(1000, 355) == approx(204959.3, rel=1e-6)

    def test_buckling(self):
        assert ec3.slenderness(5000, 355, 2e6) == approx(0.94207, rel=1e-4)
        assert ec3.buckling_reduction_factor(1.0) == approx(0.53994, rel=1e-4)
        assert ec3.buckling_reduction_factor(1.0, 0.21) == approx(0.66560, rel=1e-4)
        assert ec3.buckling_strength(5000, 355, 0.6) == approx(1.065e6)

    def test_interaction_factors(self):
        assert ec3.kyy(0.3, 0.8) == approx(1.18)
        assert ec3.kzz(0.3, 0.8, 1.0) == approx(1.18)
        assert ec3.kyz(1.0) == approx(0.6)
        assert ec3.kzy(ky=1.0) == approx(0.6)
        assert ec3.beam_column_utility(0.3, 0.2, 0.5) == approx(0.4)

    def test_equivalent_moment_factor(self):
        assert ec3.equivalent_moment_factor([0, 100]) == approx(0.6)
        assert ec3.equivalent_moment_factor([-50, 100]) == approx(0.4)
        assert ec3.equivalent_moment_factor([0, 0], 40, "uniform") == approx(0.95)


class TestEC1Wind:
    def test_basic(self):
        assert wind.basic_wind_velocity() == 21.0
        assert wind.terrain_roughness(10) == approx(1.00668, rel=1e-4)
        assert wind.mean_wind_velocity(21, 10) == approx(21.1403, rel=1e-4)
        assert wind.basic_velocity_pressure(21) == approx(275.625)
        assert wind.turbulence_intensity(10) == approx(0.188739, rel=1e-4)

    def test_peak_pressure(self):
        assert wind.peak_velocity_pressure(10, 2, 21) == approx(648.35, rel=1e-4)
        assert wind.peak_velocity_pressure(10, 3, 21) == approx(471.09, rel=1e-4)
        assert wind.peak_velocity_pressure(10, 0, 21) == approx(1094.69, rel=1e-4)

    def test_surface_pressures(self):
        assert wind.wind_pressure_ext(500, 0.8) == approx(400)
        assert wind.wind_pressure_int(500, 0.2) == approx(100)

    def test_wall_zones(self):
        z = wind.rect_building_wall_pressure(40, 20, 10, 648.0, "long")
        assert {k: v["cpe"] for k, v in z.items()} == approx(
            {"A": -1.2, "B": -0.8, "C": -0.5, "D": 0.7333333, "E": -0.3666667}, abs=1e-6
        )
        assert z["D"]["we"] == approx(475.2)

    def test_interpolate(self):
        assert wind.interpolate([0, 1], [0, 10], 0.25) == approx(2.5)


class TestEC5:
    def test_kmod(self):
        assert ec5.kmod("solid_timber", 1, "perm") == 0.6
        assert ec5.kmod("glt", 3, "inst") == 0.9

    def test_kdef(self):
        assert ec5.kdef("solid_timber", 2) == 0.8
        assert ec5.kdef("lvl", 3) == 2.0

    def test_design_value(self):
        assert ec5.k_to_d(24, 0.8, 1.3) == approx(14.7692, rel=1e-4)

    def test_gamma_m(self):
        assert ec5.get_gammaM("solid_timber") == approx(1.3)
        assert ec5.get_gammaM("glt") == approx(1.25)


class TestEC2:
    def test_fcd(self):
        assert ec2.fcd(30) == approx(17.0)

    def test_rebar(self):
        r = ec2.Rebar(16)
        assert r.A == approx(201.06, rel=1e-4)
        assert r.fy == 500


class TestBolt:
    def test_m20_88(self):
        b = Bolt(20, 8.8)
        assert b.shear_resistance() == approx(94080, rel=1e-4)
        assert b.tension_resistance() == approx(141120, rel=1e-4)

    def test_bearing_runs(self):
        assert Bolt(20, 8.8).bearing_resistance(510, 10, [40, 50], [70, 60]) == approx(
            104754, rel=1e-4
        )
