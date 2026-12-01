"""Unit tests for metku.materials (base, steel, steel_data, timber_data)."""

import math

import pytest
from pytest import approx

from metku.materials.base import Material
from metku.materials.steel import Steel, StainlessSteel, SteelMaterial
from metku.materials import steel_data
from metku.materials.timber_data import T, Timber, glt, lvl, solid_timber


class TestMaterialBase:
    def test_shear_modulus_from_poisson(self):
        # G = E / (2 (1 + nu))
        assert Material(210e3, 7850, nu=0.3).shear_modulus == approx(210e3 / 2.6)

    def test_explicit_G_wins(self):
        assert Material(210e3, 7850, nu=0.3, G=81e3).shear_modulus == 81e3

    def test_needs_G_or_nu(self):
        with pytest.raises(ValueError):
            Material(210e3, 7850)


class TestSteelMaterial:
    def test_defaults(self):
        m = SteelMaterial(fy=355, fu=510)
        assert (m.E, m.nu, m.fy_40) == (210e3, 0.3, 355)

    @pytest.mark.parametrize("name,fy,fu", [("S235", 235, 360), ("S275", 275, 430), ("S355", 355, 510)])
    def test_catalogue_matches_steel_data(self, name, fy, fu):
        a, b = getattr(Steel, name), steel_data.Steel(name)
        assert (a.fy, a.fu, a.E) == (b.fy, b.fu, b.E) == (fy, fu, 210e3)


class TestStainlessSteelDataclass:
    """D1: StainlessSteel catalogue used E = 200 (a GPa number) in a MPa-based class."""

    @pytest.mark.parametrize("name", ["EN14301_coldstrip", "EN14301_hotsrip", "EN14301_hotplate", "EN14301_sections"])
    def test_E_in_mpa(self, name):
        assert getattr(StainlessSteel, name).E == 200e3

    def test_matches_steel_data(self):
        assert StainlessSteel.EN14301_sections.E == steel_data.StainlessSteel().E
        assert StainlessSteel.EN14301_sections.fy == steel_data.StainlessSteel().fy


class TestSteelData:
    def test_shear_modulus_and_eps(self):
        s = steel_data.Steel("S355")
        assert s.G == approx(210e3 / 2.6)
        assert s.eps() == approx(math.sqrt(235 / 355))
        assert s.young == s.E

    def test_unknown_grade(self):
        with pytest.raises(KeyError):
            steel_data.Steel("S999")

    def test_all_grades_are_consistent(self):
        for name, d in steel_data.steels.items():
            assert d["fu"] >= d["fy"], name
            assert d["E"] == 210000.0 and d["rho"] == 7850e-9

    def test_s460_grade_available(self):
        # D6: SteelSection(fy=460) looks up "S460"
        s = steel_data.Steel("S460")
        assert (s.fy, s.fu) == (460.0, 540.0)

    def test_fire_reduction_matches_tabulated_values(self):
        # k_y,theta / k_E,theta, widely tabulated EN 1993-1-2 reduction factors (needs human verification)
        s = steel_data.Steel("S355")
        assert s.fy_temp(20) == approx(355)
        assert s.fy_temp(400) == approx(355)
        assert s.fy_temp(500) == approx(0.78 * 355, rel=1e-3)
        assert s.fy_temp(600) == approx(0.47 * 355, rel=1e-3)
        assert s.Etemp(500) == approx(0.60 * 210e3, rel=1e-3)
        assert s.Etemp(600) == approx(0.31 * 210e3, rel=1e-3)

    def test_fire_reduction_is_monotonic(self):
        s = steel_data.Steel("S355")
        vals = [s.fy_temp(t) for t in range(400, 1001, 50)]
        assert all(a >= b for a, b in zip(vals, vals[1:]))

    def test_stainless_eps_includes_modulus_ratio(self):
        # D2: eps = sqrt(235/fy * E/210000) for stainless steel
        s = steel_data.StainlessSteel()
        assert s.eps() == approx(math.sqrt(235 / s.fy * s.E / 210000))


class TestTimberData:
    @pytest.mark.parametrize("grade", list(solid_timber) + list(glt) + list(lvl), ids=lambda g: g.name)
    def test_every_grade_constructs_and_is_consistent(self, grade):
        t = Timber(grade)
        assert t.rhomean >= t.rhok > 0
        assert t.E0mean >= t.E005 > 0
        assert t.Gmean > 0 and t.G005 > 0
        assert t.shear_modulus == t.Gmean
        assert t.young == t.E0mean

    @pytest.mark.parametrize("grade", list(solid_timber), ids=lambda g: g.name)
    def test_strength_class_number_is_bending_strength(self, grade):
        # EN 338 designation: C24 -> fm,k = 24 MPa, D30 -> 30 MPa
        assert Timber(grade).fmk == int(grade.name[1:])

    @pytest.mark.parametrize("grade", list(glt), ids=lambda g: g.name)
    def test_glulam_designation_is_bending_strength(self, grade):
        assert Timber(grade).fmk == int(grade.name[2:4])

    def test_types(self):
        assert Timber(T.C24).type == "solid_timber"
        assert Timber(T.GL28c).type == "glt"
        assert Timber(T.Kerto_S).type == "lvl"

    @pytest.mark.parametrize("grade", [T.D30, T.D50, T.D70])
    def test_d_classes_are_hardwood_by_default(self, grade):
        # D3: charring rates depend on hardness; D-classes are hardwoods
        assert Timber(grade).hardness == "hardwood"

    def test_c_classes_are_softwood(self):
        assert Timber(T.C24).hardness == "softwood"
