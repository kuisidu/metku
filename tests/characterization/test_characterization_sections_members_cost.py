"""Characterization tests for cost, sections, SteelMember, TimberMember and RHS joints (current behaviour)."""

from metku.eurocodes.common import EurocodeGen
import pytest
from pytest import approx

from metku.cost.workshop import (
    BlastingCost,
    CuttingCost,
    PaintingCost,
    AssemblingCostWeld,
    annual_cost,
)
from metku.eurocodes.gen1.en1993.en1993_1_8.rhs_joints import RHSKGapJoint, eccentricity
from metku.materials.timber_data import T, Timber
from metku.sections.steel.CHS import CHS
from metku.sections.steel.ISection import IPE, HEA, HEB
from metku.sections.steel.RHS import RHS, SHS
from metku.sections.timber.timber_section import TimberSection
from metku.structures.steel.steel_member import SteelMember
from metku.structures.timber.timber_member import TimberMember


class TestCost:
    def test_annual_cost(self):
        assert annual_cost(100000, 0.05, 10) == approx(12950.4575, rel=1e-6)

    def test_blasting(self):
        c = BlastingCost()
        assert c.ProductiveTime(5000) == approx(1.66667, rel=1e-4)
        assert c.cost(5000) == approx(2.13947, rel=1e-4)

    def test_cutting(self):
        c = CuttingCost()
        assert c.ProductiveTime(10, 1000) == approx(0.239279, rel=1e-4)
        assert c.cost(10, 1000) == approx(5.09439, rel=1e-4)

    def test_painting(self):
        assert PaintingCost().cost(2.0) == approx(4.05593e-6, rel=1e-4)

    def test_welding(self):
        assert AssemblingCostWeld().cost(4, 1000) == approx(6.7741, rel=1e-4)


class TestSections:
    def test_ipe300(self):
        s = IPE(300)
        assert (s.h, s.b, s.tf, s.tw, s.r) == (300.0, 150.0, 10.7, 7.1, 15.0)
        assert s.A == approx(5381.2, rel=1e-4)
        assert s.Iy == approx(83.561e6, rel=1e-4)
        assert s.Wply == approx(628356, rel=1e-4)
        assert (s.flange_class(), s.web_class_bend(), s.web_class_comp()) == (1, 1, 4)
        assert s.NRd == approx(1.9103e6, rel=1e-4)
        assert s.MRd == approx(223.07e6, rel=1e-4)
        assert s.VRd == approx(526371, rel=1e-4)

    def test_hea_heb_dims(self):
        assert HEA(200).A == approx(5383.1, rel=1e-4)
        assert HEB(300).Iz == approx(85.628e6, rel=1e-4)

    def test_rhs(self):
        s = RHS(200, 100, 8)
        assert s.A == approx(4324.25, rel=1e-4)
        assert s.Iy == approx(20.908e6, rel=1e-4)
        assert s.Wply == approx(267262, rel=1e-4)
        assert s.NRd == approx(1.5351e6, rel=1e-4)

    def test_shs(self):
        s = SHS(100, 5)
        assert s.A == approx(1835.62, rel=1e-4)
        assert s.Iy == s.Iz

    def test_chs_methods(self):
        c = CHS(168.3, 6.3)
        assert c.area() == approx(3206.31, rel=1e-4)
        assert c.second_moment() == approx(10.5342e6, rel=1e-4)
        assert c.plastic_modulus() == approx(165420, rel=1e-4)
        assert c.NRd == approx(1.1382e6, rel=1e-4)

    def test_chs_Iy_property_works(self):
        # D5 fixed: CHS carries per-axis I/W arrays like the other sections
        c = CHS(168.3, 6.3)
        assert c.Iy == approx(c.second_moment()) and c.Iz == approx(c.Iy)


class TestSteelMember:
    @pytest.fixture
    def col(self):
        return SteelMember(
            IPE(300), 5000, Lcr=[1.0, 1.0], mtype="column", code_edition=EurocodeGen.GEN1
        )

    def test_weight(self, col):
        assert col.fy() == 355.0
        assert col.weight_per_length() == approx(0.0422424, rel=1e-4)
        assert col.weight() == approx(211.212, rel=1e-4)

    def test_buckling(self, col):
        assert col.ncrit() == approx([6.9276e6, 0.50056e6], rel=1e-4)
        assert col.slenderness() == approx([0.52512, 1.95356], rel=1e-4)
        assert col.buckling_strength() == approx([1.75041e6, 0.417178e6], rel=1e-4)
        assert col.NbRd == approx([1.75041e6, 0.417178e6], rel=1e-4)
        assert col.Cmy() == approx(0.9)

    def test_mcrit(self, col):
        assert col.mcrit() == approx(129.175e6, rel=1e-4)


class TestTimber:
    def test_section(self):
        s = TimberSection(100, 200, T.C24)
        assert s.A == 20000
        assert s.I == approx([66.667e6, 16.667e6], rel=1e-4)
        assert s.Wel == approx([666667, 333333], rel=1e-4)

    def test_member_design_strengths(self):
        m = TimberMember(
            TimberSection(100, 200, T.C24),
            Timber(T.C24),
            3000,
            "mt",
            1,
            code_edition=EurocodeGen.GEN1,
        )
        assert m.kmod == 0.8
        assert m.fc0d == approx(12.9231, rel=1e-4)
        assert m.fvd == approx(2.46154, rel=1e-4)  # 0.8*4.0/1.3, C24 fv,k = 4.0
        assert m.ft90d == approx(0.307692, rel=1e-4)
        assert m.get_kdef() == 0.6
        assert m.A == 20000
        assert m.E0mean == 11000

    def test_member_glulam(self):
        m = TimberMember(
            TimberSection(115, 315, T.GL28c),
            Timber(T.GL28c),
            6000,
            "perm",
            2,
            code_edition=EurocodeGen.GEN1,
        )
        assert m.kmod == 0.6
        assert m.fc0d == approx(11.52, rel=1e-4)
        assert m.fvd == approx(1.296, rel=1e-4)

    def test_fmd_needs_frame_parent(self):
        # pins existing coupling: bending strength needs a parent/frame providing MEdY
        m = TimberMember(
            TimberSection(100, 200, T.C24),
            Timber(T.C24),
            3000,
            "mt",
            1,
            code_edition=EurocodeGen.GEN1,
        )
        with pytest.raises(AttributeError):
            m.fmd


class TestRHSJoint:
    @pytest.fixture
    def joint(self):
        chm = SteelMember(RHS(150, 150, 8), 3000, code_edition=EurocodeGen.GEN1)
        chm.add_section(ned=-100e3)
        b1, b2 = RHS(100, 100, 5), RHS(100, 100, 5)
        b1.Ned, b2.Ned = -100e3, 100e3
        return RHSKGapJoint(chm, [b1, b2], [45, 45], gap=20)

    def test_geometry(self, joint):
        assert joint.gamma() == approx(9.375)
        assert joint.beta() == approx(2 / 3)
        assert joint.fy0 == 355.0
        assert joint.eccentricity() == approx(5.7107, rel=1e-4)

    def test_resistances(self, joint):
        assert joint.chord_face_failure() == approx([583724.2, 583724.2], rel=1e-5)
        assert joint.brace_failure() == approx([648466.7, 648466.7], rel=1e-5)
        assert joint.punching_shear() == approx([1011427.0, 1011427.0], rel=1e-5)
        assert joint.chord_shear()[0] == approx([809508.4, 809508.4], rel=1e-5)

    def test_eccentricity_function(self):
        assert eccentricity(150, 100, 100, 5, 5, 20) == approx(-23.9341, rel=1e-4)
