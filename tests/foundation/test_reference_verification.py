"""Independent reference-verification tests against published values / closed-form definitions.

Sources (individual numeric values only):
  * ArcelorMittal Sections, "Sections and Merchant Bars" catalogue (IPE/HE tables)
    https://sections.arcelormittal.com/ -> section tables (A, Iy, Wel,y, Wpl,y, Iz, It, Iw, mass)
  * EN 1993-1-1:2005 cl. 5.5, 6.2, 6.3.1 (Tables 5.2, 6.1, 6.2); EN 1993-1-8:2005 Tables 3.4, 7.11
  * EN 1991-1-4:2005 cl. 4.2-4.5, Tables 7.1, 7.2 (worked/verified also in https://eurocodeapplied.com/design/en1991)
  * EN 1995-1-1:2004 Tables 2.3, 3.1, 3.2; EN 338; EN 1992-1-1 eq. 3.15
Where current code differs from the published value the test is xfail(strict=False) with the reason.
"""
import math

import numpy as np
from metku.eurocodes.common import EurocodeGen
import pytest
from pytest import approx

import metku.eurocodes.gen1.en1993.en1993_1_1 as ec3
import metku.eurocodes.gen1.en1991.en1991_1_4 as wind
import metku.eurocodes.gen1.en1995.en1995_1_1 as ec5
import metku.eurocodes.gen1.en1992.en1992_1_1 as ec2
from metku.eurocodes.gen1.en1993.en1993_1_8.en1993_1_8 import Bolt
from metku.eurocodes.gen1.en1993.en1993_1_8.rhs_joints import RHSKGapJoint
from metku.materials.timber_data import T, Timber
from metku.materials.steel import Steel
from metku.sections.steel.CHS import CHS
from metku.sections.steel.ISection import IPE, HEA, HEB
from metku.sections.steel.RHS import RHS, SHS
from metku.structures.steel.steel_member import SteelMember

CM2, CM4, CM6 = 1e2, 1e4, 1e6


# ---------------------------------------------------------------- sections
class TestPublishedSectionTables:
    """ArcelorMittal catalogue values (cm units converted to mm)."""

    @pytest.mark.parametrize("make,A,Iy,Wely,Wply,Iz,mass", [
        (lambda: IPE(300), 53.81, 8356, 557.1, 628.4, 603.8, 42.2),
        (lambda: IPE(200), 28.48, 1943, 194.3, 220.6, 142.4, 22.4),
        (lambda: HEA(200), 53.83, 3692, 388.6, 429.5, 1336, 42.3),
        (lambda: HEB(300), 149.1, 25170, 1678, 1869, 8563, 117.0),
    ], ids=["IPE300", "IPE200", "HEA200", "HEB300"])
    def test_basic_properties(self, make, A, Iy, Wely, Wply, Iz, mass):
        s = make()
        assert s.A == approx(A * CM2, rel=0.01)
        assert s.Iy == approx(Iy * CM4, rel=0.01)
        assert s.Wely == approx(Wely * 1e3, rel=0.01)
        assert s.Wply == approx(Wply * 1e3, rel=0.01)
        assert s.Iz == approx(Iz * CM4, rel=0.01)
        assert s.weight() * 1e3 == approx(mass, rel=0.01)  # kg/mm -> kg/m

    @pytest.mark.parametrize("make,It,Iw", [
        (lambda: IPE(300), 20.12, 125.9e3),
        (lambda: IPE(200), 6.98, 12.99e3),
        (lambda: HEA(200), 21.0, 108.0e3),
        (lambda: HEB(300), 185.0, 1688e3),
    ], ids=["IPE300", "IPE200", "HEA200", "HEB300"])
    def test_torsion_and_warping(self, make, It, Iw):
        s = make()
        assert s.It == approx(It * CM4, rel=0.04)  # It depends on fillet modelling
        assert s.Iw == approx(Iw * CM6, rel=0.01)


def _hollow_mask(B, H, t, ro, ri, step=0.1):
    """Numerical point-in-section grid for a rectangular hollow section (independent of metku)."""
    x = np.arange(-B / 2 + step / 2, B / 2, step)
    y = np.arange(-H / 2 + step / 2, H / 2, step)
    X, Y = np.meshgrid(x, y)

    def rounded(Bo, Ho, r):
        qx = np.abs(X) - (Bo / 2 - r)
        qy = np.abs(Y) - (Ho / 2 - r)
        inside = (np.abs(X) <= Bo / 2) & (np.abs(Y) <= Ho / 2)
        corner = (qx > 0) & (qy > 0)
        return inside & (~corner | (qx ** 2 + qy ** 2 <= r ** 2))

    return rounded(B, H, ro) & ~rounded(B - 2 * t, H - 2 * t, ri), X, Y, step


class TestHollowSectionsClosedForm:
    """EN 10219-2 corner radii (ro = 2t for t<=6, 2.5t for 6<t<=10; ri = ro - t), numerically integrated."""

    @pytest.mark.parametrize("make,B,H,t,ro", [
        (lambda: RHS(200, 100, 8), 100, 200, 8, 20.0),
        (lambda: SHS(100, 5), 100, 100, 5, 10.0),
    ], ids=["RHS200x100x8", "SHS100x5"])
    def test_area_inertia_modulus(self, make, B, H, t, ro):
        s = make()
        m, X, Y, d = _hollow_mask(B, H, t, ro, ro - t)
        A = m.sum() * d * d
        Iy = (Y[m] ** 2).sum() * d * d
        upper = m & (Y > 0)
        Wpl = 2 * (Y[upper]).sum() * d * d
        assert s.A == approx(A, rel=0.003)
        assert s.Iy == approx(Iy, rel=0.005)
        assert s.Wely == approx(Iy / (H / 2), rel=0.005)
        assert s.Wply == approx(Wpl, rel=0.005)

    def test_chs_closed_form(self):
        D, t = 168.3, 6.3
        d = D - 2 * t
        c = CHS(D, t)
        assert c.area() == approx(math.pi / 4 * (D ** 2 - d ** 2), rel=1e-6)
        assert c.second_moment() == approx(math.pi / 64 * (D ** 4 - d ** 4), rel=1e-6)
        assert c.elastic_modulus() == approx(math.pi / 32 * (D ** 4 - d ** 4) / D, rel=1e-6)
        assert c.plastic_modulus() == approx((D ** 3 - d ** 3) / 6, rel=1e-6)

    @pytest.mark.xfail(strict=False, reason="CHS.torsion_modulus returns the torsion constant It (=2 I), not Wt = It/(D/2)")
    def test_chs_torsion_modulus(self):
        D, t = 168.3, 6.3
        d = D - 2 * t
        assert CHS(D, t).torsion_modulus() == approx(math.pi / 16 * (D ** 4 - d ** 4) / D, rel=1e-6)

    @pytest.mark.xfail(strict=False, reason="SteelSection.Iy raises IndexError for CHS (existing defect)")
    def test_chs_Iy_property(self):
        D, t = 168.3, 6.3
        assert CHS(D, t).Iy == approx(math.pi / 64 * (D ** 4 - (D - 2 * t) ** 4), rel=1e-6)


class TestSteelMemberReference:
    def test_euler_critical_force(self):
        # N_cr = pi^2 E I / L^2  (textbook), IPE300 pinned, L=5 m
        s = IPE(300)
        m = SteelMember(s, 5000, Lcr=[1.0, 1.0], mtype="column", code_edition=EurocodeGen.GEN1)
        assert m.ncrit()[0] == approx(math.pi ** 2 * 210e3 * s.Iy / 5000 ** 2, rel=1e-3)
        assert m.ncrit()[1] == approx(math.pi ** 2 * 210e3 * s.Iz / 5000 ** 2, rel=1e-3)

    def test_slenderness_definition(self):
        s = IPE(300)
        m = SteelMember(s, 5000, mtype="column", code_edition=EurocodeGen.GEN1)
        assert m.slenderness()[0] == approx(math.sqrt(s.A * 355 / m.ncrit()[0]), rel=1e-4)

    def test_buckling_resistance_chain(self):
        # EN 1993-1-1 6.3.1.1: NbRd = chi A fy / gammaM1 with chi from curve (IPE300 y-axis: curve a, h/b=2 >1.2, tf<=40)
        s = IPE(300)
        m = SteelMember(s, 5000, mtype="column", code_edition=EurocodeGen.GEN1)
        lam = m.slenderness()
        chi = [ec3.buckling_reduction_factor(lam[0], 0.21), ec3.buckling_reduction_factor(lam[1], 0.34)]
        assert m.NbRd[0] == approx(chi[0] * s.A * 355, rel=1e-3)
        assert m.NbRd[1] == approx(chi[1] * s.A * 355, rel=1e-3)


# ---------------------------------------------------------------- Eurocode 3
class TestEC3Published:
    @pytest.mark.parametrize("fy,eps", [(235, 1.0), (275, 0.92), (355, 0.81), (460, 0.71)])
    def test_epsilon_table_5_2(self, fy, eps):
        assert ec3.epsilon(fy) == approx(eps, abs=0.006)

    @pytest.mark.parametrize("curve,chi", [("a", 0.6656), ("b", 0.5970), ("c", 0.5399), ("d", 0.4671)])
    def test_chi_lambda_1(self, curve, chi):
        # EN 1993-1-1 Table 6.1/6.2 and Fig. 6.4, lambda_bar = 1.0
        assert ec3.buckling_reduction_factor(1.0, ec3.buckling_curve[curve]) == approx(chi, abs=1e-3)

    def test_chi_limits(self):
        assert ec3.buckling_reduction_factor(0.1, 0.34) == approx(1.0)
        assert ec3.buckling_reduction_factor(2.0, 0.34) == approx(0.2095, abs=1e-3)

    def test_lambda1(self):
        # lambda_1 = pi sqrt(E/fy) = 93.9 eps ; slenderness(A,fy,Ncr) with Ncr = pi^2 E A / L^2 -> L/i / lambda_1
        A, L, i = 1000.0, 7640.0, 100.0
        Ncr = math.pi ** 2 * 210e3 * A / (L / i) ** 2
        lam1 = math.pi * math.sqrt(210e3 / 355)
        assert lam1 == approx(93.9 * 0.8136, rel=2e-3)
        assert ec3.slenderness(A, 355, Ncr) == approx((L / i) / lam1, rel=1e-6)

    @pytest.mark.parametrize("r,cls", [(58, 1), (65, 2), (100, 3), (130, 4)])
    def test_internal_bending_limits(self, r, cls):
        # Table 5.2: 72e / 83e / 124e (e=0.81 -> 58.3 / 67.2 / 100.4)
        assert ec3.internal_part_in_bending(r, 0.81) == cls

    @pytest.mark.parametrize("r,cls", [(26, 1), (30, 2), (34, 3), (36, 4)])
    def test_internal_compression_limits(self, r, cls):
        # Table 5.2: 33e / 38e / 42e (e=0.81 -> 26.7 / 30.8 / 34.0)
        assert ec3.internal_part_in_compression(r, 0.81) == cls

    @pytest.mark.parametrize("r,cls", [(7, 1), (8, 2), (11, 3), (12, 4)])
    def test_outstand_limits(self, r, cls):
        # Table 5.2: 9e / 10e / 14e (e=0.81 -> 7.3 / 8.1 / 11.3)
        assert ec3.outstand_part_in_compression(r, 0.81) == cls

    def test_resistance_formulas(self):
        # EN 1993-1-1 6.6, 6.10-6.18 with gammaM0=1.0
        assert ec3.compression_resistance(5381, 355) == approx(5381 * 355)
        assert ec3.bending_resistance(628356, 355) == approx(628356 * 355)
        assert ec3.shear_resistance(2560, 355) == approx(2560 * 355 / math.sqrt(3), rel=1e-9)
        assert ec3.net_section_resistance(1000, 510) == approx(0.9 * 1000 * 510 / 1.25, rel=1e-9)

    def test_equivalent_moment_table_b3(self):
        # Table B.3: Cm = 0.6 + 0.4 psi (>=0.4) for linear moment diagrams
        assert ec3.equivalent_moment_factor([100, 100]) == approx(1.0)
        assert ec3.equivalent_moment_factor([0, 100]) == approx(0.6)
        assert ec3.equivalent_moment_factor([-100, 100]) == approx(0.4)

    def test_kyy_table_b1(self):
        # Table B.1 (class 1/2): kyy = Cmy (1 + (lam - 0.2) n_y), n = NEd/(chi NRk/gammaM1)
        assert ec3.kyy(0.4, 0.7, Cmy=0.9) == approx(0.9 * (1 + 0.5 * 0.4))


class TestSteelMaterialReference:
    @pytest.mark.parametrize("grade,fy,fu", [("S235", 235, 360), ("S275", 275, 430), ("S355", 355, 510)])
    def test_en10025_2_t_le_40(self, grade, fy, fu):
        # EN 10025-2 Table 7 / EN 1993-1-1 Table 3.1
        m = getattr(Steel, grade)
        assert (m.fy, m.fu, m.E, m.nu) == (fy, fu, 210e3, 0.3)

    @pytest.mark.xfail(strict=False, reason="Steel.S420 fu=500 differs from EN 10025-3 (S420N/NL t<=40: fu=520)")
    def test_s420_fu(self):
        assert Steel.S420.fu == 520

    @pytest.mark.xfail(strict=False, reason="Steel.S355/S275/S235 fy_40 equals fy; EN 10025-2 gives 335/255/215 for 40<t<=80 mm")
    def test_fy_40_values(self):
        assert (Steel.S355.fy_40, Steel.S275.fy_40, Steel.S235.fy_40) == (335, 255, 215)


# ---------------------------------------------------------------- bolts & joints
class TestBoltsEN1993_1_8:
    """Table 3.4. As: M16=157, M20=245, M24=353 mm2."""

    @pytest.mark.parametrize("size,cls,As,alpha_v", [(20, 8.8, 245, 0.6), (16, 10.9, 157, 0.5), (24, 5.6, 353, 0.6)])
    def test_shear_and_tension(self, size, cls, As, alpha_v):
        fub = {8.8: 800, 10.9: 1000, 5.6: 500}[cls]
        b = Bolt(size, cls)
        # code evaluates shear in threads (alpha_v 0.6 for 4.6/5.6/8.8, 0.5 for 4.8/5.8/6.8/10.9)
        assert b.shear_resistance() == approx(alpha_v * fub * As / 1.25, rel=1e-3)
        assert b.tension_resistance() == approx(0.9 * fub * As / 1.25, rel=1e-3)

    def test_bearing(self):
        # Fb,Rd = k1 alpha_b fu d t / gammaM2, d0 = 22 mm for M20
        e, p, d0, d, t, fu, fub = (40, 50), (70, 60), 22.0, 20.0, 10.0, 510.0, 800.0
        ad = e[0] / (3 * d0)
        k1 = min(2.8 * e[1] / d0 - 1.7, 1.4 * p[1] / d0 - 1.7, 2.5)
        ab = min(ad, fub / fu, 1.0)
        assert Bolt(20, 8.8).bearing_resistance(fu, t, list(e), list(p)) == approx(k1 * ab * fu * d * t / 1.25, rel=1e-3)


class TestRHSGapJointTable7_11:
    """EN 1993-1-1/1-8 Table 7.11 (K/N gap joints); same expressions in the CIDECT Design Guide No. 3."""

    @pytest.fixture
    def joint(self):
        chm = SteelMember(RHS(150, 150, 8), 3000, code_edition=EurocodeGen.GEN1)
        chm.add_section(ned=-100e3)
        b1, b2 = RHS(100, 100, 5), RHS(100, 100, 5)
        b1.Ned, b2.Ned = -100e3, 100e3
        return RHSKGapJoint(chm, [b1, b2], [45, 45], gap=20)

    def test_chord_face_failure(self, joint):
        b0 = t0 = None
        b0, t0, fy0 = 150.0, 8.0, 355.0
        gamma = b0 / (2 * t0)
        kn = 1.0  # chord stress small
        sum_b = 4 * 100.0
        expected = 8.9 * kn * fy0 * t0 ** 2 * math.sqrt(gamma) * sum_b / (4 * b0) / math.sin(math.radians(45))
        assert joint.chord_face_failure()[0] == approx(expected, rel=1e-3)

    def test_brace_effective_width(self, joint):
        b0, t0, fy0, b1, h1, t1, fy1 = 150.0, 8.0, 355.0, 100.0, 100.0, 5.0, 355.0
        beff = min(10 / (b0 / t0) * fy0 * t0 / (fy1 * t1) * b1, b1)
        expected = fy1 * t1 * (2 * h1 - 4 * t1 + b1 + beff)
        assert joint.brace_failure()[0] == approx(expected, rel=1e-3)

    def test_gamma_beta(self, joint):
        assert joint.gamma() == approx(150 / (2 * 8))
        assert joint.beta() == approx(100 / 150)


# ---------------------------------------------------------------- wind
class TestEC1_1_4Published:
    """EN 1991-1-4 eq. 4.4, 4.5, 4.7, 4.8, 4.10 with Finnish NA vb,0 = 21 m/s, cat. II z0 = 0.05 m."""

    def test_basic_velocity_pressure(self):
        assert wind.basic_velocity_pressure(21.0) == approx(0.5 * 1.25 * 21 ** 2)  # 275.6 Pa

    @pytest.mark.parametrize("cat,z0", [(2, 0.05), (3, 0.3)])
    def test_roughness_factor(self, cat, z0):
        kr = 0.19 * (z0 / 0.05) ** 0.07
        assert wind.terrain_roughness(10.0, cat) == approx(kr * math.log(10.0 / z0), rel=1e-3)

    def test_turbulence_and_peak_pressure(self):
        z, z0 = 10.0, 0.05
        Iv = 1.0 / math.log(z / z0)
        vm = 21.0 * 1.0066802996 * 1.0
        qp = (1 + 7 * Iv) * 0.5 * 1.25 * vm ** 2
        assert wind.turbulence_intensity(z, 2) == approx(Iv, rel=1e-4)
        assert wind.peak_velocity_pressure(z, 2, 21.0) == approx(qp, rel=1e-3)
        assert qp == approx(648.4, rel=1e-3)

    def test_wall_cpe_table_7_1(self):
        # h/d = 0.5: D, E linearly interpolated between h/d = 0.25 (+0.7/-0.3) and h/d = 1 (+0.8/-0.5)
        z = wind.rect_building_wall_pressure(40, 20, 10, 100.0, "long")
        assert [z[k]["cpe"] for k in "ABCDE"] == approx([-1.2, -0.8, -0.5, 0.7333, -0.3667], abs=1e-3)

    def test_flat_roof_cpe_table_7_2(self):
        # sharp eaves: F -1.8, G -1.2, H -0.7, I +/-0.2
        z = wind.flat_roof_pressure(20, 40, 6, 100.0)
        assert [z[k]["cpe"] for k in "FGH"] == [-1.8, -1.2, -0.7]
        assert z["I"]["cpe"] == [0.2, -0.2]


# ---------------------------------------------------------------- timber & concrete
class TestEC5Published:
    @pytest.mark.parametrize("sc,ldc,v", [(1, "perm", 0.6), (1, "lt", 0.7), (2, "mt", 0.8),
                                           (2, "st", 0.9), (1, "inst", 1.1), (3, "perm", 0.5),
                                           (3, "mt", 0.65), (3, "inst", 0.9)])
    def test_kmod_table_3_1(self, sc, ldc, v):
        assert ec5.kmod("solid_timber", sc, ldc) == v
        assert ec5.kmod("glt", sc, ldc) == v

    @pytest.mark.parametrize("sc,v", [(1, 0.6), (2, 0.8), (3, 2.0)])
    def test_kdef_table_3_2(self, sc, v):
        assert ec5.kdef("solid_timber", sc) == v

    def test_gammaM_table_2_3(self):
        assert ec5.get_gammaM("solid_timber") == 1.3
        assert ec5.get_gammaM("glt") == 1.25
        assert ec5.get_gammaM("lvl") == 1.2

    def test_design_strength_c24_bending(self):
        # fm,d = kmod fm,k / gammaM = 0.8*24/1.3 = 14.77 MPa (medium-term, SC1)
        assert ec5.k_to_d(24, 0.8, 1.3) == approx(14.77, abs=0.01)

    def test_en338_c24(self):
        t = Timber(T.C24)
        assert (t.fmk, t.ft0k, t.ft90k, t.fc0k, t.fc90k) == (24, 14, 0.5, 21, 2.5)
        assert (t.E0mean, t.E005, t.Gmean, t.rhok, t.rhomean) == (11000, 7400, 690, 350, 420)

    @pytest.mark.xfail(strict=False, reason="C24 fv,k = 2.5 (EN 338:2003) in code; EN 338:2009/2016 gives 4.0 MPa")
    def test_en338_c24_shear_current_edition(self):
        assert Timber(T.C24).fvk == 4.0

    def test_en14080_gl28c(self):
        t = Timber(T.GL28c)
        assert (t.fmk, t.fc0k) == (28, 24)
        assert t.E0mean == 12600 and t.rhok == 380


class TestEC2Published:
    def test_fcd_with_Finnish_NA(self):
        # 0.85*30/1.5 = 17.0 (alpha_cc = 0.85 as in the Finnish NA, the code default)
        assert ec2.fcd(30) == approx(17.0)
        assert ec2.fcd(30, 1.0, 1.5) == approx(20.0)  # recommended alpha_cc = 1.0, eq. 3.15

    def test_rebar_16(self):
        r = ec2.Rebar(16)
        assert r.A == approx(201.06, abs=0.01)
        assert r.weight == approx(1.578, abs=0.002)  # kg/m, rho = 7850
        assert r.fyd == approx(500 / 1.15, rel=1e-6)
        assert r.E == 210000

