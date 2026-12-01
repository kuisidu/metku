"""Unit tests for metku.eurocodes.gen1 EN 1993-1-1 and EN 1993-1-5 (hand calculations)."""

import math

import pytest
from pytest import approx

import metku.eurocodes.gen1.en1993.en1993_1_1 as ec3
import metku.eurocodes.gen1.en1993.en1993_1_5 as ec3_5
from metku.eurocodes.gen1.en1993 import constants


class TestConstantsAndEpsilon:
    def test_finnish_na_constants(self):
        assert (constants.gammaM0, constants.gammaM1, constants.gammaM2) == (1.0, 1.0, 1.25)
        assert (constants.E, constants.G, constants.NU) == (210e3, 81e3, 0.3)
        assert constants.density == approx(7850e-9)

    @pytest.mark.parametrize("fy", [235, 355, 460, 690])
    def test_epsilon(self, fy):
        assert ec3.epsilon(fy) == approx(math.sqrt(235 / fy))


class TestSwayImperfection:
    def test_value(self):
        # phi = 1/200 * alpha_h * alpha_m,  h = 6 m, m = 2 columns
        assert ec3.sway_imperfection(6, 2) == approx(
            0.005 * (2 / math.sqrt(6)) * math.sqrt(0.5 * 1.5)
        )

    def test_alpha_h_bounds(self):
        # 2/3 <= alpha_h <= 1
        assert ec3.sway_imperfection(2, 1) == approx(0.005 * 1.0 * 1.0)
        assert ec3.sway_imperfection(100, 1) == approx(0.005 * 2 / 3)


class TestBucklingCurves:
    def test_imperfection_factors(self):
        assert ec3.buckling_curve == {"a0": 0.13, "a": 0.21, "b": 0.34, "c": 0.49, "d": 0.76}

    @pytest.mark.parametrize("lam,alpha", [(0.5, 0.34), (1.0, 0.49), (1.5, 0.21), (2.5, 0.76)])
    def test_chi_equals_closed_form(self, lam, alpha):
        phi = 0.5 * (1 + alpha * (lam - 0.2) + lam**2)
        assert ec3.buckling_reduction_factor(lam, alpha) == approx(
            1 / (phi + math.sqrt(phi**2 - lam**2))
        )

    def test_chi_bounds_and_monotonic(self):
        chis = [ec3.buckling_reduction_factor(k / 10, 0.34) for k in range(0, 40)]
        assert chis[0] == 1.0 and all(0 < c <= 1 for c in chis)
        assert all(a >= b for a, b in zip(chis, chis[1:]))

    def test_curve_order(self):
        # a0 >= a >= b >= c >= d at fixed slenderness
        chis = [
            ec3.buckling_reduction_factor(1.0, ec3.buckling_curve[k])
            for k in ("a0", "a", "b", "c", "d")
        ]
        assert chis == sorted(chis, reverse=True)


class TestResistances:
    def test_buckling_strength(self):
        assert ec3.buckling_strength(1000, 355, 0.5) == approx(0.5 * 1000 * 355)

    def test_tension_and_net(self):
        assert ec3.tension_resistance(1000, 355) == approx(355e3)
        assert ec3.net_section_resistance(1000, 510) == approx(0.9 * 1000 * 510 / 1.25)

    def test_beam_column_utility(self):
        # 6.61 style: N/(chi NRk) + ky M/(chiLT MRk) + Mz part
        assert ec3.beam_column_utility(0.3, 0.4, 1.2, chiLT=0.8, UMz=0.1) == approx(
            0.3 + 1.2 * 0.4 / 0.8 + 0.1
        )


class TestInteractionFactors:
    """Annex B (method 2), Table B.1; textbook form, flagged for human verification (D9)."""

    def test_kyy_class_1_2_with_cap(self):
        assert ec3.kyy(0.5, 0.7, Cmy=0.9) == approx(0.9 * (1 + 0.5 * 0.5))
        # (lam - 0.2) is capped at 0.8
        assert ec3.kyy(1.0, 1.5) == approx(1 + 0.8)

    def test_kyy_class_3_4(self):
        # Cmy (1 + 0.6 lam n) <= Cmy (1 + 0.6 n)
        assert ec3.kyy(0.5, 0.3, section_class=3) == approx(1 + 0.6 * 0.3 * 0.5)
        assert ec3.kyy(0.5, 2.0, section_class=3) == approx(1 + 0.6 * 0.5)

    def test_kzz_i_sections(self):
        assert ec3.kzz(0.4, 0.5, 1.0, profile="I") == approx(1 + (2 * 0.5 - 0.6) * 0.4)
        assert ec3.kzz(0.4, 2.0, 1.0, profile="I") == approx(1 + 1.4 * 0.4)

    def test_kzz_hollow(self):
        assert ec3.kzz(0.4, 0.7, 0.9) == approx(0.9 * (1 + 0.5 * 0.4))

    def test_kzz_class_3_4(self):
        assert ec3.kzz(0.5, 0.3, 1.0, section_class=3) == approx(1 + 0.6 * 0.3 * 0.5)
        assert ec3.kzz(0.5, 2.0, 1.0, section_class=3) == approx(1 + 0.6 * 0.5)

    def test_cross_terms(self):
        assert ec3.kyz(0.5) == approx(0.3)
        assert ec3.kyz(0.5, section_class=3) == approx(0.5)
        assert ec3.kzy(ky=0.5) == approx(0.3)
        assert ec3.kzy(ky=0.5, section_class=3) == approx(0.4)

    def test_kzy_torsion_susceptible(self):
        # lam >= 0.4: 1 - 0.1 min(lam,1)/(CmLT - 0.25) n
        assert ec3.kzy(UN=0.4, slend=0.8, CmLT=0.9, susceptible_to_torsion=True) == approx(
            1 - 0.1 * 0.8 / 0.65 * 0.4
        )
        # lam < 0.4: min(0.6 + lam, ...)
        assert ec3.kzy(UN=0.4, slend=0.3, CmLT=0.9, susceptible_to_torsion=True) == approx(
            min(0.9, 1 - 0.1 * 0.3 / 0.65 * 0.4)
        )


class TestEquivalentMomentFactor:
    @pytest.mark.parametrize(
        "ends,cm", [([100, 100], 1.0), ([0, 100], 0.6), ([-50, 100], 0.4), ([-100, 100], 0.4)]
    )
    def test_linear_diagrams(self, ends, cm):
        # Cm = 0.6 + 0.4 psi >= 0.4
        assert ec3.equivalent_moment_factor(ends) == approx(cm)

    def test_mid_span_moment_only(self):
        assert ec3.equivalent_moment_factor([0, 0], Mspan=10, load="uniform") == approx(0.95)
        assert ec3.equivalent_moment_factor([0, 0], Mspan=10, load="point") == approx(0.90)

    def test_consistency_with_linear_midspan(self):
        assert ec3.equivalent_moment_factor([40, 100], Mspan=70) == approx(
            ec3.equivalent_moment_factor([40, 100])
        )


class TestClassificationLimits:
    @pytest.mark.parametrize(
        "fn,limits",
        [
            (ec3.internal_part_in_compression, (33, 38, 42)),
            (ec3.internal_part_in_bending, (72, 83, 124)),
            (ec3.outstand_part_in_compression, (9, 10, 14)),
            (ec3.CHS_class, (50, 70, 90)),
        ],
    )
    def test_boundaries_exact(self, fn, limits):
        e = 1.0
        for cls, lim in enumerate(limits, start=1):
            assert fn(lim, e) == cls
            assert fn(lim + 1e-6, e) == cls + 1

    def test_chs_limits_scale_with_eps_squared(self):
        assert ec3.CHS_class(50 * 0.81**2, 0.81) == 1

    def test_comp_bend_pure_compression_and_bending_limits(self):
        # alpha = 1 (pure compression): class 1 limit 396 e / (13 - 1) = 33 e
        assert ec3.internal_part_comp_bend(33, 1.0, 1.0, 1.0) == 1
        assert ec3.internal_part_comp_bend(33.1, 1.0, 1.0, 1.0) == 2
        # alpha = 0.5: 36 e / 0.5 = 72 e
        assert ec3.internal_part_comp_bend(72, 1.0, 0.5, -1.0) == 1

    def test_comp_bend_class_3_psi_minus_1(self):
        # psi = -1: 62 e (1 - psi) sqrt(-psi) = 124 e
        assert ec3.internal_part_comp_bend(124, 1.0, 0.5, -1.0) == 3
        assert ec3.internal_part_comp_bend(125, 1.0, 0.5, -1.0) == 4


class TestEN1993_1_5:
    def test_reduction_factors(self):
        assert ec3_5.reduction_factor_internal(1.0, 1.0) == approx((1 - 0.055 * 4) / 1.0)
        assert ec3_5.reduction_factor_internal(0.5, 1.0) == 1.0
        assert ec3_5.reduction_factor_outstand(1.0) == approx(0.812)
        assert ec3_5.reduction_factor_outstand(0.7) == 1.0

    def test_lambda_p(self):
        assert ec3_5.lambda_p(200, 5, 1.0, 4.0) == approx(200 / 5 / (28.4 * 2))

    @pytest.mark.parametrize(
        "psi,k",
        [
            (1.0, 4.0),
            (0.0, 7.81),
            (-1.0, 23.9),
            (0.5, 8.2 / 1.55),
            (-0.5, 7.81 + 6.29 * 0.5 + 9.78 * 0.25),
            (-2.0, 5.98 * 9),
        ],
    )
    def test_internal_buckling_factor_table_4_1(self, psi, k):
        assert ec3_5.buckling_factor_internal(psi) == approx(k)

    def test_internal_buckling_factor_out_of_range(self):
        # D10: psi < -3 left ksigma undefined (UnboundLocalError)
        with pytest.raises(ValueError):
            ec3_5.buckling_factor_internal(-3.5)

    @pytest.mark.parametrize(
        "psi,k", [(1.0, 0.43), (0.0, 0.57), (-1.0, 0.85), (0.5, 0.57 - 0.105 + 0.0175)]
    )
    def test_outstand_buckling_factor_tip(self, psi, k):
        assert ec3_5.buckling_factor_outstand(psi, "tip") == approx(k)

    @pytest.mark.parametrize(
        "psi,k",
        [
            (1.0, 0.43),
            (0.5, 0.578 / 0.84),
            (0.0, 1.7),
            (-0.5, 1.7 + 2.5 + 17.1 * 0.25),
            (-1.0, 23.8),
        ],
    )
    def test_outstand_buckling_factor_support(self, psi, k):
        # D11: psi = 1 fell through to the else branch (23.8)
        assert ec3_5.buckling_factor_outstand(psi, "support") == approx(k)

    def test_effective_width_uniform_compression(self):
        beff, (be1, be2) = ec3_5.effective_width_internal(200.0, 1.0, 0.8)
        assert (beff, be1, be2) == approx((160.0, 80.0, 80.0))

    def test_effective_width_psi_0_5(self):
        beff, (be1, be2) = ec3_5.effective_width_internal(200.0, 0.5, 0.8)
        assert beff == approx(160.0)
        assert be1 == approx(2 / 4.5 * 160.0) and be1 + be2 == approx(beff)

    def test_effective_width_bending(self):
        # psi = -1: beff = rho b / 2, be1 = 0.4 beff, be2 = 0.6 beff
        beff, (be1, be2) = ec3_5.effective_width_internal(200.0, -1.0, 0.8)
        assert (beff, be1, be2) == approx((80.0, 32.0, 48.0))

    def test_shear_eta(self):
        assert ec3_5.shear_eta(355) == 1.2 and ec3_5.shear_eta(690) == 1.0

    @pytest.mark.parametrize(
        "lam,post,chi",
        [
            (0.5, "non-rigid", 1.2),
            (0.9, "non-rigid", 0.83 / 0.9),
            (1.5, "non-rigid", 0.83 / 1.5),
            (1.5, "rigid", 1.37 / 2.2),
        ],
    )
    def test_shear_buckling_reduction_factor(self, lam, post, chi):
        assert ec3_5.shear_buckling_reduction_factor(lam, 1.2, post) == approx(chi)

    def test_shear_buckling_reduction_factor_bad_post(self):
        with pytest.raises(ValueError):
            ec3_5.shear_buckling_reduction_factor(1.5, 1.2, "weird")

    def test_shear_buckling_chain_square_panel(self):
        # a = hw = 500, t = 6: k_tau = 5.34 + 4 = 9.34; sigma_E = 190000 (6/500)^2
        tau = ec3_5.tau_crit(500, 500, 6, 500, False)
        assert tau == approx(9.34 * 190000 * (6 / 500) ** 2)
        lam = ec3_5.shear_buckling_slenderness(355, tau)
        assert lam == approx(0.76 * math.sqrt(355 / tau))
        chi = ec3_5.shear_buckling_reduction_factor(lam, 1.2)
        assert ec3_5.shear_buckling_web(chi, 355, 500, 6) == approx(
            chi * 355 * 500 * 6 / math.sqrt(3)
        )

    def test_shear_buckling_coefficient_narrow_panel(self):
        assert ec3_5.shear_buckling_coefficient(500, 250) == approx(4.0 + 5.34 * 4)

    def test_transverse_force_resistance_trends(self):
        base = ec3_5.transverse_force_resistance(355, 400, 6, 355, 150, 10, 50)
        assert base > 0
        assert ec3_5.transverse_force_resistance(355, 400, 8, 355, 150, 10, 50) > base
        assert ec3_5.transverse_force_resistance(355, 400, 6, 355, 150, 10, 100) > base
        # bounded by the plastic bearing of the web over the loaded length + flange spread
        assert base <= 355 * (50 + 2 * 10 * (1 + math.sqrt(355 * 150 / 355 / 6))) * 6
