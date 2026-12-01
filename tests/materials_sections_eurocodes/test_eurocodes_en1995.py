"""Unit tests for EN 1995-1-1 / 1-2 (gen1): kmod, kdef, partial factors, charring, fire protection."""

import math

import pytest
from pytest import approx

import metku.eurocodes.gen1.en1995.en1995_1_1 as ec5
import metku.eurocodes.gen1.en1995.en1995_1_2 as ec5_fire
from metku.eurocodes.gen1.en1995.fire_protection import (
    GypsumPlasterboardA,
    GypsumPlasterboardF,
    GypsumPlasterboardFF,
)
from metku.materials.timber_data import T, Timber


class TestEC5Basics:
    @pytest.mark.parametrize("material", ["solid_timber", "glt", "lvl"])
    @pytest.mark.parametrize("sc", [1, 2, 3])
    def test_kmod_increases_with_shorter_load_duration(self, material, sc):
        vals = [ec5.kmod(material, sc, c) for c in ("perm", "lt", "mt", "st", "inst")]
        assert vals == sorted(vals)

    def test_k_to_d(self):
        assert ec5.k_to_d(24, 0.8, 1.3) == approx(24 * 0.8 / 1.3)

    def test_unknown_timber_type_uses_other_gamma(self):
        assert ec5.get_gammaM("plywood") == ec5.gammaM_other

    def test_unknown_service_class_fails(self):
        with pytest.raises(KeyError):
            ec5.kmod("glt", 4, "mt")


class TestCharringSpeed:
    def test_softwood_solid_timber(self):
        assert ec5_fire.charring_speed(350, "solid_timber", "softwood", 100) == [0.65, 0.8]

    def test_softwood_glulam(self):
        assert ec5_fire.charring_speed(380, "glt", "softwood", 100) == [0.65, 0.7]

    @pytest.mark.parametrize(
        "rhok,beta",
        [
            (290, [0.65, 0.7]),
            (350, [0.65, 0.7]),
            (449, [0.65, 0.7]),
            (450, [0.5, 0.55]),
            (550, [0.5, 0.55]),
        ],
    )
    def test_hardwood_density_ranges(self, rhok, beta):
        # D12: only rhok == 290 exactly matched the first row, 290 < rhok < 450 returned None
        assert ec5_fire.charring_speed(rhok, "solid_timber", "hardwood", 100) == beta

    @pytest.mark.parametrize(
        "rhok,beta", [(410, [0.7, 0.75]), (480, [0.65, 0.7]), (500, [0.65, 0.7])]
    )
    def test_lvl(self, rhok, beta):
        assert ec5_fire.charring_speed(rhok, "lvl", "softwood", 100) == beta

    def test_thin_protection_correction(self):
        # beta_0,rho,t = beta_0 k_rho k_h, k_rho = sqrt(450/rho_k), k_h = sqrt(20/h_p)
        b0, bn = ec5_fire.charring_speed(350, "solid_timber", "softwood", 10)
        assert b0 == approx(0.65 * math.sqrt(450 / 350) * math.sqrt(20 / 10))
        assert bn == 0.8

    def test_timber_class_feeds_charring(self):
        t = Timber(T.D30)
        assert ec5_fire.charring_speed(t.rhok, t.type, t.hardness, 100) == [0.5, 0.55]


class TestDepthOfChar:
    def test_unprotected(self):
        # d = beta_n t + k0 d0 with d0 = 7 mm, k0 = min(t/20, 1)
        assert ec5_fire.d_char_n(None, 30, 0.8) == approx(0.8 * 30 + 7)
        assert ec5_fire.d_char_n(None, 10, 0.8) == approx(0.8 * 10 + 0.5 * 7)

    def test_zero_time(self):
        assert ec5_fire.d_char_n(None, 0, 0.8) == 0.0

    def _protected(self):
        fp = GypsumPlasterboardF(0)
        fp.protected_material(Timber(T.C24))
        fp.set_tf_for_gypsumF()
        fp.set_ta()
        return fp

    def test_f_board_times(self):
        fp = self._protected()
        # t_f = 12.5 / (0.73 beta_n) + t_ch, t_a = min(2 t_f, 25/(2 beta_n) + t_f)
        assert fp.t_f == approx(12.5 / (0.73 * 0.8) + 28)
        assert fp.t_a == approx(min(2 * fp.t_f, 25 / 1.6 + fp.t_f))

    def test_no_charring_before_board_falls(self):
        fp = self._protected()
        assert ec5_fire.d_char_n(fp, fp.t_ch - 1, 0.8) == 0

    def test_char_depth_is_continuous_at_failure_time(self):
        # D13: t == t_f fell into the wrong branch (jump of (t_a - t_f) beta_n)
        fp = self._protected()
        eps = 1e-9
        assert ec5_fire.d_char_n(fp, fp.t_f, 0.8) == approx(
            ec5_fire.d_char_n(fp, fp.t_f - eps, 0.8), abs=1e-5
        )
        assert ec5_fire.d_char_n(fp, fp.t_f, 0.8) == approx(
            ec5_fire.d_char_n(fp, fp.t_f + eps, 0.8), abs=1e-5
        )

    def test_char_depth_is_continuous_at_ta_and_monotonic(self):
        fp = self._protected()
        eps = 1e-9
        assert ec5_fire.d_char_n(fp, fp.t_a, 0.8) == approx(
            ec5_fire.d_char_n(fp, fp.t_a + eps, 0.8), abs=1e-5
        )
        ts = [fp.t_ch + 0.5 * i for i in range(1, 120)]
        d = [ec5_fire.d_char_n(fp, t, 0.8) for t in ts]
        assert all(b >= a - 1e-9 for a, b in zip(d, d[1:]))

    def test_protected_chars_less_than_unprotected(self):
        fp = self._protected()
        assert ec5_fire.d_char_n(fp, 60, 0.8) < ec5_fire.d_char_n(None, 60, 0.8)


class TestFireProtectionBoards:
    @pytest.mark.parametrize(
        "cls,joint,t_ch,t_f_fixed",
        [(GypsumPlasterboardA, 0, 22, 22), (GypsumPlasterboardA, 5, 13, 13)],
    )
    def test_type_a_has_fixed_failure_time(self, cls, joint, t_ch, t_f_fixed):
        fp = cls(joint)
        assert (fp.t_ch, fp.t_f) == (t_ch, t_f_fixed) and not fp.tf_from_charring

    @pytest.mark.parametrize("cls", [GypsumPlasterboardF, GypsumPlasterboardFF])
    def test_type_f_failure_time_is_derived(self, cls):
        assert cls(0).tf_from_charring and cls(0).t_f is None
