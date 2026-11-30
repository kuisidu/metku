#  This source code is licensed under the MIT license. See LICENSE in the repository root directory.
#  Copyright (c) 2022. Metku team.
#  All rights reserved.

import unittest

from metku.profiles.steel import ISections

profile = ISections.IPE80


class MyTestCase(unittest.TestCase):
    """
    Test values from
    https://eurocodeapplied.com/design/en1993/ipe-hea-heb-hem-design-properties
    """

    def test_h(self):
        self.assertEqual(profile.h, 80)

    def test_b(self):
        self.assertEqual(profile.b, 46)

    def test_tw(self):
        self.assertEqual(profile.tw, 3.8)

    def test_tf(self):
        self.assertEqual(profile.tf, 5.2)

    def test_r(self):
        self.assertEqual(profile.r, 5)

    def test_perimeter(self):
        self.assertAlmostEqual(profile.P / 1e3, 0.328, places=3)

    def test_area(self):
        self.assertAlmostEqual(profile.A, 764, places=0)

    def test_shear_area_z(self):
        self.assertAlmostEqual(profile.Avz, 358, places=0)

    def test_shear_area_y(self):
        self.assertAlmostEqual(profile.Avy, 478, places=0)

    def test_second_moment_y(self):
        self.assertAlmostEqual(profile.Iy / 1e6, 0.8014, places=4)

    def test_radius_of_gyration_y(self):
        self.assertAlmostEqual(profile.iy, 32.4, places=1)

    def test_elastic_modulus_y(self):
        self.assertAlmostEqual(profile.Wely / 1e3, 20.03, places=2)

    def test_plastic_modulus_y(self):
        self.assertAlmostEqual(profile.Wply / 1e3, 23.22, places=2)

    def test_second_moment_z(self):
        self.assertAlmostEqual(profile.Iz / 1e6, 0.08489, places=5)

    def test_radius_of_gyration_z(self):
        self.assertAlmostEqual(profile.iz, 10.5, places=1)

    def test_elastic_modulus_z(self):
        self.assertAlmostEqual(profile.Welz / 1e3, 3.691, places=3)

    def test_plastic_modulus_z(self):
        self.assertAlmostEqual(profile.Wplz / 1e3, 5.818, places=3)

    def test_torsion_constant(self):
        self.assertAlmostEqual(profile.It / 1e3, 6.727, places=2)

    def test_torsion_modulus(self):
        # Wt = It / t_max; source column in 10^3 mm^3
        self.assertAlmostEqual(profile.Wt / 1e3, 1.294, places=2)

    def test_warping_constant(self):
        # Source: Iw = 115.1e6 mm^6 (FE result, Kraus & Kindmann); the thin-walled
        # formula tf b^3 (h - tf)^2 / 24 used here gives 118.0e6 (+2.5 %)
        self.assertAlmostEqual(profile.Iw / 1e6, 115.1, delta=0.03 * 115.1)

    def test_warping_modulus(self):
        # Ww = Iw / max(omega), max(omega) = b (h - tf) / 4; source column in 10^3 mm^4
        self.assertAlmostEqual(profile.Ww / 1e3, 135.2, delta=0.02 * 135.2)

    def test_torsion_and_warping_properties_of_other_ipe_profiles(self):
        # (It [10^3 mm^4], Wt [10^3 mm^3], Iw [10^6 mm^6], Ww [10^3 mm^4]) from the same table
        ref = {
            "IPE200": (68.46, 8.054, 12746, 2683),
            "IPE300": (197.5, 18.46, 124260, 11520),
            "IPE400": (504.1, 37.34, 482890, 27930),
            "IPE600": (1646, 86.63, 2814700, 88510),
        }
        for name, (it, wt, iw, ww) in ref.items():
            p = getattr(ISections, name)
            with self.subTest(name):
                self.assertAlmostEqual(p.It / 1e3, it, delta=0.025 * it)
                self.assertAlmostEqual(p.Wt / 1e3, wt, delta=0.025 * wt)
                self.assertAlmostEqual(p.Iw / 1e6, iw, delta=0.03 * iw)
                self.assertAlmostEqual(p.Ww / 1e3, ww, delta=0.02 * ww)


if __name__ == '__main__':
    unittest.main()
