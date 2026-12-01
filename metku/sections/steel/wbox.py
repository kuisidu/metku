# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
"""
Welded box sections

Rebuilt from geometry (the earlier class, copied from the WQ section, could not be constructed):
two flanges of width ``b`` and two webs of thickness ``tw`` flush with the flange edges.
"""

import math

import numpy as np

from metku.sections.drawing import OutlinePart, rectangle
from metku.sections.steel.steel_section import SteelSection


def _pair(value):
    """Scalar -> (value, value); two-element sequence -> (top, bottom)."""
    if isinstance(value, (list, tuple, np.ndarray)):
        top, bottom = value
        return float(top), float(bottom)
    return float(value), float(value)


def _abs_moment(width, z0, z1, zp):
    """Integral of |z - zp| over a rectangle of ``width`` spanning z0..z1."""
    if z0 >= zp or z1 <= zp:
        return width * abs(0.5 * (z0 + z1) - zp) * (z1 - z0)
    return 0.5 * width * ((zp - z0) ** 2 + (z1 - zp) ** 2)


class WBSection(SteelSection):
    """Welded box section.

    Parameters
    ----------
    h : float
        Total height.
    tw : float
        Thickness of each of the two webs.
    b : float
        Width of the flanges (outer width of the box).
    tf : float or (top, bottom)
        Flange thickness; one value for both flanges or ``[top, bottom]``.
    fy : float or SteelMaterial
        Yield strength or material.
    weld_throat : float
        Throat thickness of the fillet welds [mm] (stored; used for the buckling curve note below).
    """

    def __init__(self, h, tw, b, tf, fy=355, weld_throat=5):
        self.h = float(h)
        self.tw = float(tw)
        self.b = float(b)
        self.tt, self.tb = _pair(tf)
        self.weld_throat = weld_throat
        if self.hw <= 0 or self.b <= 2 * self.tw:
            raise ValueError("WBSection: flanges and webs overlap (check h, b, tf, tw).")

        A = self.area()
        Au = 2 * (self.b + self.h)
        second_moments = [self.second_moment_y(), self.second_moment_z()]
        Wel = [second_moments[0] / max(self.zel, self.h - self.zel),
               second_moments[1] / (0.5 * self.b)]
        Wpl = [self.plastic_modulus_y(), self.plastic_modulus_z()]
        super().__init__(fy, A, second_moments, Au, Wpl, Wel,
                         [self.b * (self.tt + self.tb), 2 * self.hw * self.tw])
        eta = self.code.shear_eta(self.fy)
        self.Ashear = [eta * self.b * (self.tt + self.tb), 2 * eta * self.hw * self.tw]

        self.It = self.torsional_constant()
        self.Iw = 0.0
        # EN 1993-1-1 Table 6.2 (welded box, in general) and Table 6.5 (welded sections);
        # needs human verification
        self.imp_factor = [self.code.buckling_curve["b"], self.code.buckling_curve["b"]]
        lt = "c" if self.h / self.b <= 2.0 else "d"
        self.imp_factor_LT = self.code.buckling_curve[lt]
        self.imp_factor_LT_gen = self.imp_factor_LT

    def __repr__(self):
        return f"WBSection {self.h:.0f}X{self.b:.0f} tw={self.tw:g} tf={self.tt:g}/{self.tb:g}"

    @property
    def tf(self):
        return [self.tt, self.tb]

    @property
    def hw(self):
        """Clear web height between the flanges."""
        return self.h - self.tt - self.tb

    @property
    def At(self):
        return self.b * self.tt

    @property
    def Ab(self):
        return self.b * self.tb

    @property
    def Aw(self):
        """Area of one web."""
        return self.hw * self.tw

    def area(self):
        return self.At + self.Ab + 2 * self.Aw

    @property
    def zel(self):
        """Centroid height above the bottom of the section."""
        return (self.Ab * self.tb / 2 + 2 * self.Aw * (self.tb + self.hw / 2)
                + self.At * (self.h - self.tt / 2)) / self.area()

    def elastic_neutral_axis(self):
        """Elastic neutral axis measured from the bottom of the section."""
        return self.zel

    def second_moment_y(self):
        z = self.zel
        zt, zb, zw = self.h - self.tt / 2, self.tb / 2, self.tb + self.hw / 2
        return (self.b * self.tt ** 3 / 12 + self.At * (zt - z) ** 2
                + self.b * self.tb ** 3 / 12 + self.Ab * (zb - z) ** 2
                + 2 * (self.tw * self.hw ** 3 / 12 + self.Aw * (zw - z) ** 2))

    def second_moment_z(self):
        return ((self.tt + self.tb) * self.b ** 3 / 12
                + 2 * (self.hw * self.tw ** 3 / 12 + self.Aw * ((self.b - self.tw) / 2) ** 2))

    def plastic_neutral_axis(self):
        """Height of the plastic neutral axis above the bottom (equal areas above and below)."""
        parts = self._rectangles()
        lo, hi = 0.0, self.h
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            below = sum(w * max(0.0, min(z1, mid) - z0) for w, z0, z1 in parts)
            lo, hi = (mid, hi) if below < self.area() / 2 else (lo, mid)
        return 0.5 * (lo + hi)

    def _rectangles(self):
        """(width, z0, z1) of the plate strips: bottom flange, two webs (combined), top flange."""
        return [(self.b, 0.0, self.tb), (2 * self.tw, self.tb, self.tb + self.hw),
                (self.b, self.h - self.tt, self.h)]

    def plastic_modulus_y(self):
        zp = self.plastic_neutral_axis()
        return sum(_abs_moment(w, z0, z1, zp) for w, z0, z1 in self._rectangles())

    def plastic_modulus_z(self):
        b, tw = self.b, self.tw
        return (self.tt + self.tb) * b ** 2 / 4 + self.hw * (b ** 2 / 4 - (b / 2 - tw) ** 2)

    def torsional_constant(self):
        """St. Venant constant of the closed thin-walled box (Bredt), on the mid-line."""
        bm = self.b - self.tw
        hm = self.h - 0.5 * (self.tt + self.tb)
        perimeter = bm / self.tt + bm / self.tb + 2 * hm / self.tw
        return 4 * (bm * hm) ** 2 / perimeter

    # -- classification (EN 1993-1-1 Table 5.2): internal parts between the webs and the flanges
    def flange_class(self, verb=False):
        c = self.b - 2 * self.tw
        return self.code.internal_part_in_compression(c / max(self.tt, self.tb), self.eps)

    def web_class_comp(self, verb=False):
        return self.code.internal_part_in_compression(self.hw / self.tw, self.eps)

    def web_class_bend(self, verb=False):
        return self.code.internal_part_in_bending(self.hw / self.tw, self.eps)

    def web_class_comp_bend(self, Ned, verb=False):
        # the compression class bounds every compression/bending state: conservative
        return self.web_class_comp(verb)

    # -- drawing
    def outline(self):
        """Outer rectangle with the rectangular hole between flanges and webs."""
        y0 = -0.5 * self.h
        outer = rectangle(-0.5 * self.b, y0, 0.5 * self.b, y0 + self.h)
        hole = rectangle(-0.5 * self.b + self.tw, y0 + self.tb, 0.5 * self.b - self.tw,
                         y0 + self.h - self.tt)
        return [OutlinePart([outer, hole], label=repr(self))]

    def centroid_point(self):
        return (0.0, self.zel - 0.5 * self.h)

    def shear_centre_point(self):
        """On the symmetry axis; known only for equal flange thicknesses (then = centroid)."""
        return self.centroid_point() if math.isclose(self.tt, self.tb) else None
