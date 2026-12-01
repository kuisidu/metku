# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""
Material data: name-based access to steel (compatibility layer).

The data and the model live in :mod:`metku.materials.steel`; ``Steel`` and ``StainlessSteel`` here
are thin :class:`~metku.materials.steel.SteelMaterial` subclasses that keep the older
construction by grade name and the internal mm-based density: ``rho`` is in kg/mm3 here
(7850e-9), ``density`` is in kg/m3 as everywhere else.

Created on Wed Aug  7 09:23:08 2019

@author: kmela
"""

from metku.materials.steel import (
    GRADES,
    STAINLESS_E,
    STAINLESS_GRADES,
    STEEL_E,
    STEEL_NU,
    STEEL_RHO,
    SteelMaterial,
)

_RHO_MM3 = STEEL_RHO / 1e9  # kg/m3 -> kg/mm3

#: grade -> properties in the layout of the earlier table (rho in kg/mm3)
steels = {name: {"fy": fy, "fu": fu, "E": STEEL_E, "v": STEEL_NU, "rho": _RHO_MM3}
          for name, (fy, fu, _fy40) in GRADES.items()}

stainless = {grade: {**{product: {"fy": fy, "fu": fu} for product, (fy, fu) in products.items()},
                     "E": STAINLESS_E, "v": STEEL_NU, "rho": _RHO_MM3}
             for grade, products in STAINLESS_GRADES.items()}


class _MillimetreDensity(SteelMaterial):
    """SteelMaterial whose ``rho`` reads in kg/mm3 (internal mm-based unit system of metku)."""

    @property
    def rho(self):
        return self.density / 1e9

    @rho.setter
    def rho(self, value):
        self.density = value * 1e9


class Steel(_MillimetreDensity):
    """Carbon steel by grade name: ``Steel("S355")``."""

    def __init__(self, steel_grade="S355"):
        try:
            fy, fu, fy_40 = GRADES[steel_grade]
        except KeyError:
            raise KeyError(steel_grade) from None
        super().__init__(fy, fu, fy_40, name=steel_grade)


class StainlessSteel(_MillimetreDensity):
    """Stainless steel by grade and product: ``StainlessSteel("1.4301", "sections")``."""

    def __init__(self, steel_grade="1.4301", product="sections"):
        fy, fu = STAINLESS_GRADES[steel_grade][product]
        super().__init__(fy, fu, E=STAINLESS_E, name=steel_grade)
        self.product = product
