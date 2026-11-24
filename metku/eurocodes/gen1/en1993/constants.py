# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""
Created on Wed Mar 14 22:50:51 2018

Constants for EN 1993

@author: kmela
"""

from metku.eurocodes.gen1.national_annex import FI as _NA  # Finnish National Annex values

# Constants: Young's modulus, Shear modulus, density
# Units: N, mm, i.e. MPa =N/mm^2

# Young's modulus Mpa
E = 210.0e3

# Shear modulus Mpa
G = 81.0e3

# Poisson's ratio MPa
NU = 0.3

# Density kg/mm^3
density = 7850.0e-9

# Partial safety factors
gammaM0 = _NA.gammaM0
gammaM1 = _NA.gammaM1
gammaM2 = _NA.gammaM2
gammaM5 = _NA.gammaM5

# Safety factor for fire
gammaMfi = _NA.gammaMfi
