# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela
"""
Created on Mon Jan  4 12:45:41 2021

Constants from EN 1995

@author: Viktor Haimi
"""
from metku.eurocodes.gen1.national_annex import FI as _NA  # Finnish National Annex values

# Partial safety factors taken from EN 1995-1-1 § 2, Table 2.3
gammaM_st = _NA.gammaM_st
gammaM_glt = _NA.gammaM_glt
gammaM_lvl = _NA.gammaM_lvl
gammaM_other = _NA.gammaM_other

# SFS-EN 1995-1-1 § 6.1.6
k_m = _NA.k_m
