# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-
"""
Created on Mon Jan  4 12:48:16 2021

Design rules of EN 1995-1-1, Design of Timber Structures

@author: Viktor Haimi
"""
try:
    from metku.eurocodes.gen1.en1995.constants import *
except:
    from eurocodes.gen1.en1995.constants import *

# Source "EK5L2020" = Eurokoodi 5 lyhennetty suunnitteluohje 2020 (Puuinfo), Table 3.1,
# verified by a human for 'perm', 'mt' (medium-term) and 'inst' (instantaneous) of sawn timber,
# glulam and LVL: SC1/SC2 0.60/0.80/1.10, SC3 0.50/0.65/0.90. The 'lt' and 'st' classes are
# NOT covered by that guide (unverified). Panel products are not implemented here; with loads of
# several duration classes use the kmod of the shortest-duration load.
kmod_data = {'solid_timber': {1: {'perm': 0.6, 'lt': 0.7, "mt": 0.8, "st": 0.9, "inst": 1.1},
                              2: {'perm': 0.6, 'lt': 0.7, "mt": 0.8, "st": 0.9, "inst": 1.1},
                              3: {'perm': 0.5, 'lt': 0.55, "mt": 0.65, "st": 0.7, "inst": 0.9}
                              },
             'glt': {1: {'perm': 0.6, 'lt': 0.7, "mt": 0.8, "st": 0.9, "inst": 1.1},
                     2: {'perm': 0.6, 'lt': 0.7, "mt": 0.8, "st": 0.9, "inst": 1.1},
                     3: {'perm': 0.5, 'lt': 0.55, "mt": 0.65, "st": 0.7, "inst": 0.9}
                     },
             'lvl': {1: {'perm': 0.6, 'lt': 0.7, "mt": 0.8, "st": 0.9, "inst": 1.1},
                     2: {'perm': 0.6, 'lt': 0.7, "mt": 0.8, "st": 0.9, "inst": 1.1},
                     3: {'perm': 0.5, 'lt': 0.55, "mt": 0.65, "st": 0.7, "inst": 0.9}
                    }
             }

# EK5L2020 Table 3.2, verified: sawn/round timber, glulam, LVL (SC1/2/3) 0.60/0.80/2.00.
# For timber installed nearly saturated and likely to dry under load, add 1.0 to kdef (not applied).
kdef_data = {'solid_timber': {1: 0.6, 2: 0.8, 3: 2.0},
             'glt': {1: 0.6, 2: 0.8, 3: 2.0},
             'lvl': {1: 0.6, 2: 0.8, 3: 2.0}
             }


def kmod(material: str, service_class: int, load_duration_class: str) -> float:
    """
    SFS-EN 1995-1-1 § 3, taulukko 3.1
    @param material:                valittu materiaali
    @param service_class:           käyttöluokka
    @param load_duration_class:     aikaluokka
    @return:                        palauttaa k_mod arvon
    """
    return kmod_data[material][service_class][load_duration_class]


def kdef(material: str, service_class: int) -> float:
    """
    SFS-EN 1995-1-1 § 3, taulukko 3.2
    @param material:        valittu materiaali
    @param service_class:   käyttöluokka
    @return:                palauttaa k_def arvon
    """
    return kdef_data[material][service_class]


def k_to_d(f_k: float, kmod: float, safety_factor: float) -> float:
    return (kmod * f_k) / safety_factor


def get_gammaM(timber_type: str) -> float:
    if timber_type == 'solid_timber':
        return gammaM_st
    elif timber_type == 'glt':
        return gammaM_glt
    elif timber_type == 'lvl':
        return gammaM_lvl
    else:
        return gammaM_other
