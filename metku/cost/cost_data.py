# Author(s): Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Copyright 2022 Kristo Mela
# -*- coding: utf-8 -*-

# File contains cost data of parts and materials used in manufacturing of end-plate connection

work_mins_in_a = 252.0*8.0*60.0                 # Work minutes in year [min]

c_land = 12.0                                   # Cost of the land for the building [e/m^2], Haapio, 3.3.3
c_construction = 900 + c_land                   # Real estate construction cost [e/m^2], Haapio, 4.3.3
RE_maintenance = 72.0                           # Real estate maintenance cost [e/(m^2*a)], Haapio, 4.3.6
c_En_unit = 0.1                                 # Unit cost of electricity [e/kWh], Haapio, 4.3.5

STEEL_DENSITY = 7850.0e-9                       # Density of structural steel [kg/mm^3]

# Hot rolled plate

# Steel basic price [e/tonne]
BASIC_STEEL_PRICE = 1169.0

# Steel grade add-on [e/tonne]
def steel_grade_add_on(grade):
    if grade == "S235":
        return 0.0
    elif grade == "S355":
        return 35.0
    else:
        return 35.0             # If plate material not S235 or S355 highest grade-add on used


# Thickness add-on [e/tonne]
# Thickness t in [mm]
def thickness_add_on(t):
    if 5.0 <= t < 6.0:
        return 140.0                    # [e/tonne]
    elif 6.0 <= t < 7.0:
        return 82.0
    elif 7.0 <= t < 8.0:
        return 35.0
    elif 8.0 <= t < 10.0:
        return 23.0
    elif 10.0 <= t < 12.0:
        return 12.0
    elif 12.0 <= t < 15.0:
        return 0.0
    elif 15.0 <= t < 20.0:
        return 0.0
    elif 20.0 <= t < 40.0:
        return 12.0
    elif 40.0 <= t < 50.0:
        return 12.0
    elif 50.0 <= t < 60.0:
        return 47.0
    elif 60.0 <= t < 80.0:
        return 58.0
    else:
        return 140.0                  # If thickness not in defined range


# Quantity add-on
# Mass in [kg]
def quantity_add_on(mass):
    if mass < 5000:
        return 64.0                   # [-]
    elif mass < 10000:
        return 34.0
    elif mass < 15000:
        return 8.0
    else:
        return 0.0


# Quantity per thickness add-on
# Mass in [kg]
def quantity_per_thicknsee_add_on(mass):
    if mass < 2000:
        return 90.0
    elif mass < 3000:
        return 90.0
    elif mass < 5000:
        return 33.0
    else:
        return 0.0


# Ultrasonic inspection add-on (acc. EN 10160)
# Quality classes for flat product body (S0, S1, S2, S3) and and edges (E0, E1, E2, E3, E4)
def inspection_add_on(S, E):
    if S == "S0" and E == "E0":
        return 44
    elif  S == "S1" and E == "E1":
        return 48
    elif  S == "S2" and E == "E2":
        return 69
    elif  S == "S3" and E == "E3":
        return 73
    elif  S == "S1" and E == "E2":
        return 76
    else:
        return 0


# Unit prices of profiles [e/kg]
# Hot rolled
def profile_price(profile, grade):
    if profile == "IPE" or profile == "HEA":
        if grade == "S235":
            return 1.5              # [e/kg]
        elif grade == "S355":
            return 1.6              # [e/kg]
        else:
            print("Unit price for grade " + grade + " not defined! Grade S355 unit price used!")
            return 1.6              # [e/kg]
    elif profile == "RHS":
        if grade == "S355":
            return 1.88
        else:
            print("Unit price for grade " + grade + " not defined! Grade S355 unit price used!")
            return 1.88  # [e/kg]
    else:
        print("Given profile " + profile + " not defined! Possible profiles IPE, HEA or RHS!")


from metku.eurocodes.gen1.en1993.en1993_1_8.bolt_cost_data import bolt_unit_cost_part_thread, bolt_unit_cost_full_thread  # noqa: E402,F401

# Unit price of nut, DIN 934-8/10
# Nut hot dip galvanised
# Table values {nominal_bolt_size [mm], unit_price [e/pcs]}
nut_unit_cost = {12: 0.10, 16: 0.27, 20: 0.54, 24: 0.98, 30: 2.13, 36: 4.45}

# Unit price of washer, DIN 7989
# Washer hot dip galvanised
# Table values {nominal_bolt_size [mm], unit_price [e/pcs]}
washer_unit_cost = {12: 0.30, 16: 0.46, 20: 0.65, 24: 0.82, 30: 1.41, 36: 1.76}

# Unit rate of drill bit
# A530 HSS TiN 4xd
# Haapio, table 8
drill_bit_unit_rate = {14: 0.09, 18: 0.14, 22: 0.16, 26: 0.26, 32: 0.37}

# Cost factors used in cost functions by Diaz et al.
Diaz = {'rho':      7820,        # Steel mass density [kg/m^3]
        'f_c':      1.03,        # Cutting factor that increases labor [-]
        'f_w':      1.4,         # Welding factor that increases labor [-]
        'k_c':      0.307,       # Unit cost of for cutting [e(min]
        'k_c_m_o':  0.0016,      # Unit cost of oxygen [e/l]
        'k_c_m_p':  0.0020,      # Unit cost of propane [e/l]
        'k_h':      0.323,       # Unit cost for hole forming [e/min]
        'k_p':      0.43,        # Unit cost for painting [e/min]
        'k_p_mt':   3.8,         # Unit cost of paint [e/l]
        'k_s':      0.4,         # Unit cost of steel [e/kg]
        'k_w':      0.123,       # Unit cost for welding [e/min]
        'k_w_mt':   1.4,         # Unit cost of weld [e/kg]
        'M_p':      0.15,        # Paint consumption [l/m^2]
        'T_c_ex':   2.0,         # Additional cutting time [min]
        't_ex':     1.4,         # Additional drilling path [cm]
        'T_h_ex':   11.9,        # Additional hole forming time [min]
        'T_p':      7.0,         # Time consumption for painting [min/m^2]
        'T_w_ex':   0.3}         # Additional welding time [min]
