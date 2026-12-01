# -*- coding: utf-8 -*-
# Copyright 2022 Kristo Mela
# This source code is licensed under the MIT license. See LICENSE in the repository root directory.
# Author(s): Kristo Mela

"""
Created on Wed Mar 14 19:11:28 2018

EN 1993-1-1 General rules for steel structures

First generation (EN 1993-1-1:2005+AC:2006). Satisfies
``metku.eurocodes.common.protocols.EN1993Part1_1``.
"""

import math

from metku.common.records import CalcInput, CalculationRecord, utilisation_of
from metku.eurocodes.common.edition import EurocodeGen
from metku.eurocodes.gen1.en1993.constants import gammaM0, gammaM1, gammaM2
from metku.eurocodes.gen1.national_annex import FI as _NA

EDITION = EurocodeGen.GEN1

#                 a0     a    b      c     d
buckling_curve = {"a0": 0.13, "a": 0.21, "b": 0.34, "c": 0.49, "d": 0.76}


def sway_imperfection(h, m):
    """ Global sway imperfection of 5.3.2 """
    phi0 = 1 / 200

    alpha_h = min(max(2 / 3, 2 / math.sqrt(h)), 1.0)
    alpha_m = math.sqrt(0.5 * (1 + 1 / m))

    phi = phi0 * alpha_h * alpha_m

    return phi


def epsilon(fy):
    """ Computes the epsilon required in various design rules 
        input: fy -- yield strength in MPa
    
    """

    e = math.sqrt(235.0 / fy)
    return e


def internal_part_in_bending(r, e):
    """ Classification of internal parts of cross-sections in bending
    
    EN 1993-1-1, Table 5.2, part 1
    r = c/t
    e = epsilon
    """

    # Initialize class
    C = 4

    if r <= 72.0 * e:
        C = 1
    elif r <= 83.0 * e:
        C = 2
    elif r <= 124.0 * e:
        C = 3

    return C


def internal_part_in_compression(r, e):
    """ Classification of internal parts of cross-sections in compression
    
    EN 1993-1-1, Table 5.2, part 1
    r = c/t
    e = epsilon
    
    """

    # If e > 1, it means that e is actually yield strength
    if e > 1.0:
        e = epsilon(e)

    C = 4

    if r <= 33.0 * e:
        C = 1
    elif r <= 38.0 * e:
        C = 2
    elif r <= 42.0 * e:
        C = 3

    return C


def internal_part_comp_bend(r, e, a, p):
    """ Classification of internal parts of cross-sections in compression and bending

    EN 1993-1-1, Table 5.2, part 1
    r = c/t
    e = epsilon
    a = alpha: location of plastic neutral axis
    p = psi: location of elastic neutral axis
    
    """

    # If e > 1, it means that e is actually yield strength
    if e > 1.0:
        e = epsilon(e)

    C = 4

    # Check first for class 1 or 2
    if a == 0:
        C = 1
    elif a > 0.5:
        if r <= 396.0 * e / (13 * a - 1):
            C = 1
        elif r <= 456.0 * e / (13 * a - 1):
            C = 2
    else:
        if r <= 36.0 * e / a:
            C = 1
        elif r <= 41.5 * e / a:
            C = 2

    if C > 2:
        # Check for class 3
        if p > -1:
            if r <= 42.0 * e / (0.67 + 0.33 * p):
                C = 3
        elif r <= 62.0 * e * (1 - p) * math.sqrt(-p):
            C = 3

    return C


def outstand_part_in_compression(r, e):
    """ Classification of outstand parts of cross-sections in compression

    EN 1993-1-1, Table 5.2, part 2
    r = c/t
    e = epsilon
    
    """

    # If e > 1, it means that e is actually yield strength
    if e > 1.0:
        e = epsilon(e)

    C = 4

    if r <= 9.0 * e:
        C = 1
    elif r <= 10.0 * e:
        C = 2
    elif r <= 14.0 * e:
        C = 3

    return C


def CHS_class(r, e):
    """ Classification circular hollow sections
    
    EN 1993-1-1, Table 5.2, part 2
    r = d/t
    e = epsilon
    
    """

    C = 4

    if r <= 50 * e ** 2:
        C = 1
    elif r <= 70 * e ** 2:
        C = 2
    elif r <= 90 * e ** 2:
        C = 3

    return C


def tension_resistance(A, fy):
    """ EN 1993-1-1, Eq. (6.6) 
    """
    NplRd = fy * A / gammaM0
    return NplRd


def net_section_resistance(Anet, fu):
    """ EN 1993-1-1, Eq (6.7)
    """
    NuRd = 0.9 * Anet * fu / gammaM2
    return NuRd


def compression_resistance(A, fy):
    """ EN 1993-1-1, Eq (6.10) and (6.11)
        input:
            A .. gross cross section in class 1, 2, or 3
                 effective cross section in class 4
    """
    NcRd = A * fy / gammaM0
    return NcRd


def bending_resistance(WRd, fy):
    """ EN 1993-1-1, Eqs. (6.13) to (6.15)
        input:
            WRd .. section modulus
                   plastic modulus for class 1 or 2
                   elastic modulus for class 3
                   effective elastic modulus for class 4                   
    """
    McRd = WRd * fy / gammaM0
    return McRd


def shear_resistance(Ashear, fy):
    """ EN 1993-1-1, Eq. (6.18)
        input:
            Ashear .. shear area
    """
    VcRd = Ashear * fy / math.sqrt(3) / gammaM0
    return VcRd


def slenderness(A, fy, Ncr):
    """ Non-dimensional slenderness
        input:
            Ncr .. elastic buckling force
    """
    return math.sqrt(A * fy / Ncr)


def buckling_reduction_factor(slend, imp_factor=buckling_curve["c"]):
    """ Reduction factor for flexural buckling
        EN 1993-1-1, Eq. (6.49)
    """
    p = 0.5 * (1 + imp_factor * (slend - 0.2) + slend ** 2)
    chi = min(1 / (p + math.sqrt(p ** 2 - slend ** 2)), 1.0)

    return chi


def buckling_strength(A, fy, chi):
    """ EN 1993-1-1, Eqs. (6.47) and (6.48)
    """
    NbRd = chi * A * fy / gammaM1
    return NbRd


# def beam_column_utility(NEd,NRd,chi,MyEd,MyRd,ky,MzEd=0.0,MzRd=1.0,chiLT=1.0):
def beam_column_utility(UN, UMy, ky, chiLT=1.0, UMz=0.0):
    """ EN 1993-1-1, Eqs. (6.61) and (6.62) 
        input:
            UN = NEd/NRd/chi
            UMy = MyEd/MyRd
            UMz = MzEd/MzRd
                
    """
    Ut = UN / gammaM1 + ky * UMy / chiLT / gammaM1 + UMz / gammaM1
    return Ut


def kyy(UN, slend, Cmy=1.0, section_class=2):
    """ EN 1993-1-1 Table B.1, "Method B"
    """
    if section_class < 3:
        ky = Cmy * (1 + min(slend - 0.2, 0.8) * UN / gammaM1)
    else:
        ky = Cmy * (1 + min(0.6 * slend, 0.6) * UN / gammaM1)

    return ky


def kzy(ky=0.0, UN=0.0, slend=1.0, CmLT=1.0, section_class=2, susceptible_to_torsion=False):
    """ EN 1993-1-1, Table B.1
    """
    if section_class < 3:
        if susceptible_to_torsion:
            if slend < 0.4:
                kzy = min(0.6 + slend, 1 - 0.1 * slend / (CmLT - 0.25) * UN / gammaM1)
            else:
                kzy = 1 - 0.1 * min(slend, 1) / (CmLT - 0.25) * UN / gammaM1
        else:
            kzy = 0.6 * ky
    else:
        if susceptible_to_torsion:
            kzy = 1 - 0.05 * min(slend, 1) / (CmLT - 0.25) * UN / gammaM1
        else:
            kzy = 0.8 * ky

    return kzy


def kzz(UN, slend, Cmz, section_class=2, profile="hollow"):
    """ EN 1993-1-1 Table B.1
    """
    if section_class < 3:
        if profile == "hollow":
            kz = Cmz * (1 + min(slend - 0.2, 0.8) * UN / gammaM1)
        else:
            kz = Cmz * (1 + min(2 * slend - 0.6, 1.4) * UN / gammaM1)
    else:
        kz = Cmz * (1 + min(0.6 * slend, 0.6) * UN / gammaM1)

    return kz


def kyz(kz, section_class=2):
    """ EN 1993-1-1 Table B.1 and B.2
    """
    if section_class < 3:
        ky = 0.6 * kz
    else:
        ky = kz
    return ky


def equivalent_moment_factor(Mend, Mspan=None, load="uniform"):
    """ EN 1993-1-1, Table B.3
        input:
            Mend .. M[0] .. moment at end 1
                 M[1] .. moment at end 2
            Mspan .. moment at mid-span
                 
            load .. "uniform" or "point"
    """

    def psi(Mend):
        # Ratio of smaller end moment and larger end moment
        if abs(Mend[1]) > 1e-6:
            r = Mend[0] / Mend[1]
        else:
            # If one of the end moments is zero, the ratio is automatically
            # zero, too.
            r = 0

        if abs(r) > 1.0:
            r = 1 / r

        return r

    if Mspan is None:
        # If no midspan moment is given, assume that the moment
        # distribution is linear.
        p = psi(Mend)

        # For linear distribution, the Cm factor is not dependent on
        # loading type.
        Cm = max(0.6 + 0.4 * p, 0.4)
    else:
        p = psi(Mend)
        # Mid-span-moment is given. Now the task is to determine
        # the shape of the bending moment diagram based on the
        # three moment values.
        if abs(Mspan - 0.5 * sum(Mend)) < 1e-6:
            # Linear distribution            
            Cm = max(0.6 + 0.4 * p, 0.4)
        else:
            # Nonlinear distribution

            if abs(Mend[0]) > abs(Mend[1]):
                Mh = Mend[0]
            else:
                Mh = Mend[1]

            if abs(Mh) < 1e-6:
                # Both end moments are zero in this case
                alpha = 0
            else:
                alpha = Mspan / Mh

            if abs(alpha) > 1.0 or alpha == 0:
                # Moment in the span is larger than the maximum end moment
                if abs(alpha) > 1.0:
                    alpha = 1 / alpha

                if alpha >= 0:
                    if load == "uniform":
                        Cm = 0.95 + 0.05 * alpha
                    else:
                        Cm = 0.90 + 0.1 * alpha
                else:
                    if p >= 0:
                        if load == "uniform":
                            Cm = 0.95 + 0.05 * alpha
                        else:
                            Cm = 0.90 + 0.1 * alpha
                    else:
                        if load == "uniform":
                            Cm = 0.95 + 0.05 * alpha * (1 + 2 * p)
                        else:
                            Cm = 0.90 + 0.1 * alpha * (1 + 2 * p)
            else:
                # Moment in span is smaller than the maximum end moment
                if alpha >= 0:
                    Cm = max(0.2 + 0.8 * alpha, 0.4)
                else:
                    if p >= 0:
                        if load == "uniform":
                            Cm = max(0.1 - 0.8 * alpha, 0.4)
                        else:
                            Cm = max(-0.8 * alpha, 0.4)
                    else:
                        if load == "uniform":
                            Cm = max(0.1 * (1 - p) - 0.8 * alpha, 0.4)
                        else:
                            Cm = max(0.2 * (-p) - 0.8 * alpha, 0.4)

    return Cm


# ----------------------------------------------------------------------------
# Calculation records: the same checks as above, returned with their inputs,
# formula, clause, intermediate values and (optionally) utilisation.
# The numbers come from the plain functions above, so results are identical.
# ----------------------------------------------------------------------------

def _record(quantity, symbol, result, unit, formula, clause, inputs, intermediates=(),
            action=None, notes=""):
    return CalculationRecord(
        quantity=quantity, symbol=symbol, result=result, unit=unit, formula=formula,
        clause=f"EN 1993-1-1, {clause}", inputs=list(inputs), intermediates=list(intermediates),
        action=action, utilisation=None if action is None else utilisation_of(action.value, result),
        edition=EDITION.value, annex=_NA.country, notes=notes)


def tension_resistance_record(A, fy, NEd=None):
    """ Record of :func:`tension_resistance`; ``NEd`` [N] gives the utilisation """
    value = tension_resistance(A, fy)
    return _record(
        "Design plastic resistance of the gross cross-section in tension", "N_pl,Rd", value, "N",
        "N_pl,Rd = A * fy / gammaM0", "Eq. (6.6)",
        [CalcInput("A", A, "mm**2", "gross area"), CalcInput("fy", fy, "MPa", "yield strength")],
        [CalcInput("gammaM0", gammaM0, "", "partial factor")],
        None if NEd is None else CalcInput("N_Ed", NEd, "N", "design axial force"))


def compression_resistance_record(A, fy, NEd=None):
    """ Record of :func:`compression_resistance` (class 1-3: gross area, class 4: effective area) """
    value = compression_resistance(A, fy)
    return _record(
        "Design resistance of the cross-section in compression", "N_c,Rd", value, "N",
        "N_c,Rd = A * fy / gammaM0", "Eq. (6.10)",
        [CalcInput("A", A, "mm**2", "gross (class 1-3) or effective (class 4) area"),
         CalcInput("fy", fy, "MPa", "yield strength")],
        [CalcInput("gammaM0", gammaM0, "", "partial factor")],
        None if NEd is None else CalcInput("N_Ed", abs(NEd), "N", "design axial force (compression)"))


def bending_resistance_record(WRd, fy, MEd=None):
    """ Record of :func:`bending_resistance`; ``WRd`` is Wpl (class 1-2), Wel (3) or Weff (4) """
    value = bending_resistance(WRd, fy)
    return _record(
        "Design bending moment resistance of the cross-section", "M_c,Rd", value, "N*mm",
        "M_c,Rd = W * fy / gammaM0", "Eqs. (6.13)-(6.15)",
        [CalcInput("W", WRd, "mm**3", "plastic, elastic or effective section modulus"),
         CalcInput("fy", fy, "MPa", "yield strength")],
        [CalcInput("gammaM0", gammaM0, "", "partial factor")],
        None if MEd is None else CalcInput("M_Ed", abs(MEd), "N*mm", "design bending moment"))


def shear_resistance_record(Ashear, fy, VEd=None):
    """ Record of :func:`shear_resistance` """
    value = shear_resistance(Ashear, fy)
    return _record(
        "Design plastic shear resistance of the cross-section", "V_c,Rd", value, "N",
        "V_c,Rd = A_v * (fy / sqrt(3)) / gammaM0", "Eq. (6.18)",
        [CalcInput("A_v", Ashear, "mm**2", "shear area"), CalcInput("fy", fy, "MPa", "yield strength")],
        [CalcInput("gammaM0", gammaM0, "", "partial factor")],
        None if VEd is None else CalcInput("V_Ed", abs(VEd), "N", "design shear force"))


def slenderness_record(A, fy, Ncr):
    """ Record of :func:`slenderness` (non-dimensional slenderness for flexural buckling) """
    value = slenderness(A, fy, Ncr)
    return _record(
        "Non-dimensional slenderness for flexural buckling", "lambda_bar", value, "",
        "lambda_bar = sqrt(A * fy / N_cr)", "Eq. (6.50)",
        [CalcInput("A", A, "mm**2", "area"), CalcInput("fy", fy, "MPa", "yield strength"),
         CalcInput("N_cr", Ncr, "N", "elastic critical force")],
        [CalcInput("A*fy", A * fy, "N", "squash load")])


def buckling_reduction_factor_record(slend, imp_factor):
    """ Record of :func:`buckling_reduction_factor` with the intermediate Phi """
    value = buckling_reduction_factor(slend, imp_factor)
    phi = 0.5 * (1 + imp_factor * (slend - 0.2) + slend ** 2)
    return _record(
        "Reduction factor for flexural buckling", "chi", value, "",
        "chi = min(1 / (Phi + sqrt(Phi**2 - lambda_bar**2)), 1), "
        "Phi = 0.5 * (1 + alpha * (lambda_bar - 0.2) + lambda_bar**2)", "Eq. (6.49)",
        [CalcInput("lambda_bar", slend, "", "non-dimensional slenderness"),
         CalcInput("alpha", imp_factor, "", "imperfection factor of the buckling curve")],
        [CalcInput("Phi", phi, "")])


def buckling_strength_record(A, fy, chi, NEd=None):
    """ Record of :func:`buckling_strength` """
    value = buckling_strength(A, fy, chi)
    return _record(
        "Design buckling resistance of a compression member", "N_b,Rd", value, "N",
        "N_b,Rd = chi * A * fy / gammaM1", "Eqs. (6.47), (6.48)",
        [CalcInput("A", A, "mm**2", "gross (class 1-3) or effective (class 4) area"),
         CalcInput("fy", fy, "MPa", "yield strength"), CalcInput("chi", chi, "", "reduction factor")],
        [CalcInput("gammaM1", gammaM1, "", "partial factor")],
        None if NEd is None else CalcInput("N_Ed", abs(NEd), "N", "design axial force (compression)"))
