# -*- coding: utf-8 -*-
"""Solver-independent linear elastic material base class."""

from __future__ import annotations


class Material:
    """ Class for material data

        For now, only linear elastic material is included.

        :param E: Young's modulus [MPa]
        :param rho: density [kg / mm^3]
        :param nu: Poisson's ratio
        :param G: shear modulus. If it is not given, it is calculated from
                    E and nu

        :ivar young: Young's modulus [MPa]
        :ivar nu: Poisson's ratio
        :ivar density: density [kg / mm^3]
        :ivar shear_modulus: Shear modulus [MPa]
    """

    def __init__(self, E: float, rho: float, nu: float | None = None,
                 G: float | None = None) -> None:
        self.young = E
        self.nu = nu
        self.density = rho

        if G is None:
            if nu is None:
                raise ValueError("Either G or nu must be given")
            G = 0.5*E/(1+nu)

        self.shear_modulus = G
