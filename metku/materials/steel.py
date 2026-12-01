# -*- coding: utf-8 -*-
#  This source code is licensed under the MIT license. See LICENSE in the repository root directory.
#  Copyright 2022. Metku team
#  All rights reserved.
#  Author(s): Jaakko Huusko
"""Steel materials: one model, one grade table.

:class:`SteelMaterial` is the single source of truth for steel (and stainless steel) properties.
Units: stresses and moduli in MPa, density in kg/m3. The grade table below is the only place
where grade data lives; ``Steel.S355`` etc., ``steel_data.Steel("S355")`` and the section
classes all read it.
"""

from __future__ import annotations

from math import sqrt
from typing import Any

from metku.materials.base import Material

#: grade -> (fy, fu, fy for 40 < t <= 80 mm or None); MPa, nominal values for t <= 40 mm
GRADES: dict[str, tuple[float, float, float | None]] = {
    "S235": (235.0, 360.0, 215.0),
    "S275": (275.0, 430.0, 255.0),
    "S355": (355.0, 510.0, 335.0),
    "S355J2H": (355.0, 510.0, None),
    "S420": (420.0, 520.0, None),
    "S460": (460.0, 540.0, None),
    "S460M": (460.0, 540.0, None),
    "S460Q": (460.0, 570.0, None),
    "B500B": (500.0, 550.0, None),
    "S220GD": (220.0, 300.0, None),
    "S250GD": (250.0, 330.0, None),
    "S280GD": (280.0, 360.0, None),
    "S320GD": (320.0, 390.0, None),
    "S350GD": (350.0, 420.0, None),
    "S355MC": (355.0, 430.0, None),
    "S500": (500.0, 550.0, None),
    "S700": (700.0, 750.0, None),
    "DP1000": (590.0, 980.0, None),
    "HCT980X": (590.0, 980.0, None),
}

#: stainless grade -> product -> (fy, fu); common E (MPa)
STAINLESS_GRADES: dict[str, dict[str, tuple[float, float]]] = {
    "1.4301": {
        "cold_strip": (230.0, 540.0),
        "hot_strip": (210.0, 520.0),
        "hot_plate": (210.0, 520.0),
        "sections": (190.0, 500.0),
    }
}
STAINLESS_E = 200e3
STEEL_E = 210e3
STEEL_NU = 0.3
STEEL_RHO = 7850.0  # kg/m3


def _en1993_1_2() -> Any:
    # Imported lazily: en1993_1_2 depends on the materials package (avoids a circular import)
    import metku.eurocodes.gen1.en1993.en1993_1_2 as en1993_1_2
    return en1993_1_2


class SteelMaterial(Material):
    """Steel material.

    Parameters
    ----------
    fy, fu : float
        Yield and ultimate strength [MPa] (nominal thickness up to 40 mm).
    fy_40 : float, optional
        Yield strength for 40 < t <= 80 mm; defaults to ``fy``.
    nu, E, rho
        Poisson's ratio, Young's modulus [MPa], density [kg/m3].
    name : str, optional
        Grade name (used in ``repr``).
    """

    def __init__(self, fy: float, fu: float, fy_40: float | None = None, nu: float = STEEL_NU,
                 E: float = STEEL_E, rho: float = STEEL_RHO, *, name: str = "") -> None:
        super().__init__(E, rho, nu=nu)
        self.fy = fy
        self.fu = fu
        self.fy_40 = fy if fy_40 is None else fy_40
        self.name = name

    @classmethod
    def from_quantities(cls, fy: Any, fu: Any, fy_40: Any = None, nu: float = STEEL_NU,
                        E: Any = STEEL_E, rho: Any = STEEL_RHO, *, name: str = "") -> SteelMaterial:
        """Create from pint quantities or strings such as ``"355 MPa"``; bare numbers are MPa, kg/m3."""
        from metku.units import to_si

        def mpa(value: Any) -> float:
            return to_si(value, "stress", input_unit="MPa") / 1e6

        def density(value: Any) -> float:
            if isinstance(value, (int, float)):
                return float(value)
            from metku.units import ureg
            q = ureg.Quantity(value) if isinstance(value, str) else value
            return float(q.to("kg/m**3").magnitude)

        return cls(mpa(fy), mpa(fu), None if fy_40 is None else mpa(fy_40), nu, mpa(E),
                   density(rho), name=name)

    @classmethod
    def from_grade(cls, grade: str) -> SteelMaterial:
        """Material of a catalogued carbon steel grade (see :data:`GRADES`)."""
        try:
            fy, fu, fy_40 = GRADES[grade]
        except KeyError:
            raise ValueError(f"Unknown steel grade {grade!r}; available: {', '.join(GRADES)}") from None
        return cls(fy, fu, fy_40, name=grade)

    @classmethod
    def stainless(cls, grade: str = "1.4301", product: str = "sections") -> SteelMaterial:
        """Stainless steel of ``grade`` and ``product`` (see :data:`STAINLESS_GRADES`)."""
        try:
            fy, fu = STAINLESS_GRADES[grade][product]
        except KeyError:
            raise ValueError(f"Unknown stainless steel {grade!r}/{product!r}") from None
        return cls(fy, fu, E=STAINLESS_E, name=grade)

    # -- Material aliases (single storage in the base class)
    @property
    def E(self) -> float:
        return self.young

    @E.setter
    def E(self, value: float) -> None:
        self.young = value

    @property
    def rho(self) -> float:
        """Density [kg/m3]."""
        return self.density

    @rho.setter
    def rho(self, value: float) -> None:
        self.density = value

    @property
    def G(self) -> float:
        """Shear modulus [MPa]."""
        return self.shear_modulus

    def eps(self) -> float:
        """Material factor epsilon = sqrt(235/fy * E/210000) (EN 1993-1-1 Table 5.2; EN 1993-1-4 for stainless)."""
        return sqrt(235.0 / self.fy * self.E / STEEL_E)

    # -- fire (EN 1993-1-2, carbon steel)
    def Etemp(self, t: float) -> float:
        """Young's modulus at temperature ``t`` [C] (EN 1993-1-2)."""
        return _en1993_1_2().EaT(t, self.E)

    def fy_temp(self, t: float) -> float:
        """Yield strength at temperature ``t`` [C] (EN 1993-1-2)."""
        return _en1993_1_2().fyT(t, self.fy)

    def fp_temp(self, t: float) -> float:
        """Proportional limit at temperature ``t`` [C] (EN 1993-1-2)."""
        return _en1993_1_2().fpT(t, self.fy)

    def fu_temp(self, t: float) -> float:
        """Ultimate strength at temperature ``t`` [C] (EN 1993-1-2)."""
        return _en1993_1_2().fuT(t, self.fy_temp(t))

    def stress_temp(self, strain: float, t: float, hardening: bool = False) -> float:
        """Stress at ``strain`` and temperature ``t``, optionally with strain hardening."""
        return _en1993_1_2().stress(strain, t, self.E, self.fy, hardening)

    def _key(self) -> tuple[Any, ...]:
        return (self.fy, self.fu, self.fy_40, self.nu, self.E, self.density)

    def __eq__(self, other: object) -> bool:
        return isinstance(other, SteelMaterial) and self._key() == other._key()

    def __hash__(self) -> int:
        return hash(self._key())

    def __repr__(self) -> str:
        return self.name or f"SteelMaterial(fy={self.fy:g}, fu={self.fu:g}, E={self.E:g})"


class Steel:
    """Catalogued carbon steel grades as ready-made :class:`SteelMaterial` objects.

    ``Steel.S355`` or ``Steel.get("S355")``. Custom steel: create a :class:`SteelMaterial`.
    """

    @staticmethod
    def get(grade: str) -> SteelMaterial:
        return SteelMaterial.from_grade(grade)


for _grade in GRADES:
    setattr(Steel, _grade, SteelMaterial.from_grade(_grade))


class StainlessSteel:
    """Stainless steel (EN 1.4301) products as :class:`SteelMaterial` objects (E = 200 GPa)."""

    EN14301_coldstrip = SteelMaterial.stainless("1.4301", "cold_strip")
    EN14301_hotsrip = SteelMaterial.stainless("1.4301", "hot_strip")
    EN14301_hotplate = SteelMaterial.stainless("1.4301", "hot_plate")
    EN14301_sections = SteelMaterial.stainless("1.4301", "sections")
