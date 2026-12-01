"""EN 1993 (gen1) design-code provider for steel sections.

Implements :class:`metku.sections.design_codes.SteelSectionCode` by collecting the
EN 1993-1-1 / 1-5 rules and constants that steel sections need. Sections look this
module up through ``metku.sections.design_codes`` instead of importing it.
Any other EN 1993-1-1 attribute is forwarded for backwards compatibility.
"""

from __future__ import annotations

from typing import Any

from metku.eurocodes.gen1.en1993 import en1993_1_1
from metku.eurocodes.gen1.en1993.constants import E, G, NU, density, gammaM0
from metku.eurocodes.gen1.en1993.en1993_1_1 import (
    CHS_class,
    buckling_curve,
    buckling_reduction_factor,
    internal_part_comp_bend,
    internal_part_in_bending,
    internal_part_in_compression,
    outstand_part_in_compression,
)
from metku.eurocodes.gen1.en1993.en1993_1_5 import (
    buckling_factor_internal,
    buckling_factor_outstand,
    effective_width_internal,
    lambda_p,
    reduction_factor_internal,
    reduction_factor_outstand,
    shear_buckling_flanges,
    shear_buckling_reduction_factor,
    shear_buckling_slenderness,
    shear_buckling_web,
    shear_eta,
    tau_crit,
    transverse_force_resistance,
)

__all__ = [
    "CHS_class",
    "E",
    "G",
    "NU",
    "buckling_curve",
    "buckling_factor_internal",
    "buckling_factor_outstand",
    "buckling_reduction_factor",
    "density",
    "effective_width_internal",
    "gammaM0",
    "internal_part_comp_bend",
    "internal_part_in_bending",
    "internal_part_in_compression",
    "lambda_p",
    "outstand_part_in_compression",
    "reduction_factor_internal",
    "reduction_factor_outstand",
    "shear_buckling_flanges",
    "shear_buckling_reduction_factor",
    "shear_buckling_slenderness",
    "shear_buckling_web",
    "shear_eta",
    "tau_crit",
    "transverse_force_resistance",
]


def __getattr__(name: str) -> Any:
    return getattr(en1993_1_1, name)
