"""National Annex parameter objects (Nationally Determined Parameters).

A :class:`NationalAnnex` is bound to exactly one Eurocode generation and one
country. Values differ between generations, so each edition has its own
annex objects (e.g. ``metku.eurocodes.gen1.national_annex.FI``).
"""

from __future__ import annotations

from dataclasses import dataclass

from metku.eurocodes.common.edition import EurocodeGen


@dataclass(frozen=True, slots=True)
class NationalAnnex:
    """Nationally determined parameters for one edition and country.

    Only parameters that are actually used by the code base are listed;
    extend the dataclass when more are needed.
    """

    edition: EurocodeGen
    country: str

    # EN 1993 partial factors
    gammaM0: float
    gammaM1: float
    gammaM2: float
    gammaM5: float
    gammaMfi: float

    # EN 1992 partial factors and alpha_cc (EN 1992-1-1 3.1.6)
    gammaC: float
    gammaS: float
    alpha_cc: float

    # EN 1994 shear stud partial factor
    gammaV: float

    # EN 1995-1-1 partial factors (Table 2.3) and k_m (6.1.6)
    gammaM_st: float
    gammaM_glt: float
    gammaM_lvl: float
    gammaM_other: float
    k_m: float
