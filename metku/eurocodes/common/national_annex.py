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

    # EN 1993-1-1 6.3.2.3 (lateral-torsional buckling, specific case), nationally determined
    # (Finnish NA: Ter?srakenteet 2019). "rolled": rolled doubly symmetric constant-section
    # I/H and hot-rolled/cold-formed hollow sections; "welded": welded constant-section I.
    lambda_LT0_rolled: float = 0.4
    beta_LT_rolled: float = 0.75
    lambda_LT0_welded: float = 0.2
    beta_LT_welded: float = 1.0
    # Modification factor f (kc) of 6.3.2.3(2)
    f_kc: float = 1.0

    # EN 1993-1-8 3.4.2(1): preload F_p,C = preload_factor * fub * As
    preload_factor: float = 0.7

    # Accidental (non-fire) design situations: gammaM2 replaces the normal value
    gammaM2_accidental: float = 1.1

    # gammaM2 = 1.25 for welds requires at least this weld quality class (EN ISO 5817);
    # documentation only, not enforced by the code.
    weld_quality_class_min: str = ""

    # EN 1995-1-1 Table 2.3 additional partial factors: connections, accidental
    # combinations and fire (gammaM,fi). Defaults mirror the Finnish values.
    gammaM_connections: float = 1.3
    gammaM_accidental_timber: float = 1.0
    gammaM_fi_timber: float = 1.0
    # k_m (6.1.6) for cross-sections other than rectangular sawn timber/glulam/LVL
    k_m_other: float = 1.0
