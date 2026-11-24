"""National Annex parameters for the first-generation Eurocodes.

``FI`` holds the Finnish values that were previously hard-coded in the
``constants`` modules of the gen1 sub-packages.
"""

from metku.eurocodes.common.edition import EurocodeGen
from metku.eurocodes.common.national_annex import NationalAnnex

FI = NationalAnnex(
    edition=EurocodeGen.GEN1,
    country="FI",
    gammaM0=1.0,
    gammaM1=1.0,
    gammaM2=1.25,
    gammaM5=1.0,
    gammaMfi=1.0,
    gammaC=1.5,
    gammaS=1.15,
    alpha_cc=0.85,
    gammaV=1.25,
    gammaM_st=1.3,
    gammaM_glt=1.25,
    gammaM_lvl=1.2,
    gammaM_other=1.3,
    k_m=0.7,
)

NATIONAL_ANNEXES: dict[str, NationalAnnex] = {"FI": FI}


def get_national_annex(country: str) -> NationalAnnex:
    """Return the gen1 National Annex of ``country`` (ISO code)."""
    try:
        return NATIONAL_ANNEXES[country.upper()]
    except KeyError:
        raise ValueError(
            f"No gen1 National Annex for {country!r}; available: {', '.join(NATIONAL_ANNEXES)}"
        ) from None
