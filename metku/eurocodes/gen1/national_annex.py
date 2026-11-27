"""National Annex parameters for the first-generation Eurocodes.

``FI`` holds the Finnish values that were previously hard-coded in the
``constants`` modules of the gen1 sub-packages.
"""

from metku.eurocodes.common.edition import EurocodeGen
from metku.eurocodes.common.national_annex import NationalAnnex

# Status of each value is tracked in metku/eurocodes/README.md (verified / unverified).
# Source "TR2019" = Finnish NA, Ter?srakenteet 2019 (steel structures), read by a human.
# gammaM1 = 1.0 holds only if the buckling curves are chosen per NA 6.3.4(1) / Table 2
# (S460 rolled I-profiles use a better curve than EN 1993-1-1 Table 6.2); not applied here.
# gammaM2 = 1.25 for welds requires weld quality class >= C (EN ISO 5817) and no open pipe
# cavity in the effective weld length.
FI = NationalAnnex(
    edition=EurocodeGen.GEN1,
    country="FI",
    gammaM0=1.0,  # TR2019 verified
    gammaM1=1.0,  # TR2019 verified (conditional, see above)
    gammaM2=1.25,  # TR2019 verified (EN 1993-1-8 2.2(2))
    gammaM5=1.0,  # unverified
    gammaMfi=1.0,  # unverified (fire factor; not given in TR2019)
    gammaC=1.5,
    gammaS=1.15,
    alpha_cc=0.85,
    gammaV=1.25,
    gammaM_st=1.3,
    gammaM_glt=1.25,
    gammaM_lvl=1.2,
    gammaM_other=1.3,
    k_m=0.7,
    # TR2019 verified: EN 1993-1-1 6.3.2.3(1)-(2)
    lambda_LT0_rolled=0.4,
    beta_LT_rolled=0.75,
    lambda_LT0_welded=0.2,
    beta_LT_welded=1.0,
    f_kc=1.0,
    # TR2019 verified: EN 1993-1-8 3.4.2(1)
    preload_factor=0.7,
    # TR2019 verified: accidental design situations
    gammaM2_accidental=1.1,
    weld_quality_class_min="C",
    # Source "EK5L2020" = Eurokoodi 5 lyhennetty suunnitteluohje 2020 (Puuinfo), Table 2.7;
    # verified by a human. gammaM_st/glt/lvl/other above are also confirmed by it:
    # sawn/round 1.3, glulam/CLT 1.25, LVL/plywood/OSB 1.2, other panels 1.3.
    gammaM_connections=1.3,  # EK5L2020 verified
    gammaM_accidental_timber=1.0,  # EK5L2020 verified
    gammaM_fi_timber=1.0,  # EK5L2020 verified
    # k_m = 0.7 for rectangular sawn timber, glulam and LVL; 1.0 for other sections (EK5L2020)
    k_m_other=1.0,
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
