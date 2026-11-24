"""National Annex parameters for the second-generation Eurocodes - SKELETON.

No gen2 National Annex values are defined yet. Add one
:class:`~metku.eurocodes.common.national_annex.NationalAnnex` per country
(with ``edition=EurocodeGen.GEN2``) to ``NATIONAL_ANNEXES`` when the values
are available from the published annex.
"""

from metku.eurocodes.common.national_annex import NationalAnnex

NATIONAL_ANNEXES: dict[str, NationalAnnex] = {}


def get_national_annex(country: str) -> NationalAnnex:
    """Return the gen2 National Annex of ``country`` (ISO code)."""
    try:
        return NATIONAL_ANNEXES[country.upper()]
    except KeyError:
        raise NotImplementedError(
            f"No gen2 National Annex defined for {country!r} yet."
        ) from None
