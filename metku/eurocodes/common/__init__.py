"""Shared, edition-independent building blocks of the Eurocode module.

Contains the :class:`EurocodeGen` enum, edition consistency checks, the
Protocols both generations must satisfy, the :class:`NationalAnnex`
dataclass and the :func:`get_code` registry. Nothing here depends on a
specific generation.
"""

from metku.eurocodes.common.edition import (
    EditionMismatchError,
    EurocodeGen,
    edition_of,
    require_same_edition,
)
from metku.eurocodes.common.national_annex import NationalAnnex
from metku.eurocodes.common.protocols import EN1993Part1_1
from metku.eurocodes.common.registry import available_parts, get_code

__all__ = [
    "EditionMismatchError",
    "EN1993Part1_1",
    "EurocodeGen",
    "NationalAnnex",
    "available_parts",
    "edition_of",
    "get_code",
    "require_same_edition",
]
