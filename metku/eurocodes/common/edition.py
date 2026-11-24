"""Eurocode generation (edition) identifiers and edition-consistency checks.

The metku library implements two generations of the Eurocodes:

* ``GEN1`` - first generation (EN 199x-x-x:2002..2006 editions, incl. corrigenda).
* ``GEN2`` - second generation (2022 and later editions).

The two generations are *not* interchangeable. No edition is ever assumed by
the library: callers must always name the edition explicitly.
"""

from __future__ import annotations

from enum import StrEnum
from typing import Any


class EurocodeGen(StrEnum):
    """Generation of the Eurocode suite."""

    GEN1 = "gen1"
    GEN2 = "gen2"


class EditionMismatchError(ValueError):
    """Raised when objects of different Eurocode generations are combined."""


def edition_of(obj: Any) -> EurocodeGen:
    """Return the ``code_edition`` attribute of ``obj``.

    Raises
    ------
    AttributeError
        If the object does not declare a ``code_edition``.
    """
    edition = getattr(obj, "code_edition", None)
    if not isinstance(edition, EurocodeGen):
        raise AttributeError(
            f"{type(obj).__name__} does not declare a Eurocode 'code_edition'."
        )
    return edition


def require_same_edition(edition: EurocodeGen, *objects: Any, context: str = "") -> None:
    """Check that every object declares the same ``code_edition`` as ``edition``.

    Objects without a ``code_edition`` attribute are ignored (they are edition
    agnostic, e.g. plain geometry).

    Raises
    ------
    EditionMismatchError
        If any object belongs to a different generation.
    """
    edition = EurocodeGen(edition)
    for obj in objects:
        other = getattr(obj, "code_edition", None)
        if isinstance(other, EurocodeGen) and other is not edition:
            where = f" ({context})" if context else ""
            raise EditionMismatchError(
                f"Cannot mix Eurocode generations{where}: expected {edition.value}, "
                f"but {type(obj).__name__} is {other.value}."
            )
