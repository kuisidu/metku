"""Registry resolving (edition, part) to the implementing module.

This is the only place where design code should obtain a Eurocode module
dynamically. There is no default edition: ``edition`` is always required.
"""

from __future__ import annotations

from importlib import import_module
from types import ModuleType

from metku.eurocodes.common.edition import EurocodeGen

_PARTS: dict[str, str] = {
    "en1991-1-4": "en1991.en1991_1_4",
    "en1992-1-1": "en1992.en1992_1_1",
    "en1993-constants": "en1993.constants",
    "en1995-constants": "en1995.constants",
    "en1993-1-1": "en1993.en1993_1_1",
    "en1993-1-2": "en1993.en1993_1_2",
    "en1993-1-3": "en1993.en1993_1_3.en1993_1_3",
    "en1993-1-5": "en1993.en1993_1_5",
    "en1993-1-8": "en1993.en1993_1_8.en1993_1_8",
    "en1994-1-1": "en1994.en1994_1_1",
    "en1995-1-1": "en1995.en1995_1_1",
    "en1995-1-2": "en1995.en1995_1_2",
}


def available_parts() -> tuple[str, ...]:
    """Return the part keys understood by :func:`get_code`."""
    return tuple(_PARTS)


def get_code(edition: EurocodeGen, part: str) -> ModuleType:
    """Return the module implementing ``part`` in the given ``edition``.

    Parameters
    ----------
    edition : EurocodeGen
        Required. Plain strings ("gen1", "gen2") are accepted and validated.
    part : str
        Part key such as ``"en1993-1-1"`` (see :func:`available_parts`).

    Raises
    ------
    ValueError
        Unknown edition or part.
    NotImplementedError
        The part is a gen2 skeleton or has no implementation yet.
    """
    edition = EurocodeGen(edition)
    key = part.lower()
    if key not in _PARTS:
        raise ValueError(f"Unknown Eurocode part {part!r}; known: {', '.join(_PARTS)}")
    module = import_module(f"metku.eurocodes.{edition.value}.{_PARTS[key]}")
    if getattr(module, "IMPLEMENTED", True) is False:
        raise NotImplementedError(
            f"{part} is not implemented for Eurocode {edition.value} yet."
        )
    return module
