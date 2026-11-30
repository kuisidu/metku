"""Eurocode generation (edition) identifier.

Lives outside ``metku.eurocodes`` so that sections, members and other domain
packages can declare their edition without importing the code implementations.
``metku.eurocodes.common.edition`` re-exports it.
"""

from __future__ import annotations

from enum import StrEnum


class EurocodeGen(StrEnum):
    """Generation of the Eurocode suite."""

    GEN1 = "gen1"
    GEN2 = "gen2"
