"""User-selectable input/output unit preferences."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any

from metku.units.registry import KINDS, UnitError, from_si, get_kind, to_si


@dataclass(frozen=True, slots=True)
class UnitSystem:
    """Preferred unit per quantity kind, used for bare-number input and display.

    Kinds not listed fall back to their SI-base unit.
    """

    name: str
    units: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        for kind in self.units:
            if kind not in KINDS:
                raise UnitError(
                    f"Unknown quantity kind {kind!r} in unit system {self.name!r}. "
                    f"Known kinds: {', '.join(sorted(KINDS))}."
                )
        for kind, unit in self.units.items():
            from_si(1.0, kind, unit)  # validates the unit

    def unit_for(self, kind: str) -> str:
        return self.units.get(kind, get_kind(kind).si_unit)

    def parse(self, value: Any, kind: str) -> float:
        """To SI float; bare numbers are interpreted in this system's unit."""
        return to_si(value, kind, input_unit=self.unit_for(kind))

    def to_display(self, value: float, kind: str) -> float:
        return from_si(value, kind, self.unit_for(kind))

    def format(self, value: float, kind: str, precision: int = 4) -> str:
        unit = self.unit_for(kind)
        return f"{from_si(value, kind, unit):.{precision}g} {unit}"

    def replace(self, **units: str) -> UnitSystem:
        return UnitSystem(self.name, {**self.units, **units})


SI = UnitSystem("SI")

ENGINEERING = UnitSystem(
    "engineering",
    {
        "length": "mm",
        "area": "mm**2",
        "force": "kN",
        "moment": "kN*m",
        "stress": "MPa",
        "line_load": "kN/m",
        "pressure": "kN/m**2",
        "angle": "deg",
    },
)
