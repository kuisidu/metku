"""Pint registry and conversion helpers.

Internally metku uses plain floats in SI base units (N, m, Pa, kg, rad).
Pint is only used at the public API boundary, i.e. in this package.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

import pint

# Accept engineering shorthand such as "N/mm2" or "m3"; "1e2" stays untouched.
_UNIT_POWER = re.compile(r"(?<![\d.])([A-Za-z]+)([23])\b")

ureg: pint.UnitRegistry[Any] = pint.UnitRegistry()
Quantity = ureg.Quantity


class UnitError(ValueError):
    """Raised for unparsable values, unknown units or dimension mismatches."""


@dataclass(frozen=True, slots=True)
class Kind:
    """A physical quantity kind with its SI-base internal unit."""

    name: str
    si_unit: str
    example_input: str


KINDS: dict[str, Kind] = {
    k.name: k
    for k in (
        Kind("length", "m", "250 mm"),
        Kind("area", "m**2", "1200 mm**2"),
        Kind("force", "N", "250 kN"),
        Kind("moment", "N*m", "120 kN*m"),
        Kind("stress", "Pa", "355 MPa"),
        Kind("line_load", "N/m", "5 kN/m"),
        Kind("pressure", "Pa", "1.5 kN/m**2"),
        Kind("mass", "kg", "75 kg"),
        Kind("angle", "rad", "30 deg"),
    )
}


def get_kind(kind: str) -> Kind:
    try:
        return KINDS[kind]
    except KeyError:
        raise UnitError(
            f"Unknown quantity kind {kind!r}. Known kinds: {', '.join(sorted(KINDS))}."
        ) from None


def _hint(k: Kind) -> str:
    return f"Expected a {k.name}, e.g. {k.example_input!r} (internal unit: {k.si_unit})."


def _factor(unit: str, k: Kind) -> float:
    try:
        return float(ureg.Quantity(1.0, unit).to(k.si_unit).magnitude)
    except pint.DimensionalityError:
        raise UnitError(f"Unit {unit!r} is not a unit of {k.name}. " + _hint(k)) from None
    except Exception as exc:
        raise UnitError(f"Unknown unit {unit!r}: {exc}. " + _hint(k)) from None


def to_si(value: Any, kind: str, *, input_unit: str | None = None) -> float:
    """Convert ``value`` to an SI-base float of the given kind.

    ``value`` may be a pint Quantity, a string such as ``'250 kN'`` or a bare
    number, which is interpreted in ``input_unit`` (default: the SI unit).
    """
    k = get_kind(kind)
    if isinstance(value, bool):
        raise UnitError(f"Invalid {k.name} {value!r}. " + _hint(k))
    if isinstance(value, (int, float)):
        factor = 1.0 if input_unit is None else _factor(input_unit, k)
        return float(value) * factor
    if isinstance(value, str):
        text = _UNIT_POWER.sub(r"\1**\2", value.strip())
        try:
            q = ureg.Quantity(text)
        except Exception as exc:
            raise UnitError(f"Cannot parse {value!r} as a {k.name}: {exc}. " + _hint(k)) from None
        if q.unitless:
            if input_unit is not None:
                try:
                    return float(text) * _factor(input_unit, k)
                except ValueError:
                    pass
            raise UnitError(f"{value!r} has no unit. " + _hint(k))
    elif isinstance(value, ureg.Quantity):
        q = value
    else:
        raise UnitError(f"Unsupported type {type(value).__name__} for {k.name}. " + _hint(k))
    try:
        return float(q.to(k.si_unit).magnitude)
    except pint.DimensionalityError:
        raise UnitError(
            f"{value!r} has dimension [{q.dimensionality}] but a {k.name} is required. " + _hint(k)
        ) from None


def from_si(value: float, kind: str, unit: str | None = None) -> float:
    """Convert an SI-base float to ``unit`` (default: the SI unit)."""
    k = get_kind(kind)
    if unit is None:
        return value
    return value / _factor(unit, k)


def to_quantity(value: float, kind: str, unit: str | None = None) -> Any:
    """Wrap an SI-base float as a pint Quantity (optionally in ``unit``)."""
    k = get_kind(kind)
    q = ureg.Quantity(value, k.si_unit)
    return q if unit is None else q.to(unit)
