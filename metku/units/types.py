"""Annotated Pydantic types for dimensional fields.

Input: a pint Quantity, a string like ``'250 kN'`` or a bare number
(interpreted in SI, or in the input unit of a ``unit_system`` passed through
the Pydantic validation context). Stored value: plain SI ``float``.
Output (JSON): a string like ``'250000.0 N'``; with a ``unit_system`` in the
serialization context, a string in that system's display unit.
"""

from __future__ import annotations

from typing import Annotated, Any

from pydantic import BeforeValidator, PlainSerializer, SerializationInfo, ValidationInfo

from metku.units.registry import UnitError, get_kind, to_si
from metku.units.system import UnitSystem


def _context_system(ctx: Any) -> UnitSystem | None:
    if isinstance(ctx, dict):
        us = ctx.get("unit_system")
        if isinstance(us, UnitSystem):
            return us
    return None


def _make(kind: str) -> Any:
    k = get_kind(kind)

    def validate(value: Any, info: ValidationInfo) -> float:
        try:
            us = _context_system(info.context)
            return us.parse(value, kind) if us else to_si(value, kind)
        except UnitError as exc:
            raise ValueError(str(exc)) from None

    def serialize(value: float, info: SerializationInfo) -> str:
        us = _context_system(info.context)
        if us is None:
            return f"{value!r} {k.si_unit}"
        return f"{us.to_display(value, kind)!r} {us.unit_for(kind)}"

    return Annotated[
        float,
        BeforeValidator(validate, json_schema_input_type=float | str),
        PlainSerializer(serialize, return_type=str, when_used="json"),
    ]


Length = _make("length")
Area = _make("area")
Force = _make("force")
Moment = _make("moment")
Stress = _make("stress")
LineLoad = _make("line_load")
Pressure = _make("pressure")
Mass = _make("mass")
Angle = _make("angle")
