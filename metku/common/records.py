"""Calculation records: traceable, serialisable results of design checks.

A record holds what is needed to follow a check by hand: the quantity and symbol, the formula and
clause, the inputs and intermediate values with units, the result, the utilisation against an
action effect (if one was given), the Eurocode edition and National Annex, and a validation status.
Records are plain data (no dependency on other metku packages); unit strings are pint-parsable
(``"mm**2"``, ``"N*mm"``, ``"MPa"``; ``""`` = dimensionless).

``validation_status`` starts as ``"unverified"``. Only a human reviewer changes it (WP-20); code
never marks a check verified.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Any

UNVERIFIED = "unverified"


@dataclass(frozen=True, slots=True)
class CalcInput:
    """A named value with its unit (an input or an intermediate result)."""

    name: str
    value: float
    unit: str = ""
    description: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "value": self.value,
            "unit": self.unit,
            "description": self.description,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> CalcInput:
        return cls(data["name"], data["value"], data.get("unit", ""), data.get("description", ""))


@dataclass(slots=True)
class CalculationRecord:
    """One design check: inputs -> formula -> result (and utilisation)."""

    quantity: str
    symbol: str
    result: float
    unit: str
    formula: str
    clause: str
    inputs: list[CalcInput] = field(default_factory=list)
    intermediates: list[CalcInput] = field(default_factory=list)
    action: CalcInput | None = None
    utilisation: float | None = None
    edition: str = ""
    annex: str = ""
    validation_status: str = UNVERIFIED
    notes: str = ""

    def __float__(self) -> float:
        return float(self.result)

    def input(self, name: str) -> CalcInput:
        """The input or intermediate value called ``name``."""
        for item in (*self.inputs, *self.intermediates):
            if item.name == name:
                return item
        raise KeyError(name)

    def to_dict(self) -> dict[str, Any]:
        return {
            "quantity": self.quantity,
            "symbol": self.symbol,
            "result": self.result,
            "unit": self.unit,
            "formula": self.formula,
            "clause": self.clause,
            "inputs": [i.to_dict() for i in self.inputs],
            "intermediates": [i.to_dict() for i in self.intermediates],
            "action": None if self.action is None else self.action.to_dict(),
            "utilisation": self.utilisation,
            "edition": self.edition,
            "annex": self.annex,
            "validation_status": self.validation_status,
            "notes": self.notes,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> CalculationRecord:
        action = data.get("action")
        return cls(
            quantity=data["quantity"],
            symbol=data["symbol"],
            result=data["result"],
            unit=data["unit"],
            formula=data["formula"],
            clause=data["clause"],
            inputs=[CalcInput.from_dict(i) for i in data.get("inputs", [])],
            intermediates=[CalcInput.from_dict(i) for i in data.get("intermediates", [])],
            action=None if action is None else CalcInput.from_dict(action),
            utilisation=data.get("utilisation"),
            edition=data.get("edition", ""),
            annex=data.get("annex", ""),
            validation_status=data.get("validation_status", UNVERIFIED),
            notes=data.get("notes", ""),
        )

    def to_json(self, **kwargs: Any) -> str:
        return json.dumps(self.to_dict(), **kwargs)

    @classmethod
    def from_json(cls, text: str) -> CalculationRecord:
        return cls.from_dict(json.loads(text))

    def result_quantity(self) -> Any:
        """The result as a pint Quantity (imports :mod:`metku.units` lazily)."""
        from metku.units import ureg

        return ureg.Quantity(self.result, self.unit or "dimensionless")

    def to_markdown(self) -> str:
        """Human-readable rendering."""

        def row(item: CalcInput) -> str:
            unit = f" {item.unit}" if item.unit else ""
            what = f" ({item.description})" if item.description else ""
            return f"- {item.name} = {item.value:.6g}{unit}{what}"

        unit = f" {self.unit}" if self.unit else ""
        lines = [f"**{self.quantity}** ({self.symbol}), {self.clause}", "", f"`{self.formula}`", ""]
        if self.inputs:
            lines += ["Inputs:", *map(row, self.inputs), ""]
        if self.intermediates:
            lines += ["Intermediate values:", *map(row, self.intermediates), ""]
        lines.append(f"Result: {self.symbol} = {self.result:.6g}{unit}")
        if self.action is not None and self.utilisation is not None:
            lines.append(
                f"Utilisation: {self.action.name} / {self.symbol} = "
                f"{self.action.value:.6g} / {self.result:.6g} = {self.utilisation:.3f}"
            )
        tail = ", ".join(x for x in (self.edition, self.annex and f"annex {self.annex}") if x)
        lines.append(f"Edition: {tail or '-'}; validation: {self.validation_status}")
        if self.notes:
            lines.append(f"Note: {self.notes}")
        return "\n".join(lines)


def utilisation_of(action: float | None, resistance: float) -> float | None:
    """|action| / resistance, or None without an action."""
    if action is None:
        return None
    return abs(action) / resistance if resistance else float("inf")
