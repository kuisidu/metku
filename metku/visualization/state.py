"""State of the viewer controls and its validation against the viewer data."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

_SCALES = ("deflection_scale", "diagram_scale", "section_scale")
_FLAGS = ("show_deflection", "show_reactions", "show_loads", "show_sections", "show_diagram",
          "show_values")  # fmt: skip


@dataclass(slots=True)
class ResultViewState:
    """Control state. ``None`` scales mean auto-fit, ``None`` case the first one."""

    case: str | None = None
    show_deflection: bool = True
    deflection_scale: float | None = None
    show_reactions: bool = False
    show_loads: bool = True
    show_sections: bool = False
    section_scale: float | None = None
    component: str | None = None
    show_diagram: bool = True
    show_values: bool = True
    diagram_scale: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return {f: getattr(self, f) for f in self.__slots__}

    def resolve(self, data: Mapping[str, Any]) -> dict[str, Any]:
        """Validated state with the case chosen and auto-fit scales filled in."""
        ids = [c["id"] for c in data["cases"]]
        if not ids:
            raise ValueError("the model has no solved load cases")
        case = ids[0] if self.case is None else str(self.case)
        if case not in ids:
            raise ValueError(f"unknown load case {case!r}; available: {ids}")
        comp = self.component
        if comp is not None and comp not in data["components"]:
            raise ValueError(f"unknown component {comp!r}; available: {list(data['components'])}")
        for name in _SCALES:
            value = getattr(self, name)
            if value is not None and not (np.isfinite(value) and value >= 0):
                raise ValueError(f"{name} must be a non-negative finite number or None")
        fit = data["fit"][case]
        auto = {
            "deflection_scale": fit["deflection"],
            "diagram_scale": fit["diagram"][comp] if comp else 1.0,
            "section_scale": data["section_fit"],
        }
        out = self.to_dict()
        out["case"] = case
        for name in _SCALES:
            out[name] = auto[name] if getattr(self, name) is None else float(getattr(self, name))
        for name in _FLAGS:
            out[name] = bool(out[name])
        return out
