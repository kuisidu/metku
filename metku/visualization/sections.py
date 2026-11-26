"""Cross-section outlines for the result viewer (pure geometry, no metku or plotly imports).

``ProfileInfo`` is the narrow description the viewer needs of a profile; ``section_outline`` turns
it into closed rings in the section plane, in mm: ``u`` horizontal (width) and ``v`` vertical
(depth), centred on the centroid. Unknown kinds fall back to a rectangle, or a square of equal area.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field

Ring = list[tuple[float, float]]


@dataclass(frozen=True, slots=True)
class ProfileInfo:
    """What the viewer knows of a profile: label, type, geometry kind, dimensions [mm], area."""

    name: str
    type: str
    kind: str = "generic"  # "I", "RHS", "CHS" or "generic"
    dims: Mapping[str, float] = field(default_factory=dict)
    area: float = 0.0

    @property
    def depth(self) -> float:
        return float(self.dims.get("h", self.dims.get("d", 0.0)))


def _closed(points: Ring) -> Ring:
    return [*points, points[0]]


def _rectangle(width: float, depth: float) -> Ring:
    b, h = width / 2, depth / 2
    return _closed([(-b, -h), (b, -h), (b, h), (-b, h)])


def _i_section(d: Mapping[str, float]) -> list[Ring]:
    b, h, tw, tf = d["b"] / 2, d["h"] / 2, d["tw"] / 2, d["tf"]
    y = h - tf
    return [
        _closed([(-b, -h), (b, -h), (b, -y), (tw, -y), (tw, y), (b, y), (b, h), (-b, h),
                 (-b, y), (-tw, y), (-tw, -y), (-b, -y)])
    ]  # fmt: skip


def _rhs(d: Mapping[str, float]) -> list[Ring]:
    outer = _rectangle(d["b"], d["h"])
    t = d["t"]
    if 2 * t >= min(d["b"], d["h"]):
        return [outer]
    return [outer, _rectangle(d["b"] - 2 * t, d["h"] - 2 * t)]


def _circle(radius: float, n: int = 32) -> Ring:
    return _closed([(radius * math.cos(2 * math.pi * k / n), radius * math.sin(2 * math.pi * k / n))
                    for k in range(n)])  # fmt: skip


def _chs(d: Mapping[str, float]) -> list[Ring]:
    r, t = d["d"] / 2, d["t"]
    return [_circle(r)] if t >= r else [_circle(r), _circle(r - t)]


_KINDS: dict[str, tuple[tuple[str, ...], Callable[[Mapping[str, float]], list[Ring]]]] = {
    "I": (("h", "b", "tw", "tf"), _i_section),
    "RHS": (("h", "b", "t"), _rhs),
    "CHS": (("d", "t"), _chs),
}


def section_outline(info: ProfileInfo) -> list[Ring]:
    """Closed rings (outer first, then holes) of the profile; never empty."""
    entry = _KINDS.get(info.kind)
    if entry is not None:
        keys, make = entry
        if all(info.dims.get(k, 0.0) > 0 for k in keys):
            return make(info.dims)
    h, b = info.dims.get("h", 0.0), info.dims.get("b", 0.0)
    if h > 0 and b > 0:
        return [_rectangle(b, h)]
    side = math.sqrt(info.area) if info.area > 0 else 1.0
    return [_rectangle(side, side)]
