"""Drawing primitives shared by all layers, in 2D and 3D alike (plain data, no plotly import)."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np


def make_trace(dim: int, coords: Sequence[Sequence[Any]], **kw: Any) -> dict[str, Any]:
    """A plotly scatter / scatter3d trace dict with the given coordinate lists."""
    t: dict[str, Any] = {"type": "scatter" if dim == 2 else "scatter3d"}
    t.update(zip("xyz", coords, strict=False))
    t.update(kw)
    return t


def empty_coords(dim: int) -> list[list[Any]]:
    return [[] for _ in range(dim)]


class Lines:
    """Polyline segments separated by None."""

    def __init__(self, dim: int):
        self.dim = dim
        self.c = empty_coords(dim)

    def segment(self, *points: Sequence[float]) -> None:
        for p in points:
            for k in range(self.dim):
                self.c[k].append(float(p[k]))
        for k in range(self.dim):
            self.c[k].append(None)

    def trace(self, **kw: Any) -> dict[str, Any]:
        return make_trace(self.dim, self.c, **kw)


class Points:
    """Anchor points with one text each (labels, hover texts)."""

    def __init__(self, dim: int):
        self.dim = dim
        self.c = empty_coords(dim)
        self.text: list[str] = []

    def add(self, p: Sequence[float], text: str) -> None:
        for k in range(self.dim):
            self.c[k].append(float(p[k]))
        self.text.append(text)

    def trace(self, **kw: Any) -> dict[str, Any]:
        return make_trace(self.dim, self.c, text=self.text, **kw)


def _perp(d: np.ndarray) -> np.ndarray:
    """Unit vector perpendicular to the unit vector d (2D: rotated 90 degrees)."""
    if len(d) == 2:
        return np.array([-d[1], d[0]])
    ref = np.zeros(3)
    ref[int(np.argmin(np.abs(d)))] = 1.0
    p = np.cross(d, ref)
    return p / np.linalg.norm(p)


def _barbs(lines: Lines, tip: np.ndarray, d: np.ndarray, h: float) -> None:
    p = _perp(d)
    for s in (1.0, -1.0):
        lines.segment(tip, tip - h * d + s * 0.4 * h * p)


def arrow(lines: Lines, tail: np.ndarray, head: np.ndarray) -> None:
    v = head - tail
    length = float(np.linalg.norm(v))
    if length > 0:
        lines.segment(tail, head)
        _barbs(lines, head, v / length, 0.25 * length)


def arc(lines: Lines, centre: np.ndarray, axis: int, sign: float, r: float) -> np.ndarray:
    """Three-quarter circle about ``axis`` (right-hand rule for sign > 0) with an arrowhead.

    Returns the start point of the arc (where its label goes)."""
    i, j = {0: (1, 2), 1: (2, 0), 2: (0, 1)}[axis]
    n = 20
    pts = []
    for k in range(n + 1):
        t = sign * k * 1.5 * np.pi / n
        p = np.array(centre, dtype=float)
        p[i] += r * np.cos(t)
        p[j] += r * np.sin(t)
        pts.append(p)
    lines.segment(*pts)
    d = pts[-1] - pts[-2]
    _barbs(lines, pts[-1], d / np.linalg.norm(d), 0.35 * r)
    return pts[0]
