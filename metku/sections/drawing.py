"""Uniform section drawing.

Every section describes its shape once, as :class:`OutlinePart` objects (closed rings, outer ring
first, then holes) in the section plane [mm]: ``x`` horizontal, ``y`` vertical, origin at the middle
of the bounding box's depth and on the vertical symmetry axis. :class:`SectionDrawing` turns those
parts into a matplotlib drawing, so all sections share one ``draw`` signature::

    ax = section.draw(ax=None, origin=(0, 0), theta=0.0, *, field=None, show_centroid=False, **style)

``field`` is the hook for stress/strain overlays: later it takes a callable ``(x, y) -> value`` that
:func:`_draw_field` paints over the parts. It is not implemented yet and raises ``NotImplementedError``.

matplotlib is imported only when a drawing is made.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

Ring = list[tuple[float, float]]
Field = Callable[[float, float], float]

_DEFAULT_STYLE: dict[str, dict[str, Any]] = {
    "steel": {"facecolor": "#c9d4e3", "edgecolor": "k", "linewidth": 1.2},
    "concrete": {"facecolor": "#e2e2e2", "edgecolor": "k", "linewidth": 1.0, "hatch": "//"},
    "rebar": {"facecolor": "k", "edgecolor": "k", "linewidth": 0.8},
    "timber": {"facecolor": "#e9d3a8", "edgecolor": "k", "linewidth": 1.2},
}


@dataclass(slots=True)
class OutlinePart:
    """One material part: closed ``rings`` (outer first, then holes), a label and a material kind."""

    rings: list[Ring]
    kind: str = "steel"
    label: str = ""


def rectangle(x0: float, y0: float, x1: float, y1: float) -> Ring:
    """Counter-clockwise rectangle ring."""
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def centred_rectangle(width: float, depth: float, y_centre: float = 0.0) -> Ring:
    return rectangle(-width / 2, y_centre - depth / 2, width / 2, y_centre + depth / 2)


def arc(cx: float, cy: float, r: float, a0: float, a1: float, n: int = 8) -> Ring:
    """Points of a circular arc from angle ``a0`` to ``a1`` [deg], end points included."""
    return [(cx + r * math.cos(math.radians(a0 + (a1 - a0) * k / n)),
             cy + r * math.sin(math.radians(a0 + (a1 - a0) * k / n))) for k in range(n + 1)]


def circle(cx: float, cy: float, r: float, n: int = 48) -> Ring:
    return arc(cx, cy, r, 0.0, 360.0, n)[:-1]


def rounded_rectangle(width: float, depth: float, r: float) -> Ring:
    """Counter-clockwise rectangle centred on the origin with corner radius ``r``."""
    if r <= 0:
        return centred_rectangle(width, depth)
    w, h = width / 2, depth / 2
    return (arc(w - r, -h + r, r, -90, 0) + arc(w - r, h - r, r, 0, 90)
            + arc(-w + r, h - r, r, 90, 180) + arc(-w + r, -h + r, r, 180, 270))


def i_polygon(h: float, bt: float, tt: float, bb: float, tb: float, tw: float, r: float = 0.0) -> Ring:
    """Ring of an I section with root radius ``r``; widths/thicknesses given per flange (top, bottom)."""
    yb, yt = -h / 2 + tb, h / 2 - tt  # inner flange faces
    xw = tw / 2 + r
    pts: Ring = [(-bb / 2, -h / 2), (bb / 2, -h / 2), (bb / 2, yb)]
    if r > 0:
        pts += arc(xw, yb + r, r, -90, -180)
        pts += arc(xw, yt - r, r, 180, 90)
    else:
        pts += [(tw / 2, yb), (tw / 2, yt)]
    pts += [(bt / 2, yt), (bt / 2, h / 2), (-bt / 2, h / 2), (-bt / 2, yt)]
    if r > 0:
        pts += arc(-xw, yt - r, r, 90, 0)
        pts += arc(-xw, yb + r, r, 0, -90)
    else:
        pts += [(-tw / 2, yt), (-tw / 2, yb)]
    pts.append((-bb / 2, yb))
    return pts


def signed_area(ring: Sequence[tuple[float, float]]) -> float:
    return 0.5 * sum(x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(ring, [*ring[1:], ring[0]]))


def transform(ring: Sequence[tuple[float, float]], origin: Sequence[float] = (0.0, 0.0),
              theta: float = 0.0) -> Ring:
    """Rotate ``ring`` by ``theta`` degrees (counter-clockwise) about the origin, then translate."""
    c, s = math.cos(math.radians(theta)), math.sin(math.radians(theta))
    return [(c * x - s * y + origin[0], s * x + c * y + origin[1]) for x, y in ring]


def shift_parts(parts: Sequence[OutlinePart], dx: float = 0.0, dy: float = 0.0) -> list[OutlinePart]:
    return [OutlinePart([[(x + dx, y + dy) for x, y in ring] for ring in p.rings], p.kind, p.label)
            for p in parts]


def _draw_field(ax: Any, parts: Sequence[OutlinePart], values: Field) -> None:
    """Hook for stress/strain overlays (paint ``values(x, y)`` over ``parts``). Not implemented."""
    raise NotImplementedError("Field overlays (stresses/strains) are not implemented yet.")


def draw_parts(parts: Sequence[OutlinePart], ax: Any = None, origin: Sequence[float] = (0.0, 0.0),
               theta: float = 0.0, *, field: Field | None = None, centroid_y: float | None = None,
               **style: Any) -> Any:
    """Draw ``parts`` on ``ax`` (a new figure if None) and return the Axes."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path

    created = ax is None
    if created:
        _, ax = plt.subplots(1)
    if field is not None:
        _draw_field(ax, parts, field)

    xs: list[float] = []
    ys: list[float] = []
    for part in parts:
        verts: list[tuple[float, float]] = []
        codes: list[int] = []
        outer_sign = 0.0
        for i, ring in enumerate(part.rings):
            pts = list(transform(ring, origin, theta))
            area = signed_area(pts)
            if i == 0:
                outer_sign = area
            elif area * outer_sign > 0:  # holes wind opposite to the outer ring
                pts.reverse()
            verts += [*pts, pts[0]]
            codes += [Path.MOVETO] + [Path.LINETO] * (len(pts) - 1) + [Path.CLOSEPOLY]
            xs += [p[0] for p in pts]
            ys += [p[1] for p in pts]
        kw = {**_DEFAULT_STYLE.get(part.kind, _DEFAULT_STYLE["steel"]), **style}
        ax.add_patch(PathPatch(Path(verts, codes), **kw))

    if centroid_y is not None:
        cx, cy = transform([(0.0, centroid_y)], origin, theta)[0]
        ax.plot(cx, cy, "o", color="r", markersize=4, zorder=5)
    if xs:
        ax.update_datalim(list(zip(xs, ys)))
        ax.autoscale_view()
    ax.set_aspect("equal")
    return ax


class SectionDrawing:
    """Mixin giving a section a uniform ``draw``; subclasses implement :meth:`outline`."""

    def outline(self) -> list[OutlinePart]:
        """Material parts in the section plane (see module docstring); supplied by each section."""
        raise NotImplementedError(f"{type(self).__name__} does not describe its outline.")

    def centroid_offset(self) -> float:
        """Vertical position of the elastic centroid relative to the drawing origin."""
        return 0.0

    def draw(self, ax: Any = None, origin: Sequence[float] = (0.0, 0.0), theta: float = 0.0, *,
             field: Field | None = None, show_centroid: bool = False, axes: Any = None,
             name: str | None = None, plot_centroid: bool | None = None,
             **style: Any) -> Any:
        """Draw the section and return the matplotlib Axes.

        Parameters
        ----------
        ax : matplotlib Axes, optional
            Draw into this Axes; a new figure is created if omitted.
        origin : (x, y)
            Position of the section's reference point (mid-depth, on the symmetry axis) [mm].
        theta : float
            Counter-clockwise rotation about ``origin`` [deg].
        field : callable (x, y) -> float, optional
            Reserved for stress/strain overlays; not implemented yet.
        show_centroid : bool
            Mark the elastic centroid.
        **style
            matplotlib patch properties (facecolor, edgecolor, hatch, ...) applied to all parts.
        axes, name, plot_centroid
            Deprecated spellings of the pre-1.0 per-class signatures (``axes`` -> ``ax``,
            ``plot_centroid`` -> ``show_centroid``; ``name`` is ignored).
        """
        if axes is not None:
            warnings.warn("draw(axes=...) is deprecated, use ax=...", DeprecationWarning, stacklevel=2)
            ax = axes if ax is None else ax
        if plot_centroid is not None:
            warnings.warn("draw(plot_centroid=...) is deprecated, use show_centroid=...",
                          DeprecationWarning, stacklevel=2)
            show_centroid = show_centroid or plot_centroid
        if name is not None:
            warnings.warn("draw(name=...) is deprecated and ignored", DeprecationWarning, stacklevel=2)
        return draw_parts(self.outline(), ax, origin, theta, field=field,
                          centroid_y=self.centroid_offset() if show_centroid else None, **style)


__all__ = ["OutlinePart", "SectionDrawing", "arc", "centred_rectangle", "circle", "draw_parts",
           "i_polygon", "rectangle", "rounded_rectangle", "shift_parts", "transform"]
