"""Interactive result viewer: deflections, one force/moment component and support reactions.

Works on an analysed :class:`metku.raami.fem_bridge.FEMModelBuilder` (``frame.fem``; duck typed,
no import of raami) in raami units (mm, N, N*mm), shown in mm, kN and kNm.

Sign conventions: N tension positive, M sagging positive (``My`` and ``Mz`` follow the FEM
interface). Moments are drawn on the tension side. Diagram stations are computed from the solver's
element end forces and equilibrium with the element line loads, so the end values are the solver's.

``ResultViewer.write_html`` writes a standalone page (plotly.js inline or from a CDN) whose controls
re-render in the browser; ``ResultViewer.figure`` gives a plotly ``Figure`` for one control state.
``build_traces`` here and ``buildTraces`` in ``viewer.js`` implement the same algorithm.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from metku.framefem.interface import CoordinateSystem, LoadDirection

_HERE = Path(__file__).parent
_KN = 1e3
_KNM = 1e6
_FIT = 0.1  # auto-fit: largest displacement / diagram / arrow = 10 % of the model size
_LABEL_MIN = 0.05  # values below 5 % of the largest are labelled by hover only
_NSTATIONS = 11  # stations of an element with line loads
_NFREE = 5  # stations of an unloaded element (values are linear; extra stations help hovering)
_ARC = 0.04  # radius of moment arcs relative to the model size
_COLORS = {
    "comp": {
        "N": "#374151",
        "V": "#ea580c",
        "Vy": "#ea580c",
        "Vz": "#ca8a04",
        "T": "#6d28d9",
        "M": "#1e3a8a",
        "Mz": "#1e3a8a",
        "My": "#0e7490",
    },  # fmt: skip
    "tension": "#2563eb",
    "compression": "#dc2626",
    "load": "#db2777",
    "reaction": "#16a34a",
}
_TENSION_HATCH = (
    "N",
    "M",
    "Mz",
    "My",
)  # hatch in the tension colour (moments sit on the tension side)
_SIGNED = ("N",)  # compression part hatched in the compression colour
_PROFILE_COLORS = ("#0ea5e9", "#f59e0b", "#10b981", "#a855f7", "#ef4444", "#14b8a6", "#84cc16",
                   "#ec4899", "#6366f1", "#78716c")  # fmt: skip

# component -> (fint key, unit, label)
_COMPONENTS_2D = {
    "N": ("fx", "kN", "Normal force N"),
    "V": ("fz", "kN", "Shear force V"),
    "M": ("my", "kNm", "Bending moment M"),
}
_COMPONENTS_3D = {
    "N": ("fx", "kN", "Normal force N"),
    "Vy": ("fy", "kN", "Shear force Vy"),
    "Vz": ("fz", "kN", "Shear force Vz"),
    "T": ("mx", "kNm", "Torsion T"),
    "My": ("my", "kNm", "Bending moment My"),
    "Mz": ("mz", "kNm", "Bending moment Mz"),
}
# draw direction as (local axis index, sign); moments go to the tension side
_DIRECTION = {
    "N": (1, 1), "V": (1, 1), "Vy": (1, 1), "Vz": (2, 1), "T": (2, 1),
    "M": (1, -1), "Mz": (1, -1), "My": (2, 1),
}  # fmt: skip


def _plotly() -> Any:
    try:
        import plotly.graph_objects as go
    except ImportError as err:  # pragma: no cover - depends on the environment
        raise ImportError(
            "the result viewer needs plotly: pip install metku[viz]  (or pip install plotly)"
        ) from err
    return go


# ---------------------------------------------------------------------------- state
@dataclass(slots=True)
class ResultViewState:
    """State of the viewer controls. ``None`` scales mean auto-fit, ``None`` case the first one."""

    case: str | None = None
    show_deflection: bool = True
    deflection_scale: float | None = None
    show_reactions: bool = False
    show_loads: bool = True
    show_sections: bool = False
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
        for name in ("deflection_scale", "diagram_scale"):
            value = getattr(self, name)
            if value is not None and not (np.isfinite(value) and value >= 0):
                raise ValueError(f"{name} must be a non-negative finite number or None")
        fit = data["fit"][case]
        return {
            "case": case,
            "show_deflection": bool(self.show_deflection),
            "deflection_scale": fit["deflection"]
            if self.deflection_scale is None else float(self.deflection_scale),
            "show_reactions": bool(self.show_reactions),
            "show_loads": bool(self.show_loads),
            "show_sections": bool(self.show_sections),
            "component": comp,
            "show_diagram": bool(self.show_diagram),
            "show_values": bool(self.show_values),
            "diagram_scale": (fit["diagram"][comp] if comp else 1.0)
            if self.diagram_scale is None else float(self.diagram_scale),
        }  # fmt: skip


# ---------------------------------------------------------------------------- data
def _local_axes(element: Any, dim: int) -> tuple[float, np.ndarray]:
    """Length and the rows (ex, ey[, ez]) of the element's local axes; same rule as the solver."""
    d = element.nodes[1].coord - element.nodes[0].coord
    length = float(np.linalg.norm(d))
    ex = d / length
    if dim == 2:
        return length, np.array([ex, [-ex[1], ex[0]]])
    nref = getattr(element, "nref", None)
    if nref is not None:
        ref = nref.coord - element.nodes[0].coord
    elif abs(ex[2]) > 1.0 - 1e-9:
        ref = np.array([1.0, 0.0, 0.0])
    else:
        ref = np.array([0.0, 0.0, 1.0])
    ey = np.cross(ref, ex)
    ey /= np.linalg.norm(ey)
    return length, np.array([ex, ey, np.cross(ex, ey)])


def _local_load(loads: Sequence[Any], axes: np.ndarray) -> np.ndarray:
    """Line loads of an element as local components: rows x, y, z, columns (q_start, q_end)."""
    q = np.zeros((3, 2))
    dim = axes.shape[0]
    for ld in loads:
        unit = np.zeros(dim)
        unit[{"x": 0, "y": 1, "z": 2}[LoadDirection.coerce(ld.dir).value]] = 1.0
        local = (
            unit if CoordinateSystem.coerce(ld.coords) is CoordinateSystem.LOCAL else axes @ unit
        )
        for k in range(dim):
            q[k] += np.asarray(ld.qval, dtype=float) * ld.f * local[k]
    return q


def _stations(fint: Mapping[str, Sequence[float]], q: np.ndarray, length: float, dim: int,
              xi: np.ndarray, comps: Mapping[str, Any]) -> dict[str, np.ndarray]:  # fmt: skip
    """Force/moment values [N, N*mm] of every component at the stations ``xi`` (0..1)."""

    def i1(k: int) -> np.ndarray:  # integral of the load from the start
        return length * (q[k, 0] * xi + (q[k, 1] - q[k, 0]) * xi**2 / 2)

    def i2(k: int) -> np.ndarray:  # double integral
        return length**2 * (q[k, 0] * xi**2 / 2 + (q[k, 1] - q[k, 0]) * xi**3 / 6)

    f = {k: float(v[0]) for k, v in fint.items()}
    x = xi * length
    out = {}
    for name, (key, _, _) in comps.items():
        if name == "N":
            out[name] = f["fx"] - i1(0)
        elif name in ("V", "Vy"):
            out[name] = f[key] + i1(1)
        elif name == "Vz":
            out[name] = f["fz"] + i1(2)
        elif name in ("M", "Mz"):
            shear = f["fz" if dim == 2 else "fy"]
            out[name] = f[key] + shear * x + i2(1)
        elif name == "My":
            out[name] = f["my"] - (f["fz"] * x + i2(2))
        else:  # T
            out[name] = np.full_like(xi, f["mx"])
    return out


def _solved_case_ids(fem: Any, second_order: bool) -> list[Any]:
    ids = list(fem.loadcases) + [ld.sid for ld in fem.loads]
    store = fem.nodes[0].u2 if second_order else fem.nodes[0].u
    return [lid for lid in dict.fromkeys(ids) if lid in store]


def _num(values: Any) -> list[float]:
    return [float(v) for v in np.asarray(values, dtype=float).ravel()]


def build_data(
    fem: Any,
    members: Mapping[str, Sequence[Any]] | None = None,
    load_names: Mapping[Any, str] | None = None,
    second_order: bool = False,
    title: str = "Results",
) -> dict[str, Any]:
    """JSON-able description of the solved model (see module docstring for units)."""
    dim = fem.dim
    comps = _COMPONENTS_2D if dim == 2 else _COMPONENTS_3D
    node_idx = {id(n): k for k, n in enumerate(fem.nodes)}
    elem_idx = {id(e): k for k, e in enumerate(fem.elements)}
    coords = np.array([n.coord for n in fem.nodes], dtype=float)
    size = float(np.linalg.norm(coords.max(axis=0) - coords.min(axis=0))) or 1.0

    groups: list[tuple[str, list[int]]] = []
    seen: set[int] = set()
    for name, elems in (members or {}).items():
        idx = [elem_idx[id(e)] for e in elems if id(e) in elem_idx and id(e) not in seen]
        seen.update(id(fem.elements[k]) for k in idx)
        if idx:
            groups.append((str(name), idx))
    groups += [(f"element {k}", [k]) for k, e in enumerate(fem.elements) if id(e) not in seen]
    member_of = {k: g for g, (_, idx) in enumerate(groups) for k in idx}

    elements, dirs = [], {c: [] for c in comps}
    geometry = []
    profiles: dict[str, int] = {}
    profile_list: list[dict[str, Any]] = []
    for k, el in enumerate(fem.elements):
        length, axes = _local_axes(el, dim)
        geometry.append((length, axes))
        sec = el.section
        pname = str(sec) if type(sec).__module__ != "builtins" and not isinstance(sec, type) else ""
        pname = pname if pname and "object at" not in pname else type(sec).__name__
        if pname not in profiles:
            profiles[pname] = len(profile_list)
            depth = next((float(getattr(sec, a)) for a in ("h", "D") if hasattr(sec, a)), 0.0)
            profile_list.append({
                "name": pname,
                "type": getattr(sec, "__name__", type(sec).__name__),
                "A": float(getattr(sec, "A", 0.0)),
                "h": depth,
                "color": _PROFILE_COLORS[len(profile_list) % len(_PROFILE_COLORS)],
            })  # fmt: skip
        elements.append({
            "n": [node_idx[id(n)] for n in el.nodes], "m": member_of[k], "L": length,
            "s": profiles[pname],
        })  # fmt: skip
        for c in comps:
            axis, sign = _DIRECTION[c]
            dirs[c].append(_num(sign * axes[axis]))

    cases, fit = [], {}
    for lid in _solved_case_ids(fem, second_order):
        cid = str(lid)
        loads_by_elem: dict[int, list[Any]] = {}
        for ld in fem.loads:
            if hasattr(ld, "elem") and ld.sid == lid:
                if tuple(ld.xloc) != (0, 1):
                    raise ValueError("only line loads over the full element length are supported")
                loads_by_elem.setdefault(elem_idx[id(ld.elem)], []).append(ld)
        u = np.array([(n.u2 if second_order else n.u)[lid][:dim] for n in fem.nodes], dtype=float)
        forces: dict[str, list[Any]] = {c: [] for c in comps}
        peak = dict.fromkeys(comps, 0.0)
        for k, el in enumerate(fem.elements):
            length, axes = geometry[k]
            loads = loads_by_elem.get(k, [])
            xi = np.linspace(0.0, 1.0, _NSTATIONS if loads else _NFREE)
            fint = (el.fint2 if second_order else el.fint)[lid]
            values = _stations(fint, _local_load(loads, axes), length, dim, xi, comps)
            for c, (_, unit, _) in comps.items():
                v = values[c] / (_KN if unit == "kN" else _KNM)
                forces[c].append([_num(xi), _num(v)])
                peak[c] = max(peak[c], float(np.abs(v).max()))
        reactions = []
        react = fem.reactions(lid, second_order)
        for node, vec in sorted(react.items()):
            reactions.append({
                "node": int(node),
                "f": _num(np.asarray(vec[:dim]) / _KN),
                "m": _num(np.asarray(vec[dim:]) / _KNM),
            })  # fmt: skip
        fmax = max((abs(x) for r in reactions for x in r["f"]), default=0.0)
        umax = float(np.abs(u).max()) if u.size else 0.0
        fit[cid] = {
            "deflection": _FIT * size / umax if umax > 0 else 1.0,
            "diagram": {c: _FIT * size / p if p > 0 else 1.0 for c, p in peak.items()},
            "reaction": _FIT * size / fmax if fmax > 0 else 1.0,
        }  # fmt: skip
        line_loads, point_loads = [], []
        for k, lds in loads_by_elem.items():
            for ld in lds:
                unit = np.zeros(dim)
                unit[{"x": 0, "y": 1, "z": 2}[LoadDirection.coerce(ld.dir).value]] = 1.0
                local = CoordinateSystem.coerce(ld.coords) is CoordinateSystem.LOCAL
                g = geometry[k][1].T @ unit if local else unit
                q0, q1 = (float(v) * ld.f * g for v in ld.qval)
                line_loads.append({"e": k, "q": [_num(q0), _num(q1)]})  # N/mm = kN/m
        for ld in fem.loads:
            if hasattr(ld, "node") and ld.sid == lid:
                v = np.zeros(3 if dim == 2 else 6)
                v[: len(ld.v)] = np.asarray(ld.v, dtype=float) * ld.f
                point_loads.append({
                    "node": node_idx[id(ld.node)],
                    "f": _num(v[:dim] / _KN),
                    "m": _num(v[dim:] / _KNM),
                })  # fmt: skip
        qmax = max((float(np.linalg.norm(q)) for ll in line_loads for q in ll["q"]), default=0.0)
        pmax = max((float(np.linalg.norm(p["f"])) for p in point_loads), default=0.0)
        loads = {
            "line": line_loads,
            "point": point_loads,
            "kq": 0.08 * size / qmax if qmax > 0 else 1.0,
            "kp": _FIT * size / pmax if pmax > 0 else 1.0,
        }  # fmt: skip
        name = (load_names or {}).get(lid)
        cases.append({"id": cid, "name": f"{cid}: {name}" if name else cid,
                      "u": [_num(r) for r in u], "forces": forces, "reactions": reactions,
                      "loads": loads})  # fmt: skip

    return {
        "title": title,
        "dim": dim,
        "size": size,
        "nodes": [_num(c) for c in coords],
        "elements": elements,
        "members": [name for name, _ in groups],
        "components": {c: {"unit": u, "label": lbl} for c, (_, u, lbl) in comps.items()},
        "dirs": dirs,
        "cases": cases,
        "fit": fit,
        "colors": {
            **_COLORS,
            "comp": {c: _COLORS["comp"][c] for c in comps},
            "hatch": {c: _COLORS["tension"] if c in _TENSION_HATCH else _COLORS["comp"][c]
                      for c in comps},
        },  # fmt: skip
        "signed": list(_SIGNED),
        "profiles": profile_list,
        "arc": _ARC * size,
        "reaction_names": (["Fx", "Fy", "Fz"][:dim], ["Mz"] if dim == 2 else ["Mx", "My", "Mz"]),
    }  # fmt: skip


# --------------------------------------------------------------------------- traces
class _Lines:
    """Polyline segments separated by None, in 2D or 3D."""

    def __init__(self, dim: int):
        self.dim = dim
        self.c: list[list[Any]] = [[] for _ in range(dim)]

    def segment(self, *points: Sequence[float]) -> None:
        for p in points:
            for k in range(self.dim):
                self.c[k].append(float(p[k]))
        for k in range(self.dim):
            self.c[k].append(None)

    def trace(self, **kw: Any) -> dict[str, Any]:
        return _trace(self.dim, self.c, **kw)


def _trace(dim: int, coords: Sequence[Sequence[Any]], **kw: Any) -> dict[str, Any]:
    t: dict[str, Any] = {"type": "scatter" if dim == 2 else "scatter3d"}
    t.update(zip("xyz", coords, strict=False))
    t.update(kw)
    return t


def _off(dim: int) -> list[list[Any]]:
    return [[] for _ in range(dim)]


def _perp(d: np.ndarray) -> np.ndarray:
    """Unit vector perpendicular to the unit vector d (2D: rotated 90 degrees)."""
    if len(d) == 2:
        return np.array([-d[1], d[0]])
    ref = np.zeros(3)
    ref[int(np.argmin(np.abs(d)))] = 1.0
    p = np.cross(d, ref)
    return p / np.linalg.norm(p)


def _barbs(lines: _Lines, tip: np.ndarray, d: np.ndarray, h: float) -> None:
    p = _perp(d)
    for s in (1.0, -1.0):
        lines.segment(tip, tip - h * d + s * 0.4 * h * p)


def _arrow(lines: _Lines, tail: np.ndarray, head: np.ndarray) -> None:
    v = head - tail
    length = float(np.linalg.norm(v))
    if length > 0:
        lines.segment(tail, head)
        _barbs(lines, head, v / length, 0.25 * length)


def _arc(lines: _Lines, centre: np.ndarray, axis: int, sign: float, r: float) -> np.ndarray:
    """Three-quarter circle about ``axis`` (right-hand rule for sign > 0) with an arrowhead."""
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


def _line_text(q0: np.ndarray, q1: np.ndarray) -> str:
    parts = []
    for a, (u, v) in enumerate(zip(q0, q1, strict=True)):
        if max(abs(u), abs(v)) > 1e-12:
            val = f"{u:.2f}" if abs(u - v) < 1e-9 else f"{u:.2f}..{v:.2f}"
            parts.append(f"q{'xyz'[a]}={val}")
    return ", ".join(parts) + " kN/m"


def build_layout(data: Mapping[str, Any]) -> dict[str, Any]:
    layout: dict[str, Any] = {
        "title": {"text": data["title"]},
        "margin": {"l": 10, "r": 10, "t": 50, "b": 10},
        "legend": {"orientation": "h"},
        "hovermode": "closest",
        "uirevision": "metku",
    }
    if data["dim"] == 2:
        layout["xaxis"] = {"title": "x [mm]"}
        layout["yaxis"] = {"title": "y [mm]", "scaleanchor": "x"}
    else:
        layout["scene"] = {"aspectmode": "data", "xaxis": {"title": "x [mm]"},
                           "yaxis": {"title": "y [mm]"}, "zaxis": {"title": "z [mm]"}}  # fmt: skip
    return layout


def build_traces(data: Mapping[str, Any], st: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The eight plotly traces of a resolved state (always the same set, empty when hidden)."""
    dim = data["dim"]
    nodes = np.array(data["nodes"], dtype=float)
    case = next(c for c in data["cases"] if c["id"] == st["case"])
    elems = data["elements"]

    undeformed = _Lines(dim)
    for e in elems:
        undeformed.segment(*(nodes[i] for i in e["n"]))
    traces = [undeformed.trace(mode="lines", name="Undeformed", hoverinfo="skip",
                               line={"color": "#6b7280", "width": 3})]  # fmt: skip

    deformed = _Lines(dim)
    if st["show_deflection"]:
        u = np.array(case["u"], dtype=float) * st["deflection_scale"]
        for e in elems:
            deformed.segment(*(nodes[i] + u[i] for i in e["n"]))
    traces.append(deformed.trace(mode="lines", name="Deformed shape", hoverinfo="skip",
                                 line={"color": "#2563eb", "width": 3, "dash": "dash"}))  # fmt: skip

    outline, hatch, hatch_neg = _Lines(dim), _Lines(dim), _Lines(dim)
    hover, hover_text = _off(dim), []
    label, label_text, label_hover = _off(dim), [], []
    comp = st["component"]
    active = comp is not None and (st["show_diagram"] or st["show_values"])
    name = comp or "Diagram"
    colors = data["colors"]
    color = colors["comp"][comp] if comp else "#6b7280"
    hatch_color = colors["hatch"][comp] if comp else "#6b7280"
    signed = comp in data["signed"]
    if active:
        unit = data["components"][comp]["unit"]
        label_name = data["components"][comp]["label"]
        scale = st["diagram_scale"] if st["show_diagram"] else 0.0
        extremes = {}
        for g in range(len(data["members"])):
            allv = [
                v for k, e in enumerate(elems) if e["m"] == g for v in case["forces"][comp][k][1]
            ]
            if allv:
                extremes[g] = (max(allv), min(allv))
        stations = []  # per element: (positions, base, xi, values)
        for k, e in enumerate(elems):
            xi, vals = (np.array(a, dtype=float) for a in case["forces"][comp][k])
            p0, p1 = nodes[e["n"][0]], nodes[e["n"][1]]
            base = p0 + xi[:, None] * (p1 - p0)
            pos = base + scale * vals[:, None] * np.array(data["dirs"][comp][k])
            stations.append((pos, base, xi, vals))
            if st["show_diagram"]:
                for a in range(len(xi)):
                    (hatch_neg if signed and vals[a] < 0 else hatch).segment(base[a], pos[a])
                for a in range(len(xi) - 1):
                    outline.segment(pos[a], pos[a + 1])
            hi_m, lo_m = extremes[e["m"]]
            for a in range(len(xi)):
                for d in range(dim):
                    hover[d].append(float(pos[a][d]))
                hover_text.append(
                    f"{data['members'][e['m']]}, element {k}<br>x = {xi[a] * e['L']:.0f} mm"
                    f"<br>{comp} = {vals[a]:.3f} {unit}"
                    f"<br>member max = {hi_m:.3f}, min = {lo_m:.3f} {unit}"
                )
        threshold = _LABEL_MIN * max((float(np.abs(s[3]).max()) for s in stations), default=0.0)
        if st["show_values"]:
            for g in range(len(data["members"])):
                cand = [(s, a) for k, s in enumerate(stations) if elems[k]["m"] == g
                        for a in range(len(s[2]))]  # fmt: skip
                if not cand:
                    continue
                hi = max(cand, key=lambda c: c[0][3][c[1]])
                lo = min(cand, key=lambda c: c[0][3][c[1]])
                picks = [hi] if hi is lo else [hi, lo]
                for s, a in picks:
                    v = s[3][a]
                    if abs(v) <= threshold or abs(v) == 0:
                        continue
                    for d in range(dim):
                        label[d].append(float(s[0][a][d]))
                    label_text.append(f"{v:.2f}")
                    label_hover.append(f"{label_name}: {v:.3f} {unit}")
        name = f"{comp} [{unit}]"
    traces.append(outline.trace(mode="lines", name=f"{name} diagram", hoverinfo="skip",
                                line={"color": color, "width": 3}))  # fmt: skip
    tension_hatch = hatch_color == colors["tension"]
    traces.append(hatch.trace(mode="lines", name="Tension side" if tension_hatch else f"{name} hatch",
                              hoverinfo="skip",
                              showlegend=bool(active and st["show_diagram"] and tension_hatch),
                              line={"color": hatch_color, "width": 1}))  # fmt: skip
    traces.append(_trace(dim, hover, mode="markers", name=f"{name} stations", text=hover_text,
                         hoverinfo="text", showlegend=False,
                         marker={"size": 4, "color": color, "opacity": 0.5}))  # fmt: skip
    traces.append(_trace(dim, label, mode="markers+text", name=f"{name} values", text=label_text,
                         hovertext=label_hover, hoverinfo="text", textposition="top center",
                         showlegend=False, marker={"size": 6, "color": color}))  # fmt: skip

    arrows = _Lines(dim)
    rx, rtext = _off(dim), []
    rl, rl_text = _off(dim), []
    if st["show_reactions"]:
        k_len = data["fit"][case["id"]]["reaction"]
        fnames, mnames = data["reaction_names"]
        for r in case["reactions"]:
            node = nodes[r["node"]]
            for a, f in enumerate(r["f"]):
                if abs(f) < 1e-9:
                    continue
                tail = node - k_len * f * np.eye(dim)[a]
                _arrow(arrows, tail, node)
                for d in range(dim):
                    rl[d].append(float(tail[d]))
                rl_text.append(f"{fnames[a]} = {f:.2f} kN")
            for i, m in enumerate(r["m"]):
                if abs(m) < 1e-9:
                    continue
                start = _arc(
                    arrows, node, 2 if dim == 2 else i, 1.0 if m > 0 else -1.0, data["arc"]
                )
                for d in range(dim):
                    rl[d].append(float(start[d]))
                rl_text.append(f"{mnames[i]} = {m:.2f} kNm")
            for d in range(dim):
                rx[d].append(float(node[d]))
            parts = [f"{n} = {v:.2f} kN" for n, v in zip(fnames, r["f"], strict=True)]
            parts += [f"{n} = {v:.2f} kNm" for n, v in zip(mnames, r["m"], strict=True)]
            rtext.append("<br>".join(parts))
    rcolor = colors["reaction"]
    traces.append(arrows.trace(mode="lines", name="Support reactions", hoverinfo="skip",
                               line={"color": rcolor, "width": 4}))  # fmt: skip
    traces.append(_trace(dim, rx, mode="markers", name="Support reactions values", text=rtext,
                         hoverinfo="text", showlegend=False,
                         marker={"size": 8, "color": rcolor, "symbol": "square"}))  # fmt: skip
    traces.append(hatch_neg.trace(mode="lines", name="Compression side", hoverinfo="skip",
                                  showlegend=bool(active and st["show_diagram"] and signed),
                                  line={"color": colors["compression"], "width": 1}))  # fmt: skip
    traces.append(_trace(dim, rl, mode="text", name="Support reaction labels", text=rl_text,
                         textposition="top center", hoverinfo="skip", showlegend=False,
                         textfont={"color": rcolor}))  # fmt: skip

    lcolor = colors["load"]
    ll, lx, ltext = _Lines(dim), _off(dim), []
    if st["show_loads"]:
        loads = case["loads"]
        fnames, mnames = data["reaction_names"]
        seen = set()
        for ld in loads["line"]:
            e = elems[ld["e"]]
            p0, p1 = nodes[e["n"][0]], nodes[e["n"][1]]
            q0, q1 = (np.array(q, dtype=float) for q in ld["q"])
            tails = []
            for xi in (0.0, 0.5, 1.0):
                p = p0 + xi * (p1 - p0)
                q = q0 + xi * (q1 - q0)
                if np.linalg.norm(q) < 1e-12:
                    continue
                tail = p - loads["kq"] * q
                _arrow(ll, tail, p)
                tails.append(tail)
            if len(tails) > 1:
                ll.segment(*tails)
            text = _line_text(q0, q1)
            if tails and (e["m"], text) not in seen:
                seen.add((e["m"], text))
                for d in range(dim):
                    lx[d].append(float(tails[len(tails) // 2][d]))
                ltext.append(text)
        for pl in loads["point"]:
            node = nodes[pl["node"]]
            f = np.array(pl["f"], dtype=float)
            if np.linalg.norm(f) > 1e-12:
                tail = node - loads["kp"] * f
                _arrow(ll, tail, node)
                for d in range(dim):
                    lx[d].append(float(tail[d]))
                ltext.append(
                    ", ".join(
                        f"{n}={v:.2f}" for n, v in zip(fnames, f, strict=True) if abs(v) > 1e-12
                    )
                    + " kN"
                )
            for i, m in enumerate(pl["m"]):
                if abs(m) < 1e-12:
                    continue
                start = _arc(ll, node, 2 if dim == 2 else i, 1.0 if m > 0 else -1.0, data["arc"])
                for d in range(dim):
                    lx[d].append(float(start[d]))
                ltext.append(f"{mnames[i]}={m:.2f} kNm")
    traces.append(ll.trace(mode="lines", name="Applied loads", hoverinfo="skip",
                           line={"color": lcolor, "width": 2}))  # fmt: skip
    traces.append(_trace(dim, lx, mode="text", name="Applied load values", text=ltext,
                         textposition="top center", hoverinfo="skip", showlegend=False,
                         textfont={"color": lcolor}))  # fmt: skip
    if st["show_sections"]:
        profs = data["profiles"]
        amax = max((p["A"] for p in profs), default=0.0) or 1.0
        for i, p in enumerate(profs):
            seg = _Lines(dim)
            mid, text = _off(dim), []
            for k, e in enumerate(elems):
                if e["s"] != i:
                    continue
                p0, p1 = nodes[e["n"][0]], nodes[e["n"][1]]
                seg.segment(p0, p1)
                for d in range(dim):
                    mid[d].append(float((p0[d] + p1[d]) / 2))
                text.append(
                    f"{data['members'][e['m']]}, element {k}<br>{p['name']} ({p['type']})"
                    f"<br>A = {p['A']:.0f} mm², depth = {p['h']:.0f} mm"
                )
            width = 2 + 10 * (p["A"] / amax) ** 0.5
            traces.append(seg.trace(mode="lines", name=f"{p['name']} ({p['type']}, A={p['A']:.0f} mm²)",
                                    hoverinfo="skip", line={"color": p["color"], "width": width}))  # fmt: skip
            traces.append(_trace(dim, mid, mode="markers", name=f"{p['name']} hover", text=text,
                                 hoverinfo="text", showlegend=False,
                                 marker={"size": 8, "color": p["color"], "opacity": 0.01}))  # fmt: skip
    return traces


# --------------------------------------------------------------------------- viewer
class ResultViewer:
    """Result viewer of an analysed model; see the module docstring."""

    def __init__(
        self,
        fem: Any,
        members: Mapping[str, Sequence[Any]] | None = None,
        load_names: Mapping[Any, str] | None = None,
        second_order: bool = False,
        title: str = "Results",
    ):
        self.data = build_data(fem, members, load_names, second_order, title)

    @classmethod
    def from_raami(
        cls, frame: Any, second_order: bool = False, title: str | None = None
    ) -> ResultViewer:
        """Viewer of an analysed raami frame (members give the min/max label groups)."""
        members = {k: list(getattr(m, "fem_elements", ())) for k, m in frame.members.items()}
        names = {k: getattr(v, "name", None) for k, v in getattr(frame, "load_cases", {}).items()}
        return cls(frame.fem, members, {k: v for k, v in names.items() if v}, second_order,
                   title or getattr(frame, "name", "Results"))  # fmt: skip

    @property
    def case_ids(self) -> list[str]:
        return [c["id"] for c in self.data["cases"]]

    @property
    def components(self) -> list[str]:
        return list(self.data["components"])

    def traces(self, state: ResultViewState | None = None) -> list[dict[str, Any]]:
        return build_traces(self.data, (state or ResultViewState()).resolve(self.data))

    def figure(self, state: ResultViewState | None = None) -> Any:
        """plotly ``Figure`` for one control state (notebooks, static export)."""
        go = _plotly()
        return go.Figure(data=self.traces(state), layout=build_layout(self.data))

    def to_html(
        self, state: ResultViewState | None = None, include_plotlyjs: str = "inline"
    ) -> str:
        """Standalone interactive page. ``include_plotlyjs``: ``"inline"`` (offline) or ``"cdn"``."""
        if include_plotlyjs == "inline":
            _plotly()
            from plotly.offline import get_plotlyjs

            plotly_tag = f"<script>{get_plotlyjs()}</script>"
        elif include_plotlyjs == "cdn":
            plotly_tag = '<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>'
        else:
            raise ValueError("include_plotlyjs must be 'inline' or 'cdn'")
        initial = (state or ResultViewState()).to_dict()
        ResultViewState(**initial).resolve(self.data)  # validate
        page = (_HERE / "viewer_template.html").read_text(encoding="utf-8")
        script = (_HERE / "viewer.js").read_text(encoding="utf-8")
        payload = {"data": self.data, "layout": build_layout(self.data), "state": initial}
        blob = json.dumps(payload, allow_nan=False).replace("</", "<\\/")
        # the (large) plotly bundle is substituted last so that no marker can occur inside it
        return (page.replace("__TITLE__", str(self.data["title"]).replace("<", "&lt;"))
                .replace("__PAYLOAD__", blob).replace("__VIEWERJS__", script)
                .replace("__PLOTLYJS__", plotly_tag))  # fmt: skip

    def write_html(self, path: str | Path, state: ResultViewState | None = None,
                   include_plotlyjs: str = "inline") -> Path:  # fmt: skip
        out = Path(path)
        out.write_text(self.to_html(state, include_plotlyjs), encoding="utf-8")
        return out
