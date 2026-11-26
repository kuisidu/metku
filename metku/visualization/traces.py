"""Plotly traces of one control state, built layer by layer from the viewer data dict.

Pure data -> data (no plotly import): ``build_traces`` returns plotly trace dicts in a fixed order
(``viewer_traces.js`` implements the same algorithm in the browser; a test keeps them equal):

0 undeformed, 1 deformed, 2 diagram outline, 3 tension hatch, 4 hover stations, 5 value labels,
6 reaction arrows, 7 reaction nodes, 8 compression hatch, 9 reaction labels, 10 applied loads,
11 load labels, then, with the section view, per profile: members, hover points, section shapes.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from metku.visualization.primitives import Lines, Points, arc, arrow

_LABEL_MIN = 0.05  # values below 5 % of the largest are labelled by hover only
_NEUTRAL = "#6b7280"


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


# ------------------------------------------------------------------------------ geometry
def _model_layers(data, nodes, case, st) -> list[dict[str, Any]]:
    dim, elems = data["dim"], data["elements"]
    undeformed, deformed = Lines(dim), Lines(dim)
    for e in elems:
        undeformed.segment(*(nodes[i] for i in e["n"]))
    if st["show_deflection"]:
        u = np.array(case["u"], dtype=float) * st["deflection_scale"]
        for e in elems:
            deformed.segment(*(nodes[i] + u[i] for i in e["n"]))
    return [
        undeformed.trace(mode="lines", name="Undeformed", hoverinfo="skip",
                         line={"color": _NEUTRAL, "width": 3}),
        deformed.trace(mode="lines", name="Deformed shape", hoverinfo="skip",
                       line={"color": "#2563eb", "width": 3, "dash": "dash"}),
    ]  # fmt: skip


# ------------------------------------------------------------------------------ diagram
def _diagram_layers(data, nodes, case, st) -> dict[str, dict[str, Any]]:
    dim, elems, comp = data["dim"], data["elements"], st["component"]
    colors = data["colors"]
    color = colors["comp"][comp] if comp else _NEUTRAL
    hatch_color = colors["hatch"][comp] if comp else _NEUTRAL
    signed = comp is not None and comp in data["signed"]
    tension = hatch_color == colors["tension"]
    active = comp is not None and (st["show_diagram"] or st["show_values"])
    outline, hatch, hatch_neg = Lines(dim), Lines(dim), Lines(dim)
    hover, labels = Points(dim), Points(dim)
    name = comp or "Diagram"
    if active:
        unit = data["components"][comp]["unit"]
        scale = st["diagram_scale"] if st["show_diagram"] else 0.0
        extremes = {}
        for g, idx in enumerate(data["member_elements"]):
            allv = [v for k in idx for v in case["forces"][comp][k][1]]
            if allv:
                extremes[g] = (max(allv), min(allv))
        stations = []
        for k, e in enumerate(elems):
            xi, vals = (np.array(a, dtype=float) for a in case["forces"][comp][k])
            p0, p1 = nodes[e["n"][0]], nodes[e["n"][1]]
            base = p0 + xi[:, None] * (p1 - p0)
            pos = base + scale * vals[:, None] * np.array(data["dirs"][comp][k])
            stations.append((pos, xi, vals))
            if st["show_diagram"]:
                for a in range(len(xi)):
                    (hatch_neg if signed and vals[a] < 0 else hatch).segment(base[a], pos[a])
                for a in range(len(xi) - 1):
                    outline.segment(pos[a], pos[a + 1])
            hi_m, lo_m = extremes[e["m"]]
            for a in range(len(xi)):
                hover.add(pos[a],
                          f"{data['members'][e['m']]}, element {k}<br>x = {xi[a] * e['L']:.0f} mm"
                          f"<br>{comp} = {vals[a]:.3f} {unit}"
                          f"<br>member max = {hi_m:.3f}, min = {lo_m:.3f} {unit}")  # fmt: skip
        threshold = _LABEL_MIN * max((float(np.abs(s[2]).max()) for s in stations), default=0.0)
        if st["show_values"]:
            for idx in data["member_elements"]:
                cand = [(stations[k], a) for k in idx for a in range(len(stations[k][1]))]
                if not cand:
                    continue
                hi = max(cand, key=lambda c: c[0][2][c[1]])
                lo = min(cand, key=lambda c: c[0][2][c[1]])
                for s, a in [hi] if hi is lo else [hi, lo]:
                    v = s[2][a]
                    if abs(v) > threshold and v != 0:
                        labels.add(s[0][a], f"{v:.2f}")
        name = f"{comp} [{unit}]"
    show_hatch = bool(active and st["show_diagram"])
    return {
        "outline": outline.trace(mode="lines", name=f"{name} diagram", hoverinfo="skip",
                                 line={"color": color, "width": 3}),
        "hatch": hatch.trace(mode="lines", name="Tension side" if tension else f"{name} hatch",
                             hoverinfo="skip", showlegend=show_hatch and tension,
                             line={"color": hatch_color, "width": 1}),
        "hatch_neg": hatch_neg.trace(mode="lines", name="Compression side", hoverinfo="skip",
                                     showlegend=show_hatch and signed,
                                     line={"color": colors["compression"], "width": 1}),
        "hover": hover.trace(mode="markers", name=f"{name} stations", hoverinfo="text",
                             showlegend=False,
                             marker={"size": 4, "color": color, "opacity": 0.5}),
        "labels": labels.trace(mode="markers+text", name=f"{name} values", hoverinfo="skip",
                               textposition="top center", showlegend=False,
                               marker={"size": 6, "color": color}),
    }  # fmt: skip


# ------------------------------------------------------------------------ reactions, loads
def _moment_axis(dim: int, i: int) -> int:
    return 2 if dim == 2 else i


def _sign(v: float) -> float:
    return 1.0 if v > 0 else -1.0


def _reaction_layers(data, nodes, case, st) -> dict[str, dict[str, Any]]:
    dim, color = data["dim"], data["colors"]["reaction"]
    arrows, anchors, labels = Lines(dim), Points(dim), Points(dim)
    if st["show_reactions"]:
        k_len = data["fit"][case["id"]]["reaction"]
        fnames, mnames = data["reaction_names"]
        for r in case["reactions"]:
            node = nodes[r["node"]]
            for a, f in enumerate(r["f"]):
                if abs(f) >= 1e-9:
                    tail = node - k_len * f * np.eye(dim)[a]
                    arrow(arrows, tail, node)
                    labels.add(tail, f"{fnames[a]} = {f:.2f} kN")
            for i, m in enumerate(r["m"]):
                if abs(m) >= 1e-9:
                    start = arc(arrows, node, _moment_axis(dim, i), _sign(m), data["arc"])
                    labels.add(start, f"{mnames[i]} = {m:.2f} kNm")
            parts = [f"{n} = {v:.2f} kN" for n, v in zip(fnames, r["f"], strict=True)]
            parts += [f"{n} = {v:.2f} kNm" for n, v in zip(mnames, r["m"], strict=True)]
            anchors.add(node, "<br>".join(parts))
    return {
        "arrows": arrows.trace(mode="lines", name="Support reactions", hoverinfo="skip",
                               line={"color": color, "width": 4}),
        "nodes": anchors.trace(mode="markers", name="Support reactions values",
                               hoverinfo="text", showlegend=False,
                               marker={"size": 8, "color": color, "symbol": "square"}),
        "labels": labels.trace(mode="text", name="Support reaction labels", hoverinfo="skip",
                               textposition="top center", showlegend=False,
                               textfont={"color": color}),
    }  # fmt: skip


def _line_text(q0, q1) -> str:
    parts = []
    for a, (u, v) in enumerate(zip(q0, q1, strict=True)):
        if max(abs(u), abs(v)) > 1e-12:
            val = f"{u:.2f}" if abs(u - v) < 1e-9 else f"{u:.2f}..{v:.2f}"
            parts.append(f"q{'xyz'[a]}={val}")
    return ", ".join(parts) + " kN/m"


def _load_layers(data, nodes, case, st) -> list[dict[str, Any]]:
    dim, color = data["dim"], data["colors"]["load"]
    lines, labels = Lines(dim), Points(dim)
    if st["show_loads"]:
        loads, elems = case["loads"], data["elements"]
        fnames, mnames = data["reaction_names"]
        seen = set()
        for ld in loads["line"]:
            e = elems[ld["e"]]
            p0, p1 = nodes[e["n"][0]], nodes[e["n"][1]]
            q0, q1 = (np.array(q, dtype=float) for q in ld["q"])
            tails = []
            for xi in (0.0, 0.5, 1.0):
                p, q = p0 + xi * (p1 - p0), q0 + xi * (q1 - q0)
                if np.linalg.norm(q) >= 1e-12:
                    tail = p - loads["kq"] * q
                    arrow(lines, tail, p)
                    tails.append(tail)
            if len(tails) > 1:
                lines.segment(*tails)
            text = _line_text(q0, q1)
            if tails and (e["m"], text) not in seen:
                seen.add((e["m"], text))
                labels.add(tails[len(tails) // 2], text)
        for pl in loads["point"]:
            node, f = nodes[pl["node"]], np.array(pl["f"], dtype=float)
            if np.linalg.norm(f) > 1e-12:
                tail = node - loads["kp"] * f
                arrow(lines, tail, node)
                comps = ", ".join(f"{n}={v:.2f}" for n, v in zip(fnames, f, strict=True)
                                  if abs(v) > 1e-12)  # fmt: skip
                labels.add(tail, comps + " kN")
            for i, m in enumerate(pl["m"]):
                if abs(m) >= 1e-12:
                    start = arc(lines, node, _moment_axis(dim, i), _sign(m), data["arc"])
                    labels.add(start, f"{mnames[i]}={m:.2f} kNm")
    return [
        lines.trace(mode="lines", name="Applied loads", hoverinfo="skip",
                    line={"color": color, "width": 2}),
        labels.trace(mode="text", name="Applied load values", hoverinfo="skip",
                     textposition="top center", showlegend=False, textfont={"color": color}),
    ]  # fmt: skip


# ------------------------------------------------------------------------------ sections
def _glyph_frame(dim: int, ax: list[list[float]]) -> tuple[np.ndarray, np.ndarray]:
    """Directions of the section's width (u) and depth (v) axes in model space.

    3D: the true end view (local y, z). 2D: the section is turned into the model plane, width
    along the member and depth across it."""
    a = np.array(ax, dtype=float)
    return (a[1], a[2]) if dim == 3 else (a[0], a[1])


def _section_layers(data, nodes, st) -> list[dict[str, Any]]:
    dim, elems = data["dim"], data["elements"]
    amax = max((p["A"] for p in data["profiles"]), default=0.0) or 1.0
    scale = st["section_scale"]
    out = []
    for i, p in enumerate(data["profiles"]):
        members, hover, glyphs = Lines(dim), Points(dim), Lines(dim)
        for k, e in enumerate(elems):
            if e["s"] != i:
                continue
            p0, p1 = nodes[e["n"][0]], nodes[e["n"][1]]
            members.segment(p0, p1)
            hover.add((p0 + p1) / 2,
                      f"{data['members'][e['m']]}, element {k}<br>{p['name']} ({p['type']})"
                      f"<br>A = {p['A']:.0f} mm², depth = {p['h']:.0f} mm")  # fmt: skip
        for idx in data["member_elements"]:
            e = elems[idx[len(idx) // 2]]
            if e["s"] != i:
                continue
            centre = (nodes[e["n"][0]] + nodes[e["n"][1]]) / 2
            eu, ev = _glyph_frame(dim, e["ax"])
            for ring in p["rings"]:
                glyphs.segment(*(centre + scale * (u * eu + v * ev) for u, v in ring))
        width = 2 + 10 * (p["A"] / amax) ** 0.5
        out += [
            members.trace(mode="lines", hoverinfo="skip",
                          name=f"{p['name']} ({p['type']}, A={p['A']:.0f} mm²)",
                          line={"color": p["color"], "width": width}),
            hover.trace(mode="markers", name=f"{p['name']} hover", hoverinfo="text",
                        showlegend=False,
                        marker={"size": 8, "color": p["color"], "opacity": 0.01}),
            glyphs.trace(mode="lines", name=f"{p['name']} section", hoverinfo="skip",
                         showlegend=False, line={"color": "#111827", "width": 2}),
        ]  # fmt: skip
    return out


# ------------------------------------------------------------------------------ entry point
def build_traces(data: Mapping[str, Any], st: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Plotly traces of a resolved state (the first 12 are always present, see module doc)."""
    nodes = np.array(data["nodes"], dtype=float)
    case = next(c for c in data["cases"] if c["id"] == st["case"])
    diagram = _diagram_layers(data, nodes, case, st)
    reactions = _reaction_layers(data, nodes, case, st)
    load_lines, load_labels = _load_layers(data, nodes, case, st)
    traces = [
        *_model_layers(data, nodes, case, st),
        diagram["outline"], diagram["hatch"], diagram["hover"], diagram["labels"],
        reactions["arrows"], reactions["nodes"], diagram["hatch_neg"], reactions["labels"],
        load_lines, load_labels,
    ]  # fmt: skip
    if st["show_sections"]:
        traces += _section_layers(data, nodes, st)
    return traces
