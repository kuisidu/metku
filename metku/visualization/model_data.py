"""Adapter: an analysed raami ``FEMModelBuilder`` -> the JSON-able dict the viewer renders.

This is the only module that reaches into raami / framefem / profile internals (duck typed, no
raami import). Everything downstream (``traces``, ``viewer_traces.js``) uses only the dict.
Units of the dict: mm, kN, kNm. Sign conventions: N tension positive, M sagging positive (``My``
and ``Mz`` follow the FEM interface); diagram stations come from the solver's element end forces
and equilibrium with the element line loads.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

from metku.framefem.interface import CoordinateSystem, LoadDirection
from metku.visualization.sections import ProfileInfo, section_outline

_KN = 1e3
_KNM = 1e6
_FIT = 0.1  # auto-fit: largest displacement / diagram / arrow = 10 % of the model size
_SECTION_FIT = 0.03  # auto-fit: deepest section is drawn 3 % of the model size
_NSTATIONS = 11  # stations of an element with line loads
_NFREE = 5  # stations of an unloaded element (extra stations help hovering)
_ARC = 0.04  # radius of moment arcs relative to the model size

COLORS = {
    "comp": {
        "N": "#374151", "V": "#ea580c", "Vy": "#ea580c", "Vz": "#ca8a04", "T": "#6d28d9",
        "M": "#1e3a8a", "Mz": "#1e3a8a", "My": "#0e7490",
    },
    "tension": "#2563eb",
    "compression": "#dc2626",
    "load": "#db2777",
    "reaction": "#16a34a",
}  # fmt: skip
_TENSION_HATCH = ("N", "M", "Mz", "My")  # moments sit on the tension side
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


def _num(values: Any) -> list[float]:
    return [float(v) for v in np.asarray(values, dtype=float).ravel()]


# ------------------------------------------------------------------------------ profiles
def _dims(sec: Any, *names: str) -> dict[str, float] | None:
    out = {}
    for key in names:
        value = getattr(sec, key, None)
        if not isinstance(value, (int, float, np.floating)) or not math.isfinite(value):
            return None
        out[key.lower()] = float(value)
    return out


def profile_info(sec: Any) -> ProfileInfo:
    """ProfileInfo of a raami section object (I, RHS/SHS, CHS recognised, else generic)."""
    text = str(sec)
    name = text if "object at" not in text else type(sec).__name__
    kind, dims = "generic", {}
    for candidate, attrs in (("I", ("h", "b", "tw", "tf")), ("RHS", ("h", "b", "t")),
                             ("CHS", ("D", "T"))):  # fmt: skip
        found = _dims(sec, *attrs)
        if found is not None:
            kind, dims = candidate, found
            break
    if kind == "generic":
        dims = _dims(sec, "h", "b") or {}
    return ProfileInfo(name, type(sec).__name__, kind, dims, float(getattr(sec, "A", 0.0)))


def _profile_record(info: ProfileInfo, index: int) -> dict[str, Any]:
    return {
        "name": info.name,
        "type": info.type,
        "kind": info.kind,
        "A": info.area,
        "h": info.depth,
        "color": _PROFILE_COLORS[index % len(_PROFILE_COLORS)],
        "rings": [[list(p) for p in ring] for ring in section_outline(info)],
    }


# ------------------------------------------------------------------------------ geometry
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


def _global_unit(ld: Any, dim: int) -> np.ndarray:
    unit = np.zeros(dim)
    unit[{"x": 0, "y": 1, "z": 2}[LoadDirection.coerce(ld.dir).value]] = 1.0
    return unit


def _is_local(ld: Any) -> bool:
    return CoordinateSystem.coerce(ld.coords) is CoordinateSystem.LOCAL


def _local_load(loads: Sequence[Any], axes: np.ndarray) -> np.ndarray:
    """Line loads of an element as local components: rows x, y, z, columns (q_start, q_end)."""
    q = np.zeros((3, 2))
    dim = axes.shape[0]
    for ld in loads:
        unit = _global_unit(ld, dim)
        local = unit if _is_local(ld) else axes @ unit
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


def _member_groups(fem: Any, members: Mapping[str, Sequence[Any]] | None, elem_idx: dict[int, int]):
    groups: list[tuple[str, list[int]]] = []
    seen: set[int] = set()
    for name, elems in (members or {}).items():
        idx = [elem_idx[id(e)] for e in elems if id(e) in elem_idx and id(e) not in seen]
        seen.update(id(fem.elements[k]) for k in idx)
        if idx:
            groups.append((str(name), idx))
    groups += [(f"element {k}", [k]) for k, e in enumerate(fem.elements) if id(e) not in seen]
    return groups


# ------------------------------------------------------------------------------ per case
def _case_loads(fem: Any, lid: Any, loads_by_elem: Mapping[int, list[Any]], geometry: list,
                node_idx: dict[int, int], dim: int, size: float) -> dict[str, Any]:  # fmt: skip
    line = []
    for k, lds in loads_by_elem.items():
        for ld in lds:
            unit = _global_unit(ld, dim)
            g = geometry[k][1].T @ unit if _is_local(ld) else unit
            q0, q1 = (float(v) * ld.f * g for v in ld.qval)
            line.append({"e": k, "q": [_num(q0), _num(q1)]})  # N/mm = kN/m
    point = []
    for ld in fem.loads:
        if hasattr(ld, "node") and ld.sid == lid:
            v = np.zeros(3 if dim == 2 else 6)
            v[: len(ld.v)] = np.asarray(ld.v, dtype=float) * ld.f
            point.append({"node": node_idx[id(ld.node)], "f": _num(v[:dim] / _KN),
                          "m": _num(v[dim:] / _KNM)})  # fmt: skip
    qmax = max((float(np.linalg.norm(q)) for ll in line for q in ll["q"]), default=0.0)
    pmax = max((float(np.linalg.norm(p["f"])) for p in point), default=0.0)
    return {
        "line": line,
        "point": point,
        "kq": 0.08 * size / qmax if qmax > 0 else 1.0,
        "kp": _FIT * size / pmax if pmax > 0 else 1.0,
    }  # fmt: skip


def _case_record(fem: Any, lid: Any, elem_idx, node_idx, geometry, comps, dim, size,
                 second_order: bool, name: str | None) -> tuple[dict[str, Any], dict[str, Any]]:  # fmt: skip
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
    reactions = [
        {
            "node": int(node),
            "f": _num(np.asarray(vec[:dim]) / _KN),
            "m": _num(np.asarray(vec[dim:]) / _KNM),
        }  # fmt: skip
        for node, vec in sorted(fem.reactions(lid, second_order).items())
    ]
    fmax = max((abs(x) for r in reactions for x in r["f"]), default=0.0)
    umax = float(np.abs(u).max()) if u.size else 0.0
    fit = {
        "deflection": _FIT * size / umax if umax > 0 else 1.0,
        "diagram": {c: _FIT * size / p if p > 0 else 1.0 for c, p in peak.items()},
        "reaction": _FIT * size / fmax if fmax > 0 else 1.0,
    }  # fmt: skip
    case = {"id": cid, "name": f"{cid}: {name}" if name else cid, "u": [_num(r) for r in u],
            "forces": forces, "reactions": reactions,
            "loads": _case_loads(fem, lid, loads_by_elem, geometry, node_idx, dim, size)}  # fmt: skip
    return case, fit


def build_data(
    fem: Any,
    members: Mapping[str, Sequence[Any]] | None = None,
    load_names: Mapping[Any, str] | None = None,
    second_order: bool = False,
    title: str = "Results",
) -> dict[str, Any]:
    """JSON-able description of the solved model."""
    dim = fem.dim
    comps = _COMPONENTS_2D if dim == 2 else _COMPONENTS_3D
    node_idx = {id(n): k for k, n in enumerate(fem.nodes)}
    elem_idx = {id(e): k for k, e in enumerate(fem.elements)}
    coords = np.array([n.coord for n in fem.nodes], dtype=float)
    size = float(np.linalg.norm(coords.max(axis=0) - coords.min(axis=0))) or 1.0
    groups = _member_groups(fem, members, elem_idx)
    member_of = {k: g for g, (_, idx) in enumerate(groups) for k in idx}

    elements, dirs, geometry = [], {c: [] for c in comps}, []
    profile_index: dict[ProfileInfo, int] = {}
    profiles: list[dict[str, Any]] = []
    for k, el in enumerate(fem.elements):
        length, axes = _local_axes(el, dim)
        geometry.append((length, axes))
        info = profile_info(el.section)
        key = (info.name, info.type, info.kind, tuple(sorted(info.dims.items())), info.area)
        if key not in profile_index:
            profile_index[key] = len(profiles)
            profiles.append(_profile_record(info, len(profiles)))
        elements.append({"n": [node_idx[id(n)] for n in el.nodes], "m": member_of[k],
                         "L": length, "s": profile_index[key], "ax": axes.tolist()})  # fmt: skip
        for c in comps:
            axis, sign = _DIRECTION[c]
            dirs[c].append(_num(sign * axes[axis]))

    cases, fit = [], {}
    for lid in _solved_case_ids(fem, second_order):
        case, case_fit = _case_record(fem, lid, elem_idx, node_idx, geometry, comps, dim, size,
                                      second_order, (load_names or {}).get(lid))  # fmt: skip
        cases.append(case)
        fit[case["id"]] = case_fit

    depth = max((p["h"] for p in profiles), default=0.0)
    return {
        "title": title,
        "dim": dim,
        "size": size,
        "nodes": [_num(c) for c in coords],
        "elements": elements,
        "members": [name for name, _ in groups],
        "member_elements": [idx for _, idx in groups],
        "components": {c: {"unit": u, "label": lbl} for c, (_, u, lbl) in comps.items()},
        "dirs": dirs,
        "cases": cases,
        "fit": fit,
        "section_fit": _SECTION_FIT * size / depth if depth > 0 else 1.0,
        "colors": {
            **COLORS,
            "comp": {c: COLORS["comp"][c] for c in comps},
            "hatch": {c: COLORS["tension"] if c in _TENSION_HATCH else COLORS["comp"][c]
                      for c in comps},
        },  # fmt: skip
        "signed": list(_SIGNED),
        "profiles": profiles,
        "arc": _ARC * size,
        "reaction_names": (["Fx", "Fy", "Fz"][:dim], ["Mz"] if dim == 2 else ["Mx", "My", "Mz"]),
    }  # fmt: skip
