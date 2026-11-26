"""Interactive result viewer: deflections, one force/moment component, reactions, loads, sections.

Layout of the package (each module has one job, dependencies point down):

* ``result_viewer`` (this module): ``ResultViewer`` facade, HTML assembly.
* ``traces``: data dict + state -> plotly traces. ``primitives``: arrows, arcs, polylines.
* ``state``: ``ResultViewState``. ``sections``: profile -> outline rings (pure geometry).
* ``model_data``: the one adapter from a solved raami ``FEMModelBuilder`` to the data dict.
* ``viewer_traces.js`` (same algorithm as ``traces``, kept equal by a test), ``viewer_ui.js``
  (controls), ``viewer_template.html``.

Units shown: mm, kN, kNm. N tension positive, M sagging positive.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from metku.visualization.model_data import build_data
from metku.visualization.state import ResultViewState
from metku.visualization.traces import build_layout, build_traces

_HERE = Path(__file__).parent


def _plotly() -> Any:
    try:
        import plotly.graph_objects as go
    except ImportError as err:  # pragma: no cover - depends on the environment
        raise ImportError(
            "the result viewer needs plotly: pip install metku[viz]  (or pip install plotly)"
        ) from err
    return go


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
        script = "\n".join((_HERE / n).read_text(encoding="utf-8")
                           for n in ("viewer_traces.js", "viewer_ui.js"))  # fmt: skip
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


__all__ = ["ResultViewState", "ResultViewer", "build_data", "build_layout", "build_traces"]
