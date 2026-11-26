"""Result viewer: stations, state handling, traces, HTML output and the JS/Python twin check."""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import raami_helpers  # noqa: F401  (import order/backend bootstrap)
from metku.raami.fem_bridge import BeamElement3D, FEMModelBuilder, LineLoad, PointLoad
from metku.visualization import ResultViewer, ResultViewState
from metku.visualization import result_viewer as rv
from raami_helpers import portal_frame, simply_supported_beam, solve

go = pytest.importorskip("plotly.graph_objects")
JS = Path(rv.__file__).with_name("viewer_traces.js")


class Mat:
    young, nu, density = 210000.0, 0.3, 7.85e-6


class Sec:
    A = 5000.0
    I = [8.0e6, 2.0e6]  # noqa: E741
    It = 3.0e6


def beam_viewer():
    f, _ = simply_supported_beam(L=6000.0, q=-10.0, nel=6)
    solve(f)
    return f, ResultViewer.from_raami(f)


def cantilever_3d():
    """Tapered line loads in y and z (global and local) plus an eccentric tip load on a tilted beam."""
    fem = FEMModelBuilder()
    a, b = fem.add_node(0.0, 0.0, 0.0), fem.add_node(2000.0, 1000.0, 500.0)
    ref = fem.add_node(0.0, 0.0, 1.0)
    el = BeamElement3D(a, b, Sec, Mat, nref=ref)
    fem.add_element(el)
    fem.add_support(1, 0, [0, 1, 2, 3, 4, 5])
    fem.add_load(LineLoad(1, el, (0, 1), (-3.0, -7.0), "z"))
    fem.add_load(LineLoad(1, el, (0, 1), (2.0, 5.0), "y", "local"))
    fem.add_load(LineLoad(1, el, (0, 1), (1.0, 1.0), "x", "local"))
    fem.add_load(PointLoad(1, b, [500.0, -800.0, 300.0, 4.0e5, -2.0e5, 1.5e5], 1.0))
    fem.add_loadcase(1, 1)
    fem.linear_statics(1)
    return fem


# ----------------------------------------------------------------------------- data
def test_simply_supported_beam_diagrams_match_hand_calculation():
    f, viewer = beam_viewer()
    case = viewer.data["cases"][0]
    m = np.concatenate([np.array(v) for _, v in case["forces"]["M"]])
    v = np.concatenate([np.array(v) for _, v in case["forces"]["V"]])
    assert m.max() == pytest.approx(10.0 * 6000.0**2 / 8 / 1e6, rel=1e-9)  # sagging positive, kNm
    assert v[0] == pytest.approx(30.0, rel=1e-9) and v[-1] == pytest.approx(-30.0, rel=1e-9)
    assert np.allclose(case["forces"]["N"][0][1], 0.0, atol=1e-9)


def test_portal_station_values_reproduce_solver_end_forces():
    f, _, _ = portal_frame()
    solve(f)
    viewer = ResultViewer.from_raami(f)
    case = viewer.data["cases"][0]
    keys = {"N": "fx", "V": "fz", "M": "my"}
    for k, el in enumerate(f.fem.elements):
        fint = el.fint[0]
        for comp, key in keys.items():
            scale = 1e3 if comp != "M" else 1e6
            _, vals = case["forces"][comp][k]
            assert vals[0] * scale == pytest.approx(fint[key][0], abs=1e-6 * scale)
            end = fint[key][1]
            assert vals[-1] * scale == pytest.approx(end, abs=1e-6 * scale + 1e-9 * abs(end))


def test_3d_station_values_reproduce_solver_end_forces():
    fem = cantilever_3d()
    viewer = ResultViewer(fem)
    assert viewer.components == ["N", "Vy", "Vz", "T", "My", "Mz"]
    case = viewer.data["cases"][0]
    fint = fem.elements[0].fint[1]
    for comp, key in {"N": "fx", "Vy": "fy", "Vz": "fz", "T": "mx", "My": "my", "Mz": "mz"}.items():
        scale = 1e6 if comp in ("T", "My", "Mz") else 1e3
        xi, vals = case["forces"][comp][0]
        assert len(xi) == 11
        for end in (0, -1):
            assert vals[end] * scale == pytest.approx(fint[key][end], rel=1e-9, abs=1e-6 * scale)


def test_reactions_and_fit_factors():
    f, viewer = beam_viewer()
    case = viewer.data["cases"][0]
    assert sum(r["f"][1] for r in case["reactions"]) == pytest.approx(60.0, rel=1e-9)
    size = viewer.data["size"]
    umax = np.abs(np.array(case["u"])).max()
    assert viewer.data["fit"][case["id"]]["deflection"] * umax == pytest.approx(0.1 * size)


def test_unsolved_load_cases_are_not_offered():
    f, viewer = beam_viewer()
    f.fem.add_loadcase(1, "never solved")
    assert ResultViewer.from_raami(f).case_ids == viewer.case_ids


# ----------------------------------------------------------------------------- state
def test_state_validation():
    _, viewer = beam_viewer()
    with pytest.raises(ValueError, match="unknown component"):
        viewer.traces(ResultViewState(component="Mz"))  # not a 2D component
    with pytest.raises(ValueError, match="unknown load case"):
        viewer.traces(ResultViewState(case="nope"))
    with pytest.raises(ValueError, match="deflection_scale"):
        viewer.traces(ResultViewState(deflection_scale=-1.0))
    resolved = ResultViewState(component="M").resolve(viewer.data)
    fit = viewer.data["fit"][viewer.case_ids[0]]
    assert resolved["deflection_scale"] == fit["deflection"]
    assert resolved["diagram_scale"] == fit["diagram"]["M"]


def test_components_2d_and_3d():
    _, viewer = beam_viewer()
    assert viewer.components == ["N", "V", "M"]
    assert ResultViewer(cantilever_3d()).data["dim"] == 3


# ---------------------------------------------------------------------------- traces
def n_points(trace):
    return sum(v is not None for v in trace["x"])


def test_control_state_decides_what_is_drawn():
    _, viewer = beam_viewer()
    und, defl, outline, hatch, hover, labels, arrows, rlabels, *_ = viewer.traces(
        ResultViewState(show_deflection=False)
    )
    assert n_points(defl) == n_points(outline) == n_points(hover) == n_points(arrows) == 0

    traces = viewer.traces(ResultViewState(component="M", show_reactions=True))
    und, defl, outline, hatch, hover, labels, arrows, rlabels, *_ = traces
    assert n_points(defl) > 0 and n_points(outline) > 0 and n_points(hatch) > 0
    assert n_points(arrows) > 0 and len(rlabels["text"]) == 2
    assert "45.00" in labels["text"]  # max moment label; end moments are zero and not labelled
    assert any("M = 45.000 kNm" in t for t in hover["text"])

    # values only: no diagram geometry, labels sit on the member axis
    _, _, outline, hatch, hover, labels, *_ = viewer.traces(
        ResultViewState(component="M", show_diagram=False)
    )
    assert n_points(outline) == n_points(hatch) == 0
    assert set(np.round(labels["y"], 9)) == {0.0} and n_points(hover) > 0

    # diagram only: no labels
    labels = viewer.traces(ResultViewState(component="M", show_values=False))[5]
    assert labels["text"] == []

    # neither diagram nor values: nothing for the component
    t = viewer.traces(ResultViewState(component="M", show_diagram=False, show_values=False))
    assert n_points(t[2]) == n_points(t[4]) == 0


def test_one_component_at_a_time():
    _, viewer = beam_viewer()
    for comp in viewer.components:
        hover = viewer.traces(ResultViewState(component=comp))[4]
        assert all(t.split("<br>")[2].startswith(f"{comp} = ") for t in hover["text"])


def test_scale_factors_act_linearly_and_independently():
    _, viewer = beam_viewer()

    def pts(**kw):
        t = viewer.traces(ResultViewState(component="M", **kw))
        return np.array([v for v in t[1]["y"] if v is not None]), np.array(
            [v for v in t[2]["y"] if v is not None]
        )

    d0, g0 = pts(deflection_scale=0.0, diagram_scale=0.0)
    d1, g1 = pts(deflection_scale=10.0, diagram_scale=0.5)
    d2, g2 = pts(deflection_scale=20.0, diagram_scale=1.0)
    assert np.allclose(d2 - d0, 2 * (d1 - d0)) and np.allclose(g2 - g0, 2 * (g1 - g0))
    d3, g3 = pts(deflection_scale=10.0, diagram_scale=1.0)
    assert np.allclose(d3, d1) and np.allclose(g3, g2)  # sliders do not affect each other
    assert np.abs(d1 - d0).max() > 0 and np.abs(g1 - g0).max() > 0


def test_moments_are_drawn_on_the_tension_side():
    _, viewer = beam_viewer()
    outline = viewer.traces(ResultViewState(component="M", diagram_scale=1.0))[2]
    ys = [y for y in outline["y"] if y is not None]
    assert min(ys) == pytest.approx(-45.0)  # sagging beam: diagram below the axis


def test_reaction_arrows_point_at_the_supports():
    _, viewer = beam_viewer()
    t = viewer.traces(ResultViewState(show_reactions=True))
    xs, ys = t[6]["x"], t[6]["y"]
    # first shaft ends at the support node (0, 0); the load acts upwards, so the tail is below
    assert (xs[1], ys[1]) == (0.0, 0.0) and ys[0] < 0


def test_3d_traces():
    viewer = ResultViewer(cantilever_3d())
    traces = viewer.traces(ResultViewState(component="Vz", show_reactions=True))
    assert all(t["type"] == "scatter3d" and "z" in t for t in traces)
    assert n_points(traces[2]) > 0 and n_points(traces[6]) > 0
    assert len(traces[7]["text"][0].split("<br>")) == 6  # Fx Fy Fz Mx My Mz
    viewer.figure(ResultViewState(component="Mz"))


def test_figure_is_a_plotly_figure_with_equal_axes():
    _, viewer = beam_viewer()
    fig = viewer.figure(ResultViewState(component="V"))
    assert isinstance(fig, go.Figure) and len(fig.data) == 12
    assert fig.layout.yaxis.scaleanchor == "x"


# ------------------------------------------------------------------------------ HTML
def test_html_contains_data_controls_and_valid_payload(tmp_path):
    f, viewer = beam_viewer()
    path = viewer.write_html(tmp_path / "out.html", ResultViewState(component="N"), "cdn")
    html = path.read_text(encoding="utf-8")
    for control in ("id=\"case\"", "id=\"components\"", "id=\"show-reactions\"", "id=\"show-diagram\"",
                    "id=\"show-values\"", "id=\"deflection-slider\"", "id=\"diagram-slider\"",
                    "id=\"autofit\""):  # fmt: skip
        assert control in html
    assert "__" not in html.replace("__proto__", "").split("<script>")[0]
    blob = html.split('type="application/json">')[1].split("</script>")[0]
    payload = json.loads(blob.replace("<\\/", "</"))
    assert payload["state"]["component"] == "N" and payload["data"]["cases"]
    assert "cdn.plot.ly" in html
    with pytest.raises(ValueError):
        viewer.to_html(include_plotlyjs="nope")


def test_inline_html_is_self_contained(tmp_path):
    _, viewer = beam_viewer()
    html = viewer.write_html(tmp_path / "inline.html").read_text(encoding="utf-8")
    assert 'src="https://cdn.plot.ly' not in html and "Plotly" in html and len(html) > 1_000_000


# ------------------------------------------------------------------- JS twin check
@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_js_and_python_builders_agree(tmp_path):
    cases = [(beam_viewer()[1], [
        ResultViewState(),
        ResultViewState(component="M", show_reactions=True),
        ResultViewState(component="V", show_diagram=False, deflection_scale=3.0),
        ResultViewState(component="N", show_values=False, diagram_scale=0.25),
        ResultViewState(show_sections=True, component="M"),
    ]), (ResultViewer(cantilever_3d()), [
        ResultViewState(component="Mz", show_reactions=True),
        ResultViewState(component="My", show_deflection=False),
        ResultViewState(show_sections=True, component="Vz"),
    ])]  # fmt: skip
    jobs = []
    for viewer, states in cases:
        for st in states:
            resolved = st.resolve(viewer.data)
            jobs.append({"data": viewer.data, "state": resolved,
                         "py": json.loads(json.dumps(rv.build_traces(viewer.data, resolved)))})  # fmt: skip
    (tmp_path / "jobs.json").write_text(json.dumps(jobs))
    script = tmp_path / "run.js"
    script.write_text(
        "const {buildTraces, resolve} = require(process.argv[2]);"
        "const jobs = JSON.parse(require('fs').readFileSync(process.argv[3]));"
        "console.log(JSON.stringify(jobs.map(j => ({js: buildTraces(j.data, j.state),"
        " res: resolve(j.data, j.state)}))));"
    )
    out = subprocess.run(
        ["node", str(script), str(JS), str(tmp_path / "jobs.json")],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert out.returncode == 0, out.stderr
    results = json.loads(out.stdout)
    for job, res in zip(jobs, results, strict=True):
        assert res["res"] == job["state"]
        assert len(res["js"]) == len(job["py"]) >= 12
        for tjs, tpy in zip(res["js"], job["py"], strict=True):
            for axis in "xyz":
                assert (axis in tjs) == (axis in tpy)
                if axis in tpy:
                    a = np.array([np.nan if v is None else v for v in tjs[axis]], dtype=float)
                    b = np.array([np.nan if v is None else v for v in tpy[axis]], dtype=float)
                    np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-9, equal_nan=True)
            assert len(tjs.get("text", [])) == len(tpy.get("text", []))


# ------------------------------------------------------------------------------ demo
def test_demo_writes_viewer_page_for_portal_truss_frame(tmp_path):
    import importlib.util

    script = Path(__file__).resolve().parents[2] / "examples" / "demo_result_visualizer.py"
    spec = importlib.util.spec_from_file_location("demo_result_visualizer", script)
    demo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(demo)
    out = tmp_path / "demo.html"
    assert demo.main(["--out", str(out), "--no-open", "--cdn"]) == 0
    html = out.read_text(encoding="utf-8")
    assert "Portal truss frame" in html
    _, viewer = demo.make_viewer()
    assert set(viewer.case_ids) >= {"1", "2", "10"}
    traces = viewer.traces(ResultViewState(case="10", component="M", show_reactions=True))
    assert n_points(traces[2]) > 0 and len(traces[7]["text"]) == 2


# ------------------------------------------------- colours, loads, labels, 3D demo
def demo3d():
    import importlib.util

    script = Path(__file__).resolve().parents[2] / "examples" / "demo_result_visualizer_3d.py"
    spec = importlib.util.spec_from_file_location("demo_result_visualizer_3d", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_3d_demo_exercises_all_components_and_is_in_equilibrium(tmp_path):
    demo = demo3d()
    fem, members = demo.build()
    viewer = ResultViewer(fem, members, title="3D portal frame")
    data = viewer.data
    case = data["cases"][0]
    for comp in ("N", "Vy", "Vz", "T", "My", "Mz"):
        assert max(abs(v) for _, vals in case["forces"][comp] for v in vals) > 0.5, comp
    nodes = np.array(data["nodes"])
    applied = np.zeros(3)
    for ld in case["loads"]["line"]:
        e = data["elements"][ld["e"]]
        length = np.linalg.norm(nodes[e["n"][1]] - nodes[e["n"][0]])
        applied += (np.array(ld["q"][0]) + np.array(ld["q"][1])) / 2 * length / 1e3
    applied += sum(np.array(p["f"]) for p in case["loads"]["point"])
    got = sum(np.array(r["f"]) for r in case["reactions"])
    np.testing.assert_allclose(got + applied, 0.0, atol=1e-6)
    assert demo.main(["--out", str(tmp_path / "d3.html"), "--no-open", "--cdn"]) == 0
    traces = viewer.traces(ResultViewState(component="Mz", show_reactions=True))
    assert all(t["type"] == "scatter3d" for t in traces)
    assert any("kNm" in t for t in traces[9]["text"])  # moment reaction label
    assert any(t.startswith("qz=-15.00") for t in traces[11]["text"])  # line load value


def test_reactions_have_values_and_moments_are_arcs():
    f, _, _ = portal_frame()
    solve(f)
    viewer = ResultViewer.from_raami(f)
    t = viewer.traces(ResultViewState(show_reactions=True, show_loads=False))
    labels = t[9]["text"]
    assert any(s.startswith("Fy = ") and s.endswith("kN") for s in labels)
    assert any(s.startswith("Mz = ") and s.endswith("kNm") for s in labels)  # fixed bases
    assert n_points(t[6]) > 40  # arcs are polylines of many points
    assert n_points(t[10]) == 0 and t[11]["text"] == []  # loads hidden


def test_loads_are_drawn_with_values_and_can_be_hidden():
    _, viewer = beam_viewer()
    shown = viewer.traces(ResultViewState())
    assert n_points(shown[10]) > 0 and shown[11]["text"] == ["qy=-10.00 kN/m"]
    hidden = viewer.traces(ResultViewState(show_loads=False))
    assert n_points(hidden[10]) == 0 and hidden[11]["text"] == []
    arrows = viewer.traces(ResultViewState())[10]
    ys = [y for y in arrows["y"] if y is not None]
    assert max(ys) == pytest.approx(0.0) and min(ys) < 0 or max(ys) > 0  # load acts downwards


def test_colours_tension_blue_compression_red_and_member_hover():
    f, _, _ = portal_frame()
    solve(f)
    viewer = ResultViewer.from_raami(f)
    colors = viewer.data["colors"]
    t = viewer.traces(ResultViewState(component="N"))
    assert (
        t[3]["line"]["color"] == colors["tension"]
        and t[8]["line"]["color"] == colors["compression"]
    )
    assert n_points(t[8]) > 0 and n_points(t[3]) == 0  # portal under gravity: all compression
    assert n_points(viewer.traces(ResultViewState(component="M"))[8]) == 0
    assert viewer.traces(ResultViewState(component="V"))[3]["line"]["color"] == colors["comp"]["V"]
    c3 = ResultViewer(demo3d().build()[0]).data["colors"]["comp"]
    assert len(set(c3.values())) >= 5 and c3["Vz"] != c3["Vy"]
    hover = viewer.traces(ResultViewState(component="M"))[4]["text"]
    assert all("member max = " in s and ", min = " in s for s in hover)


def test_section_view_colours_and_legend_by_profile():
    f, _, _ = portal_frame()  # HEA columns, IPE beam
    solve(f)
    viewer = ResultViewer.from_raami(f)
    profs = viewer.data["profiles"]
    assert sorted(p["name"] for p in profs) == ["HE 240 A", "IPE 360"]
    assert len(viewer.traces(ResultViewState())) == 12  # off: no extra traces
    t = viewer.traces(ResultViewState(show_sections=True))
    assert len(t) == 12 + 3 * len(profs)
    lines = [x for x in t[12:] if x["mode"] == "lines" and not x["name"].endswith(" section")]
    assert {x["name"].split(" (")[0] for x in lines} == {"HE 240 A", "IPE 360"}
    assert len({x["line"]["color"] for x in lines}) == 2
    hover = [s for x in t[12:] if x["mode"] == "markers" for s in x["text"]]
    assert any("IPE 360" in s and "A = " in s for s in hover)
    widths = {x["name"].split(" (")[0]: x["line"]["width"] for x in lines}
    assert widths["IPE 360"] != widths["HE 240 A"]


def test_section_view_draws_section_shapes_to_scale_in_2d_and_3d():
    f, _, _ = portal_frame()
    solve(f)
    viewer = ResultViewer.from_raami(f)
    scale = 2.0
    t = viewer.traces(ResultViewState(show_sections=True, section_scale=scale))
    glyphs = [x for x in t[12:] if x["name"].endswith(" section")]
    ibeam = next(x for x in glyphs if x["name"].startswith("IPE 360"))
    ys = np.array([v for v in ibeam["y"] if v is not None])
    assert ys.max() - ys.min() == pytest.approx(scale * 360, rel=1e-6)  # depth across the beam
    # 3D: end view in the plane perpendicular to the member
    v3 = ResultViewer(cantilever_3d())
    g = next(
        x
        for x in v3.traces(ResultViewState(show_sections=True))[12:]
        if x["name"].endswith(" section")
    )
    pts = np.array([[a, b, c] for a, b, c in zip(g["x"], g["y"], g["z"]) if a is not None])
    axis = np.array(v3.data["elements"][0]["ax"][0])
    centred = pts - pts.mean(axis=0)
    assert np.abs(centred @ axis).max() < 1e-6  # all points in the section plane
