# 08 - Interactive result viewer

## Intent
One interactive view of an analysed model: deflections, one internal-force component at a time
(diagram and/or values) and support reactions, with user-adjustable scale factors. Builds on the
existing deformed-shape plot (`Raami.plot_deflection`, `FEMModelBuilder.draw(deformed=...)`: node
displacement times a scale factor, straight between nodes).

## Decisions (confirmed)
- Plotly, interactive HTML output. Optional extra `viz` (`pip install metku[viz]`); plotly is imported
  lazily, plain `pip install -e .` and import-linter are unaffected.
- 2D and 3D. 2D components: N, V, M. 3D: N, Vy, Vz, T, My, Mz.
- Controls: load case/combination dropdown; checkbox "support reactions"; radio "none / one
  component"; checkboxes "diagram" and "values"; separate sliders for deflection scale and diagram
  scale (log, relative to the auto-fit factor, plus a numeric box) and an auto-fit button.
- Values: min/max label per member, hover on every station.
- Sign conventions: N tension positive, M sagging positive; moments are drawn on the tension side
  (Mz: -local y, My: +local z); N, V, T along +local y (Vz, T along +local z).

## Design
- `metku/visualization/result_viewer.py` (new package, depends on nothing else in metku except
  `framefem.interface` enums). Input is duck-typed: a `FEMModelBuilder` (`frame.fem`) plus optional
  members for grouping (`ResultViewer.from_raami(frame)`).
- `build_data()` turns solved results into a JSON-able dict (raami units, shown in mm, kN, kNm).
  Diagram stations come from the element end forces plus equilibrium with the line loads
  (parabolic M under distributed load); end values are the solver's.
- `build_traces(data, state)` (Python) and the identical algorithm in `viewer_template.html` (JS)
  produce the plotly traces. `ResultViewer.figure(state)` gives a `go.Figure` for notebooks/static
  export; `ResultViewer.write_html(path)` writes a standalone page whose controls re-render in the
  browser (no server). `ResultViewState` holds/validates the control state.
- demo `examples/demo_result_visualizer.py` (portal truss frame).

## Tests (headless)
- Stations match solver end forces; hand-calculated beam (M = qL^2/8, V = qL/2) in 2D; 3D cantilever
  (sign of My/Vz, torsion, reactions).
- State validation (single component, unknown case/component rejected, scale handling), trace content
  per state (reactions toggle, diagram vs values, scales change geometry linearly).
- HTML generation contains data and controls; python and JS builders agree (skipped without node).
- Demo script runs headless and writes HTML.

## Risks
- Python/JS duplication of the trace builder: guarded by the cross-check test.
- Nodal-only deformed shape (as in the existing plot); accurate at nodes, fine for meshed members.

## Update: module split and section view
`metku/visualization/` is split by responsibility, dependencies pointing down (enforced by two
import-linter contracts: decoupled from raami/sections/eurocodes/..., and internal layers):
`result_viewer` (facade, HTML) > `traces` (data -> plotly traces, layer functions) | `model_data` (the
only adapter from a solved `FEMModelBuilder`, incl. profile recognition) > `primitives` | `sections`
(pure outline geometry: `ProfileInfo` -> rings, generic fallback) | `state`. JS mirrors `traces`
(`viewer_traces.js`) with the controls in `viewer_ui.js`; a test keeps Python and JS traces equal.
Section view: members coloured/thickness-coded by profile (legend: name, type, area; hover), plus the
real outline (I, RHS/SHS, CHS, generic) at the middle of every member, with its own drawing scale
slider. 3D: true end view in the local y-z plane; 2D: turned into the model plane (width along the
member, depth across). Both demos share the same viewer API; no logic lives in the examples.
