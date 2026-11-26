// Controls of the metku result viewer: state handling, sliders, plotly rendering.
"use strict";

function initViewer(payload) {
  const { data, layout } = payload;
  const $ = (id) => document.getElementById(id);
  const state = Object.assign({ case: null, show_deflection: true, deflection_scale: null,
    show_reactions: false, show_loads: true, show_sections: false, section_scale: null,
    component: null, show_diagram: true, show_values: true, diagram_scale: null }, payload.state);
  const SPAN = 3; // sliders: scale = auto-fit * 10^v, v in [-SPAN, SPAN]
  const SCALES = [["deflection", "deflection_scale"], ["diagram", "diagram_scale"],
    ["section", "section_scale"]];
  const diagScales = {}; // diagram scale remembered per component
  if (state.component && state.diagram_scale !== null) diagScales[state.component] = state.diagram_scale;
  let kase = state.case === null ? data.cases[0].id : String(state.case);
  state.case = kase;

  const fmt = (v) => (v === 0 ? "0" : Number(v.toPrecision(4)).toString());
  const fitOf = (which) => {
    const f = data.fit[kase];
    if (which === "deflection") return f.deflection;
    if (which === "section") return data.section_fit;
    return state.component ? f.diagram[state.component] : 1;
  };

  function syncControls() {
    const r = resolve(data, state);
    for (const [which, key] of SCALES) {
      const fit = fitOf(which), v = r[key];
      $(which + "-num").value = fmt(v);
      $(which + "-slider").value = v > 0 && fit > 0 ? Math.max(-SPAN, Math.min(SPAN, Math.log10(v / fit))) : -SPAN;
      $(which + "-mult").textContent = fit > 0 && v > 0 ? "x" + fmt(v / fit) + " of auto-fit" : "";
    }
    $("diagram-unit").textContent = state.component ? "mm per " + data.components[state.component].unit : "";
    $("diagram-box").classList.toggle("disabled", !state.component);
    $("section-box").classList.toggle("disabled", !state.show_sections);
  }

  function render(first) {
    const r = resolve(data, state);
    syncControls();
    const traces = buildTraces(data, r);
    if (first) Plotly.newPlot("plot", traces, layout, { responsive: true });
    else Plotly.react("plot", traces, layout, { responsive: true });
  }

  const sel = $("case");
  for (const c of data.cases) sel.add(new Option(c.name, c.id));
  sel.value = kase;
  sel.onchange = () => { kase = state.case = sel.value; render(); };

  const radios = $("components");
  const addRadio = (value, text) => {
    const label = document.createElement("label");
    const input = document.createElement("input");
    input.type = "radio"; input.name = "component"; input.value = value;
    input.checked = (state.component || "") === value;
    input.onchange = () => {
      if (state.component) diagScales[state.component] = state.diagram_scale;
      state.component = value === "" ? null : value;
      state.diagram_scale = state.component && state.component in diagScales ? diagScales[state.component] : null;
      render();
    };
    label.append(input, " " + text);
    radios.append(label);
  };
  addRadio("", "none");
  for (const c of Object.keys(data.components)) addRadio(c, c);

  const bind = (id, key) => { $(id).checked = !!state[key]; $(id).onchange = () => { state[key] = $(id).checked; render(); }; };
  for (const [id, key] of [["show-deflection", "show_deflection"], ["show-reactions", "show_reactions"],
    ["show-loads", "show_loads"], ["show-sections", "show_sections"],
    ["show-diagram", "show_diagram"], ["show-values", "show_values"]]) bind(id, key);

  for (const [which, key] of SCALES) {
    $(which + "-slider").oninput = (ev) => {
      state[key] = fitOf(which) * Math.pow(10, Number(ev.target.value));
      render();
    };
    $(which + "-num").onchange = (ev) => {
      const v = Number(ev.target.value);
      state[key] = Number.isFinite(v) && v >= 0 ? v : null;
      render();
    };
  }
  $("autofit").onclick = () => {
    for (const [, key] of SCALES) state[key] = null;
    for (const k of Object.keys(diagScales)) delete diagScales[k];
    render();
  };
  render(true);
  window.metkuViewer = { data, state, render, buildTraces, resolve };
}
