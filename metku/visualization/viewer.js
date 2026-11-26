// Browser side of the metku result viewer. buildTraces/resolve mirror result_viewer.py.
"use strict";

function resolve(data, st) {
  const ids = data.cases.map((c) => c.id);
  const kase = st.case === null || st.case === undefined ? ids[0] : String(st.case);
  if (!ids.includes(kase)) throw new Error("unknown load case " + kase);
  const comp = st.component === undefined ? null : st.component;
  if (comp !== null && !(comp in data.components)) throw new Error("unknown component " + comp);
  const fit = data.fit[kase];
  const num = (v, auto) => (v === null || v === undefined ? auto : Number(v));
  return {
    case: kase,
    show_deflection: !!st.show_deflection,
    deflection_scale: num(st.deflection_scale, fit.deflection),
    show_reactions: !!st.show_reactions,
    component: comp,
    show_diagram: !!st.show_diagram,
    show_values: !!st.show_values,
    diagram_scale: num(st.diagram_scale, comp ? fit.diagram[comp] : 1.0),
  };
}

function Lines(dim) {
  this.dim = dim;
  this.c = Array.from({ length: dim }, () => []);
}
Lines.prototype.segment = function (...pts) {
  for (const p of pts) for (let k = 0; k < this.dim; k++) this.c[k].push(p[k]);
  for (let k = 0; k < this.dim; k++) this.c[k].push(null);
};

function mkTrace(dim, c, extra) {
  const t = { type: dim === 2 ? "scatter" : "scatter3d" };
  "xyz".slice(0, dim).split("").forEach((a, k) => (t[a] = c[k]));
  return Object.assign(t, extra);
}

const add = (a, b, s = 1) => a.map((v, i) => v + s * b[i]);

function buildTraces(data, st) {
  const dim = data.dim;
  const nodes = data.nodes;
  const kase = data.cases.find((c) => c.id === st.case);
  const elems = data.elements;
  const traces = [];

  const und = new Lines(dim);
  for (const e of elems) und.segment(nodes[e.n[0]], nodes[e.n[1]]);
  traces.push(mkTrace(dim, und.c, { mode: "lines", name: "Undeformed", hoverinfo: "skip",
    line: { color: "#6b7280", width: 3 } }));

  const def = new Lines(dim);
  if (st.show_deflection) {
    for (const e of elems) {
      def.segment(...e.n.map((i) => add(nodes[i], kase.u[i], st.deflection_scale)));
    }
  }
  traces.push(mkTrace(dim, def.c, { mode: "lines", name: "Deformed shape", hoverinfo: "skip",
    line: { color: "#2563eb", width: 3, dash: "dash" } }));

  const outline = new Lines(dim), hatch = new Lines(dim);
  const hover = Array.from({ length: dim }, () => []), hoverText = [];
  const label = Array.from({ length: dim }, () => []), labelText = [], labelHover = [];
  const comp = st.component;
  const active = comp !== null && (st.show_diagram || st.show_values);
  let name = comp || "Diagram";
  const color = "#dc2626";
  if (active) {
    const unit = data.components[comp].unit;
    const labelName = data.components[comp].label;
    const scale = st.show_diagram ? st.diagram_scale : 0.0;
    const stations = [];
    elems.forEach((e, k) => {
      const [xi, vals] = kase.forces[comp][k];
      const p0 = nodes[e.n[0]], p1 = nodes[e.n[1]];
      const dir = data.dirs[comp][k];
      const base = xi.map((x) => p0.map((v, d) => v + x * (p1[d] - v)));
      const pos = base.map((b, a) => b.map((v, d) => v + scale * vals[a] * dir[d]));
      stations.push({ pos, xi, vals });
      if (st.show_diagram) {
        for (let a = 0; a < xi.length; a++) hatch.segment(base[a], pos[a]);
        for (let a = 0; a < xi.length - 1; a++) outline.segment(pos[a], pos[a + 1]);
      }
      for (let a = 0; a < xi.length; a++) {
        for (let d = 0; d < dim; d++) hover[d].push(pos[a][d]);
        hoverText.push(`${data.members[e.m]}, element ${k}<br>x = ${(xi[a] * e.L).toFixed(0)} mm` +
          `<br>${comp} = ${vals[a].toFixed(3)} ${unit}`);
      }
    });
    let peak = 0;
    for (const s of stations) for (const v of s.vals) peak = Math.max(peak, Math.abs(v));
    const threshold = 0.05 * peak;
    if (st.show_values) {
      for (let g = 0; g < data.members.length; g++) {
        const cand = [];
        stations.forEach((s, k) => {
          if (elems[k].m === g) for (let a = 0; a < s.xi.length; a++) cand.push([s, a]);
        });
        if (!cand.length) continue;
        let hi = cand[0], lo = cand[0];
        for (const c of cand) {
          if (c[0].vals[c[1]] > hi[0].vals[hi[1]]) hi = c;
          if (c[0].vals[c[1]] < lo[0].vals[lo[1]]) lo = c;
        }
        for (const [s, a] of hi === lo ? [hi] : [hi, lo]) {
          const v = s.vals[a];
          if (Math.abs(v) <= threshold || v === 0) continue;
          for (let d = 0; d < dim; d++) label[d].push(s.pos[a][d]);
          labelText.push(v.toFixed(2));
          labelHover.push(`${labelName}: ${v.toFixed(3)} ${unit}`);
        }
      }
    }
    name = `${comp} [${unit}]`;
  }
  traces.push(mkTrace(dim, outline.c, { mode: "lines", name: `${name} diagram`, hoverinfo: "skip",
    line: { color, width: 3 } }));
  traces.push(mkTrace(dim, hatch.c, { mode: "lines", name: `${name} hatch`, hoverinfo: "skip",
    showlegend: false, line: { color, width: 1 } }));
  traces.push(mkTrace(dim, hover, { mode: "markers", name: `${name} stations`, text: hoverText,
    hoverinfo: "text", showlegend: false, marker: { size: 4, color, opacity: 0.5 } }));
  traces.push(mkTrace(dim, label, { mode: "markers+text", name: `${name} values`, text: labelText,
    hovertext: labelHover, hoverinfo: "text", textposition: "top center", showlegend: false,
    marker: { size: 6, color } }));

  const arrows = new Lines(dim);
  const rx = Array.from({ length: dim }, () => []), rtext = [];
  if (st.show_reactions) {
    const kLen = data.fit[kase.id].reaction;
    const [fnames, mnames] = data.reaction_names;
    const unit = (a) => Array.from({ length: dim }, (_, i) => (i === a ? 1 : 0));
    for (const r of kase.reactions) {
      const node = nodes[r.node];
      r.f.forEach((f, a) => {
        if (Math.abs(f) < 1e-9) return;
        const length = kLen * Math.abs(f), sign = f > 0 ? 1 : -1;
        arrows.segment(add(node, unit(a), -sign * length), node);
        const head = 0.25 * length;
        for (let b = 0; b < dim; b++) {
          if (b === a) continue;
          for (const s of [1, -1]) {
            arrows.segment(node, add(add(node, unit(a), -sign * head), unit(b), s * 0.4 * head));
          }
        }
      });
      for (let d = 0; d < dim; d++) rx[d].push(node[d]);
      rtext.push(fnames.map((n, i) => `${n} = ${r.f[i].toFixed(2)} kN`)
        .concat(mnames.map((n, i) => `${n} = ${r.m[i].toFixed(2)} kNm`)).join("<br>"));
    }
  }
  traces.push(mkTrace(dim, arrows.c, { mode: "lines", name: "Support reactions", hoverinfo: "skip",
    line: { color: "#16a34a", width: 4 } }));
  traces.push(mkTrace(dim, rx, { mode: "markers", name: "Support reactions values", text: rtext,
    hoverinfo: "text", showlegend: false, marker: { size: 8, color: "#16a34a", symbol: "square" } }));
  return traces;
}

// ------------------------------------------------------------------------------ UI
function initViewer(payload) {
  const { data, layout } = payload;
  const $ = (id) => document.getElementById(id);
  const state = Object.assign({ case: null, show_deflection: true, deflection_scale: null,
    show_reactions: false, component: null, show_diagram: true, show_values: true,
    diagram_scale: null }, payload.state);
  const diagScales = {};
  if (state.component && state.diagram_scale !== null) diagScales[state.component] = state.diagram_scale;
  const SPAN = 3; // sliders: scale = auto-fit * 10^v, v in [-SPAN, SPAN]
  let kase = state.case === null ? data.cases[0].id : String(state.case);
  state.case = kase;

  const fmt = (v) => (v === 0 ? "0" : Number(v.toPrecision(4)).toString());
  const fitOf = (which) => {
    const f = data.fit[kase];
    return which === "deflection" ? f.deflection : state.component ? f.diagram[state.component] : 1;
  };

  function syncControls() {
    const r = resolve(data, state);
    for (const [which, key] of [["deflection", "deflection_scale"], ["diagram", "diagram_scale"]]) {
      const fit = fitOf(which), v = r[key];
      $(which + "-num").value = fmt(v);
      $(which + "-slider").value = v > 0 && fit > 0 ? Math.max(-SPAN, Math.min(SPAN, Math.log10(v / fit))) : -SPAN;
      $(which + "-mult").textContent = fit > 0 && v > 0 ? "x" + fmt(v / fit) + " of auto-fit" : "";
    }
    $("diagram-unit").textContent = state.component ? "mm per " + data.components[state.component].unit : "";
    $("diagram-box").classList.toggle("disabled", !state.component);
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
  bind("show-deflection", "show_deflection");
  bind("show-reactions", "show_reactions");
  bind("show-diagram", "show_diagram");
  bind("show-values", "show_values");

  for (const [which, key] of [["deflection", "deflection_scale"], ["diagram", "diagram_scale"]]) {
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
    state.deflection_scale = null; state.diagram_scale = null;
    for (const k of Object.keys(diagScales)) delete diagScales[k];
    render();
  };
  render(true);
  window.metkuViewer = { data, state, render, buildTraces, resolve };
}

if (typeof module !== "undefined") module.exports = { resolve, buildTraces };
