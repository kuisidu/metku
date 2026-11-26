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
    show_loads: st.show_loads === undefined ? true : !!st.show_loads,
    show_sections: !!st.show_sections,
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
const norm = (a) => Math.hypot(...a);

function perp(d) {
  if (d.length === 2) return [-d[1], d[0]];
  let k = 0;
  for (let i = 1; i < 3; i++) if (Math.abs(d[i]) < Math.abs(d[k])) k = i;
  const ref = [0, 0, 0];
  ref[k] = 1;
  const p = [d[1] * ref[2] - d[2] * ref[1], d[2] * ref[0] - d[0] * ref[2], d[0] * ref[1] - d[1] * ref[0]];
  const n = norm(p);
  return p.map((v) => v / n);
}

function barbs(lines, tip, d, h) {
  const p = perp(d);
  for (const s of [1, -1]) lines.segment(tip, add(add(tip, d, -h), p, s * 0.4 * h));
}

function arrow(lines, tail, head) {
  const v = head.map((x, i) => x - tail[i]);
  const len = norm(v);
  if (len > 0) {
    lines.segment(tail, head);
    barbs(lines, head, v.map((x) => x / len), 0.25 * len);
  }
}

function arc(lines, centre, axis, sign, r) {
  const [i, j] = [[1, 2], [2, 0], [0, 1]][axis];
  const n = 20, pts = [];
  for (let k = 0; k <= n; k++) {
    const t = (sign * k * 1.5 * Math.PI) / n;
    const p = centre.slice();
    p[i] += r * Math.cos(t);
    p[j] += r * Math.sin(t);
    pts.push(p);
  }
  lines.segment(...pts);
  const a = pts[n], b = pts[n - 1];
  const d = a.map((x, k) => x - b[k]);
  const len = norm(d);
  barbs(lines, a, d.map((x) => x / len), 0.35 * r);
  return pts[0];
}

function lineText(q0, q1) {
  const parts = [];
  q0.forEach((u, a) => {
    const v = q1[a];
    if (Math.max(Math.abs(u), Math.abs(v)) > 1e-12) {
      const val = Math.abs(u - v) < 1e-9 ? u.toFixed(2) : `${u.toFixed(2)}..${v.toFixed(2)}`;
      parts.push(`q${"xyz"[a]}=${val}`);
    }
  });
  return parts.join(", ") + " kN/m";
}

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

  const outline = new Lines(dim), hatch = new Lines(dim), hatchNeg = new Lines(dim);
  const hover = Array.from({ length: dim }, () => []), hoverText = [];
  const label = Array.from({ length: dim }, () => []), labelText = [], labelHover = [];
  const comp = st.component;
  const active = comp !== null && (st.show_diagram || st.show_values);
  let name = comp || "Diagram";
  const colors = data.colors;
  const color = comp ? colors.comp[comp] : "#6b7280";
  const hatchColor = comp ? colors.hatch[comp] : "#6b7280";
  const signed = comp !== null && data.signed.includes(comp);
  if (active) {
    const unit = data.components[comp].unit;
    const labelName = data.components[comp].label;
    const scale = st.show_diagram ? st.diagram_scale : 0.0;
    const extremes = {};
    for (let g = 0; g < data.members.length; g++) {
      const allv = [];
      elems.forEach((e, k) => { if (e.m === g) allv.push(...kase.forces[comp][k][1]); });
      if (allv.length) extremes[g] = [Math.max(...allv), Math.min(...allv)];
    }
    const stations = [];
    elems.forEach((e, k) => {
      const [xi, vals] = kase.forces[comp][k];
      const p0 = nodes[e.n[0]], p1 = nodes[e.n[1]];
      const dir = data.dirs[comp][k];
      const base = xi.map((x) => p0.map((v, d) => v + x * (p1[d] - v)));
      const pos = base.map((b, a) => b.map((v, d) => v + scale * vals[a] * dir[d]));
      stations.push({ pos, xi, vals });
      if (st.show_diagram) {
        for (let a = 0; a < xi.length; a++) (signed && vals[a] < 0 ? hatchNeg : hatch).segment(base[a], pos[a]);
        for (let a = 0; a < xi.length - 1; a++) outline.segment(pos[a], pos[a + 1]);
      }
      const [hiM, loM] = extremes[e.m];
      for (let a = 0; a < xi.length; a++) {
        for (let d = 0; d < dim; d++) hover[d].push(pos[a][d]);
        hoverText.push(`${data.members[e.m]}, element ${k}<br>x = ${(xi[a] * e.L).toFixed(0)} mm` +
          `<br>${comp} = ${vals[a].toFixed(3)} ${unit}` +
          `<br>member max = ${hiM.toFixed(3)}, min = ${loM.toFixed(3)} ${unit}`);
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
  const tensionHatch = hatchColor === colors.tension;
  traces.push(mkTrace(dim, hatch.c, { mode: "lines", name: tensionHatch ? "Tension side" : `${name} hatch`,
    hoverinfo: "skip", showlegend: !!(active && st.show_diagram && tensionHatch),
    line: { color: hatchColor, width: 1 } }));
  traces.push(mkTrace(dim, hover, { mode: "markers", name: `${name} stations`, text: hoverText,
    hoverinfo: "text", showlegend: false, marker: { size: 4, color, opacity: 0.5 } }));
  traces.push(mkTrace(dim, label, { mode: "markers+text", name: `${name} values`, text: labelText,
    hovertext: labelHover, hoverinfo: "text", textposition: "top center", showlegend: false,
    marker: { size: 6, color } }));

  const arrows = new Lines(dim);
  const rx = Array.from({ length: dim }, () => []), rtext = [];
  const rl = Array.from({ length: dim }, () => []), rlText = [];
  const unitVec = (a) => Array.from({ length: dim }, (_, i) => (i === a ? 1 : 0));
  const pushAt = (arr, p) => { for (let d = 0; d < dim; d++) arr[d].push(p[d]); };
  if (st.show_reactions) {
    const kLen = data.fit[kase.id].reaction;
    const [fnames, mnames] = data.reaction_names;
    for (const r of kase.reactions) {
      const node = nodes[r.node];
      r.f.forEach((f, a) => {
        if (Math.abs(f) < 1e-9) return;
        const tail = add(node, unitVec(a), -kLen * f);
        arrow(arrows, tail, node);
        pushAt(rl, tail);
        rlText.push(`${fnames[a]} = ${f.toFixed(2)} kN`);
      });
      r.m.forEach((m, i) => {
        if (Math.abs(m) < 1e-9) return;
        pushAt(rl, arc(arrows, node, dim === 2 ? 2 : i, m > 0 ? 1 : -1, data.arc));
        rlText.push(`${mnames[i]} = ${m.toFixed(2)} kNm`);
      });
      pushAt(rx, node);
      rtext.push(fnames.map((n, i) => `${n} = ${r.f[i].toFixed(2)} kN`)
        .concat(mnames.map((n, i) => `${n} = ${r.m[i].toFixed(2)} kNm`)).join("<br>"));
    }
  }
  const rcolor = colors.reaction;
  traces.push(mkTrace(dim, arrows.c, { mode: "lines", name: "Support reactions", hoverinfo: "skip",
    line: { color: rcolor, width: 4 } }));
  traces.push(mkTrace(dim, rx, { mode: "markers", name: "Support reactions values", text: rtext,
    hoverinfo: "text", showlegend: false, marker: { size: 8, color: rcolor, symbol: "square" } }));
  traces.push(mkTrace(dim, hatchNeg.c, { mode: "lines", name: "Compression side", hoverinfo: "skip",
    showlegend: !!(active && st.show_diagram && signed), line: { color: colors.compression, width: 1 } }));
  traces.push(mkTrace(dim, rl, { mode: "text", name: "Support reaction labels", text: rlText,
    textposition: "top center", hoverinfo: "skip", showlegend: false, textfont: { color: rcolor } }));

  const lcolor = colors.load;
  const ll = new Lines(dim), lx = Array.from({ length: dim }, () => []), ltext = [];
  if (st.show_loads) {
    const loads = kase.loads;
    const [fnames, mnames] = data.reaction_names;
    const seen = new Set();
    for (const ld of loads.line) {
      const e = elems[ld.e];
      const p0 = nodes[e.n[0]], p1 = nodes[e.n[1]];
      const [q0, q1] = ld.q;
      const tails = [];
      for (const xi of [0, 0.5, 1]) {
        const p = p0.map((v, d) => v + xi * (p1[d] - v));
        const q = q0.map((v, d) => v + xi * (q1[d] - v));
        if (norm(q) < 1e-12) continue;
        const tail = add(p, q, -loads.kq);
        arrow(ll, tail, p);
        tails.push(tail);
      }
      if (tails.length > 1) ll.segment(...tails);
      const text = lineText(q0, q1);
      const key = e.m + "|" + text;
      if (tails.length && !seen.has(key)) {
        seen.add(key);
        pushAt(lx, tails[Math.floor(tails.length / 2)]);
        ltext.push(text);
      }
    }
    for (const pl of loads.point) {
      const node = nodes[pl.node];
      if (norm(pl.f) > 1e-12) {
        const tail = add(node, pl.f, -loads.kp);
        arrow(ll, tail, node);
        pushAt(lx, tail);
        ltext.push(pl.f.map((v, i) => [fnames[i], v]).filter(([, v]) => Math.abs(v) > 1e-12)
          .map(([n, v]) => `${n}=${v.toFixed(2)}`).join(", ") + " kN");
      }
      pl.m.forEach((m, i) => {
        if (Math.abs(m) < 1e-12) return;
        pushAt(lx, arc(ll, node, dim === 2 ? 2 : i, m > 0 ? 1 : -1, data.arc));
        ltext.push(`${mnames[i]}=${m.toFixed(2)} kNm`);
      });
    }
  }
  traces.push(mkTrace(dim, ll.c, { mode: "lines", name: "Applied loads", hoverinfo: "skip",
    line: { color: lcolor, width: 2 } }));
  traces.push(mkTrace(dim, lx, { mode: "text", name: "Applied load values", text: ltext,
    textposition: "top center", hoverinfo: "skip", showlegend: false, textfont: { color: lcolor } }));
  if (st.show_sections) {
    const amax = Math.max(0, ...data.profiles.map((p) => p.A)) || 1;
    data.profiles.forEach((p, i) => {
      const seg = new Lines(dim), mid = Array.from({ length: dim }, () => []), text = [];
      elems.forEach((e, k) => {
        if (e.s !== i) return;
        const p0 = nodes[e.n[0]], p1 = nodes[e.n[1]];
        seg.segment(p0, p1);
        pushAt(mid, p0.map((v, d) => (v + p1[d]) / 2));
        text.push(`${data.members[e.m]}, element ${k}<br>${p.name} (${p.type})` +
          `<br>A = ${p.A.toFixed(0)} mm², depth = ${p.h.toFixed(0)} mm`);
      });
      const width = 2 + 10 * Math.sqrt(p.A / amax);
      traces.push(mkTrace(dim, seg.c, { mode: "lines", name: `${p.name} (${p.type}, A=${p.A.toFixed(0)} mm²)`,
        hoverinfo: "skip", line: { color: p.color, width } }));
      traces.push(mkTrace(dim, mid, { mode: "markers", name: `${p.name} hover`, text,
        hoverinfo: "text", showlegend: false, marker: { size: 8, color: p.color, opacity: 0.01 } }));
    });
  }
  return traces;
}

// ------------------------------------------------------------------------------ UI
function initViewer(payload) {
  const { data, layout } = payload;
  const $ = (id) => document.getElementById(id);
  const state = Object.assign({ case: null, show_deflection: true, deflection_scale: null,
    show_reactions: false, show_loads: true, component: null, show_diagram: true, show_values: true,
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
  bind("show-loads", "show_loads");
  bind("show-sections", "show_sections");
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
