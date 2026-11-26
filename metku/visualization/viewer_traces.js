// Trace builders of the metku result viewer: same algorithm and trace order as traces.py.
"use strict";

function resolve(data, st) {
  const ids = data.cases.map((c) => c.id);
  const kase = st.case === null || st.case === undefined ? ids[0] : String(st.case);
  if (!ids.includes(kase)) throw new Error("unknown load case " + kase);
  const comp = st.component === undefined ? null : st.component;
  if (comp !== null && !(comp in data.components)) throw new Error("unknown component " + comp);
  const fit = data.fit[kase];
  const num = (v, auto) => (v === null || v === undefined ? auto : Number(v));
  const flag = (v, dflt) => (v === undefined ? dflt : !!v);
  return {
    case: kase,
    show_deflection: flag(st.show_deflection, false),
    deflection_scale: num(st.deflection_scale, fit.deflection),
    show_reactions: flag(st.show_reactions, false),
    show_loads: flag(st.show_loads, true),
    show_sections: flag(st.show_sections, false),
    section_scale: num(st.section_scale, data.section_fit),
    component: comp,
    show_diagram: flag(st.show_diagram, false),
    show_values: flag(st.show_values, false),
    diagram_scale: num(st.diagram_scale, comp ? fit.diagram[comp] : 1.0),
  };
}

// ------------------------------------------------------------------------ primitives
function emptyCoords(dim) { return Array.from({ length: dim }, () => []); }

function Lines(dim) { this.dim = dim; this.c = emptyCoords(dim); }
Lines.prototype.segment = function (...pts) {
  for (const p of pts) for (let k = 0; k < this.dim; k++) this.c[k].push(p[k]);
  for (let k = 0; k < this.dim; k++) this.c[k].push(null);
};
Lines.prototype.trace = function (extra) { return mkTrace(this.dim, this.c, extra); };

function Points(dim) { this.dim = dim; this.c = emptyCoords(dim); this.text = []; }
Points.prototype.add = function (p, text) {
  for (let k = 0; k < this.dim; k++) this.c[k].push(p[k]);
  this.text.push(text);
};
Points.prototype.trace = function (extra) {
  return mkTrace(this.dim, this.c, Object.assign({ text: this.text }, extra));
};

function mkTrace(dim, c, extra) {
  const t = { type: dim === 2 ? "scatter" : "scatter3d" };
  "xyz".slice(0, dim).split("").forEach((a, k) => (t[a] = c[k]));
  return Object.assign(t, extra);
}

const add = (a, b, s = 1) => a.map((v, i) => v + s * b[i]);
const norm = (a) => Math.hypot(...a);
const mid = (a, b) => a.map((v, i) => (v + b[i]) / 2);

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
  const d = pts[n].map((x, k) => x - pts[n - 1][k]);
  barbs(lines, pts[n], d.map((x) => x / norm(d)), 0.35 * r);
  return pts[0];
}

const momentAxis = (dim, i) => (dim === 2 ? 2 : i);
const sign = (v) => (v > 0 ? 1 : -1);
const NEUTRAL = "#6b7280";
const LABEL_MIN = 0.05;

// ------------------------------------------------------------------------------ layers
function modelLayers(data, nodes, kase, st) {
  const dim = data.dim;
  const und = new Lines(dim), def = new Lines(dim);
  for (const e of data.elements) und.segment(nodes[e.n[0]], nodes[e.n[1]]);
  if (st.show_deflection) {
    for (const e of data.elements) {
      def.segment(...e.n.map((i) => add(nodes[i], kase.u[i], st.deflection_scale)));
    }
  }
  return [
    und.trace({ mode: "lines", name: "Undeformed", hoverinfo: "skip", line: { color: NEUTRAL, width: 3 } }),
    def.trace({ mode: "lines", name: "Deformed shape", hoverinfo: "skip",
      line: { color: "#2563eb", width: 3, dash: "dash" } }),
  ];
}

function diagramLayers(data, nodes, kase, st) {
  const dim = data.dim, elems = data.elements, comp = st.component, colors = data.colors;
  const color = comp ? colors.comp[comp] : NEUTRAL;
  const hatchColor = comp ? colors.hatch[comp] : NEUTRAL;
  const signed = comp !== null && data.signed.includes(comp);
  const tension = hatchColor === colors.tension;
  const active = comp !== null && (st.show_diagram || st.show_values);
  const outline = new Lines(dim), hatch = new Lines(dim), hatchNeg = new Lines(dim);
  const hover = new Points(dim), labels = new Points(dim);
  let name = comp || "Diagram";
  if (active) {
    const unit = data.components[comp].unit;
    const scale = st.show_diagram ? st.diagram_scale : 0.0;
    const extremes = {};
    data.member_elements.forEach((idx, g) => {
      const allv = [];
      for (const k of idx) allv.push(...kase.forces[comp][k][1]);
      if (allv.length) extremes[g] = [Math.max(...allv), Math.min(...allv)];
    });
    const stations = [];
    elems.forEach((e, k) => {
      const [xi, vals] = kase.forces[comp][k];
      const p0 = nodes[e.n[0]], p1 = nodes[e.n[1]], dir = data.dirs[comp][k];
      const base = xi.map((x) => p0.map((v, d) => v + x * (p1[d] - v)));
      const pos = base.map((b, a) => b.map((v, d) => v + scale * vals[a] * dir[d]));
      stations.push({ pos, xi, vals });
      if (st.show_diagram) {
        for (let a = 0; a < xi.length; a++) (signed && vals[a] < 0 ? hatchNeg : hatch).segment(base[a], pos[a]);
        for (let a = 0; a < xi.length - 1; a++) outline.segment(pos[a], pos[a + 1]);
      }
      const [hiM, loM] = extremes[e.m];
      for (let a = 0; a < xi.length; a++) {
        hover.add(pos[a], `${data.members[e.m]}, element ${k}<br>x = ${(xi[a] * e.L).toFixed(0)} mm` +
          `<br>${comp} = ${vals[a].toFixed(3)} ${unit}` +
          `<br>member max = ${hiM.toFixed(3)}, min = ${loM.toFixed(3)} ${unit}`);
      }
    });
    let peak = 0;
    for (const s of stations) for (const v of s.vals) peak = Math.max(peak, Math.abs(v));
    if (st.show_values) {
      for (const idx of data.member_elements) {
        const cand = [];
        for (const k of idx) for (let a = 0; a < stations[k].xi.length; a++) cand.push([stations[k], a]);
        if (!cand.length) continue;
        let hi = cand[0], lo = cand[0];
        for (const c of cand) {
          if (c[0].vals[c[1]] > hi[0].vals[hi[1]]) hi = c;
          if (c[0].vals[c[1]] < lo[0].vals[lo[1]]) lo = c;
        }
        for (const [s, a] of hi === lo ? [hi] : [hi, lo]) {
          const v = s.vals[a];
          if (Math.abs(v) > LABEL_MIN * peak && v !== 0) labels.add(s.pos[a], v.toFixed(2));
        }
      }
    }
    name = `${comp} [${unit}]`;
  }
  const showHatch = !!(active && st.show_diagram);
  return {
    outline: outline.trace({ mode: "lines", name: `${name} diagram`, hoverinfo: "skip", line: { color, width: 3 } }),
    hatch: hatch.trace({ mode: "lines", name: tension ? "Tension side" : `${name} hatch`, hoverinfo: "skip",
      showlegend: showHatch && tension, line: { color: hatchColor, width: 1 } }),
    hatchNeg: hatchNeg.trace({ mode: "lines", name: "Compression side", hoverinfo: "skip",
      showlegend: showHatch && signed, line: { color: colors.compression, width: 1 } }),
    hover: hover.trace({ mode: "markers", name: `${name} stations`, hoverinfo: "text", showlegend: false,
      marker: { size: 4, color, opacity: 0.5 } }),
    labels: labels.trace({ mode: "markers+text", name: `${name} values`, hoverinfo: "skip",
      textposition: "top center", showlegend: false, marker: { size: 6, color } }),
  };
}

function reactionLayers(data, nodes, kase, st) {
  const dim = data.dim, color = data.colors.reaction;
  const arrows = new Lines(dim), anchors = new Points(dim), labels = new Points(dim);
  if (st.show_reactions) {
    const kLen = data.fit[kase.id].reaction;
    const [fnames, mnames] = data.reaction_names;
    for (const r of kase.reactions) {
      const node = nodes[r.node];
      r.f.forEach((f, a) => {
        if (Math.abs(f) < 1e-9) return;
        const tail = add(node, Array.from({ length: dim }, (_, i) => (i === a ? 1 : 0)), -kLen * f);
        arrow(arrows, tail, node);
        labels.add(tail, `${fnames[a]} = ${f.toFixed(2)} kN`);
      });
      r.m.forEach((m, i) => {
        if (Math.abs(m) < 1e-9) return;
        labels.add(arc(arrows, node, momentAxis(dim, i), sign(m), data.arc), `${mnames[i]} = ${m.toFixed(2)} kNm`);
      });
      anchors.add(node, fnames.map((n, i) => `${n} = ${r.f[i].toFixed(2)} kN`)
        .concat(mnames.map((n, i) => `${n} = ${r.m[i].toFixed(2)} kNm`)).join("<br>"));
    }
  }
  return {
    arrows: arrows.trace({ mode: "lines", name: "Support reactions", hoverinfo: "skip", line: { color, width: 4 } }),
    nodes: anchors.trace({ mode: "markers", name: "Support reactions values", hoverinfo: "text",
      showlegend: false, marker: { size: 8, color, symbol: "square" } }),
    labels: labels.trace({ mode: "text", name: "Support reaction labels", hoverinfo: "skip",
      textposition: "top center", showlegend: false, textfont: { color } }),
  };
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

function loadLayers(data, nodes, kase, st) {
  const dim = data.dim, color = data.colors.load;
  const lines = new Lines(dim), labels = new Points(dim);
  if (st.show_loads) {
    const loads = kase.loads, elems = data.elements;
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
        arrow(lines, tail, p);
        tails.push(tail);
      }
      if (tails.length > 1) lines.segment(...tails);
      const text = lineText(q0, q1), key = e.m + "|" + text;
      if (tails.length && !seen.has(key)) {
        seen.add(key);
        labels.add(tails[Math.floor(tails.length / 2)], text);
      }
    }
    for (const pl of loads.point) {
      const node = nodes[pl.node];
      if (norm(pl.f) > 1e-12) {
        const tail = add(node, pl.f, -loads.kp);
        arrow(lines, tail, node);
        labels.add(tail, pl.f.map((v, i) => [fnames[i], v]).filter(([, v]) => Math.abs(v) > 1e-12)
          .map(([n, v]) => `${n}=${v.toFixed(2)}`).join(", ") + " kN");
      }
      pl.m.forEach((m, i) => {
        if (Math.abs(m) < 1e-12) return;
        labels.add(arc(lines, node, momentAxis(dim, i), sign(m), data.arc), `${mnames[i]}=${m.toFixed(2)} kNm`);
      });
    }
  }
  return [
    lines.trace({ mode: "lines", name: "Applied loads", hoverinfo: "skip", line: { color, width: 2 } }),
    labels.trace({ mode: "text", name: "Applied load values", hoverinfo: "skip",
      textposition: "top center", showlegend: false, textfont: { color } }),
  ];
}

// 3D: true end view (local y, z). 2D: width along the member, depth across it.
function glyphFrame(dim, ax) { return dim === 3 ? [ax[1], ax[2]] : [ax[0], ax[1]]; }

function sectionLayers(data, nodes, st) {
  const dim = data.dim, elems = data.elements;
  const amax = Math.max(0, ...data.profiles.map((p) => p.A)) || 1;
  const out = [];
  data.profiles.forEach((p, i) => {
    const members = new Lines(dim), hover = new Points(dim), glyphs = new Lines(dim);
    elems.forEach((e, k) => {
      if (e.s !== i) return;
      const p0 = nodes[e.n[0]], p1 = nodes[e.n[1]];
      members.segment(p0, p1);
      hover.add(mid(p0, p1), `${data.members[e.m]}, element ${k}<br>${p.name} (${p.type})` +
        `<br>A = ${p.A.toFixed(0)} mm², depth = ${p.h.toFixed(0)} mm`);
    });
    for (const idx of data.member_elements) {
      const e = elems[idx[Math.floor(idx.length / 2)]];
      if (e.s !== i) continue;
      const centre = mid(nodes[e.n[0]], nodes[e.n[1]]);
      const [eu, ev] = glyphFrame(dim, e.ax);
      for (const ring of p.rings) {
        glyphs.segment(...ring.map(([u, v]) => add(add(centre, eu, st.section_scale * u), ev, st.section_scale * v)));
      }
    }
    out.push(
      members.trace({ mode: "lines", hoverinfo: "skip", name: `${p.name} (${p.type}, A=${p.A.toFixed(0)} mm²)`,
        line: { color: p.color, width: 2 + 10 * Math.sqrt(p.A / amax) } }),
      hover.trace({ mode: "markers", name: `${p.name} hover`, hoverinfo: "text", showlegend: false,
        marker: { size: 8, color: p.color, opacity: 0.01 } }),
      glyphs.trace({ mode: "lines", name: `${p.name} section`, hoverinfo: "skip", showlegend: false,
        line: { color: "#111827", width: 2 } }),
    );
  });
  return out;
}

function buildTraces(data, st) {
  const nodes = data.nodes;
  const kase = data.cases.find((c) => c.id === st.case);
  const diagram = diagramLayers(data, nodes, kase, st);
  const reactions = reactionLayers(data, nodes, kase, st);
  const [loadLines, loadLabels] = loadLayers(data, nodes, kase, st);
  const traces = [
    ...modelLayers(data, nodes, kase, st),
    diagram.outline, diagram.hatch, diagram.hover, diagram.labels,
    reactions.arrows, reactions.nodes, diagram.hatchNeg, reactions.labels,
    loadLines, loadLabels,
  ];
  if (st.show_sections) traces.push(...sectionLayers(data, nodes, st));
  return traces;
}

if (typeof module !== "undefined") module.exports = { resolve, buildTraces };
