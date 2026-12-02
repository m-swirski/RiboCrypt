// Select-page UMAP, extra colourings (app v2 phase 3, features spec 10): colour by a gene, a library metric or
// the QC grade, and axis titles with their meaning. Extends the canvas renderer of umap_canvas.js without changing
// it: the instance methods are wrapped, a colouring is one more column of the renderer's data.
//
// Server -> client, custom message "rcUmapExtra" {id, op}:
//   "options" {n, metrics: [{id, label}], grade, axes: [{axis, label, tip, rows}], ctx: {id, label}, active}
//   "column"  {column: {id, label, type: "num" | "cat", b64 (one byte per library, payload order; 255 = no value for
//             "num"), lo, hi, min, max, unit, scale, note, back, levels, missing, colors}}
//   "status"  {kind: "error" | "ok", text}        "ctx" {ctx}
// Client -> server: input <id>_extra {kind: "gene" | "metric" | "grade" | "off", value, nonce}.
(function (root) {
  "use strict";
  var api = root.RcUmap || null;

  function bytesFromBase64(s) {
    if (typeof atob === "function") {
      var bin = atob(s), out = new Uint8Array(bin.length);
      for (var i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
      return out;
    }
    return new Uint8Array(Buffer.from(s, "base64"));   // node (tests)
  }

  // Column message -> column object of the renderer. Throws when the vector does not fit the UMAP on screen.
  function makeColumn(msg, n) {
    var bytes = bytesFromBase64(msg.b64 || "");
    if (bytes.length !== n) throw new Error("The colouring has " + bytes.length + " values, the UMAP " + n + " libraries");
    if (msg.type === "cat") {
      var levels = [].concat(msg.levels || []), counts = new Int32Array(levels.length), codes = new Int32Array(n);
      for (var i = 0; i < n; i++) { if (bytes[i] >= levels.length) throw new Error("Unknown category code"); codes[i] = bytes[i]; counts[bytes[i]]++; }
      return { id: msg.id, label: msg.label, type: "cat", levels: levels, missing: msg.missing == null ? -1 : msg.missing, codes: codes,
        counts: counts, colors: [].concat(msg.colors || []), note: msg.note || "", extra: true };
    }
    return { id: msg.id, label: msg.label, type: "num", unit: msg.unit || "", scale: msg.scale || "linear", lo: msg.lo, hi: msg.hi,
      min: msg.min, max: msg.max, q: bytes, note: msg.note || "", back: msg.back || "", extra: true };
  }

  // Own colours of a categorical column (QC grade): replaces the palette colours of its real levels.
  function applyColumnColours(buckets) {
    var c = buckets && buckets.column;
    if (!c || c.type !== "cat" || !c.colors || !c.colors.length) return false;
    for (var k = 0; k < buckets.names.length; k++) {
      var j = c.levels.indexOf(buckets.names[k]);
      if (j >= 0 && j !== c.missing && c.colors[j]) buckets.colors[k] = c.colors[j];
    }
    return true;
  }

  // Value shown in the hover for a back-transformed column ("log10p1": CPM from log10(CPM + 1))
  function backValue(column, q) {
    if (q === 255 || column.back !== "log10p1") return null;
    return Math.max(0, Math.pow(10, column.lo + (column.hi - column.lo) * q / 254) - 1);
  }

  function axisCaption(axes, shown) {
    if (!axes || !axes.length) return [];
    return shown.map(function (k) { return axes.filter(function (a) { return a.axis === k + 1; })[0]; }).filter(Boolean);
  }

  var X = { bytesFromBase64: bytesFromBase64, makeColumn: makeColumn, applyColumnColours: applyColumnColours, backValue: backValue,
    axisCaption: axisCaption, PREFIX: "x:" };
  if (typeof module !== "undefined" && module.exports) module.exports = X;
  if (api) api.extra = X;
  if (typeof document === "undefined" || !api) return;

  // ------------------------------------------------------------------ widget glue
  // ?colour_gene=<symbol> colours on arrival. Read now: the app rewrites the URL while it starts.
  var urlGene = null;
  try { var q0 = new URLSearchParams(root.location.search); urlGene = (q0.get("colour_gene") || q0.get("color_gene") || "").trim().slice(0, 60) || null; } catch (e) { urlGene = null; }
  function el(tag, cls, text) { var e = document.createElement(tag); if (cls) e.className = cls; if (text != null) e.textContent = text; return e; }
  function isExtra(id) { return typeof id === "string" && id.indexOf(X.PREFIX) === 0; }
  function bar(w) { return document.getElementById(w.id + "_extra_bar"); }

  function setStatus(w, kind, text) {
    var b = bar(w); if (!b) return;
    var s = b.querySelector(".rc-umap-extra-status");
    s.className = "rc-umap-extra-status" + (kind ? " rc-umap-extra-" + kind : "");
    s.textContent = text || "";
    w.root.classList.toggle("rc-umap-busy", kind === "busy");
    w.root.dataset.extra = kind || "";
  }

  function request(w, kind, value, label) {
    if (!(root.Shiny && Shiny.setInputValue)) return;
    if (kind !== "off") { w.extraPending = { kind: kind, value: value, at: performance.now() }; setStatus(w, "busy", "Loading " + (label || value) + " ..."); }
    Shiny.setInputValue(w.id + "_extra", { kind: kind, value: value || "", nonce: Date.now() + Math.random() }, { priority: "event" });
  }

  function fillOptions(w) {
    var sel = w.colourSelect, o = w.extraOptions; if (!o || !w.data) return;
    Array.prototype.slice.call(sel.querySelectorAll("optgroup[data-extra]")).forEach(function (g) { sel.removeChild(g); });
    var before = Array.prototype.slice.call(sel.children).filter(function (g) { return g.label === "Selection"; })[0] || null;
    var group = function (label, items) {
      if (!items.length) return;
      var g = el("optgroup"); g.label = label; g.dataset.extra = "1";
      items.forEach(function (it) { var op = el("option", null, it.label); op.value = it.id; g.appendChild(op); });
      sel.insertBefore(g, before);
    };
    var gene = w.data.columns.filter(function (c) { return c.id === "x:gene"; })[0];
    group("Gene", gene ? [{ id: "x:gene", label: gene.label + " (log10 CPM)" }] : []);
    group("Library quality and metrics", (o.grade ? [{ id: "x:grade", label: "QC grade (A to D)" }] : []).concat(o.metrics || []));
    sel.value = w.colorBy;
  }

  function renderAxes(w) {
    var axes = w.extraOptions && w.extraOptions.axes, shown = w.data ? axisCaption(axes, w.axes) : [];
    if (!shown.length) return;
    var cap = w.caption; cap.innerHTML = ""; cap.classList.add("rc-umap-axis-caption");
    var detail = el("div", "rc-umap-axis-detail"); detail.style.display = "none";
    shown.forEach(function (a, i) {
      var t = el("button", "rc-umap-axis-title"); t.type = "button"; t.title = a.tip; t.setAttribute("aria-label", a.tip);
      t.appendChild(el("span", "rc-umap-axis-name", "UMAP " + a.axis + (i === 0 ? " →" : " ↑")));
      t.appendChild(el("span", "rc-umap-axis-label", a.label));
      // phones have no hover: a tap shows the same text below
      t.addEventListener("click", function () {
        var open = detail.style.display !== "none" && detail.dataset.axis === String(a.axis);
        detail.style.display = open ? "none" : ""; detail.dataset.axis = String(a.axis); detail.textContent = a.tip;
      });
      cap.appendChild(t);
    });
    cap.appendChild(detail);
  }

  function addColumn(w, msg) {
    var t0 = performance.now(), col = makeColumn(msg, w.data.n);
    w.data.columns = w.data.columns.filter(function (c) { return c.id !== col.id; }).concat([col]);
    fillOptions(w);
    w.setColour(col.id, false);
    w.metrics.extra_ms = Math.round((performance.now() - t0) * 10) / 10;
    w.metrics.extra_round_ms = w.extraPending ? Math.round(performance.now() - w.extraPending.at) : null;
    w.metrics.extra_n = (w.metrics.extra_n || 0) + 1;
    w.extraPending = null;
    setStatus(w, "ok", "");
    w.root.dataset.extraColumn = col.id + "|" + col.label;
  }

  function enhance(w) {
    if (!w || w.extraBound) return w;
    w.extraBound = true;
    var setData = w.setData, recolour = w.recolour, renderLegend = w.renderLegend, showTip = w.showTip, set = w.set;
    w.setData = function () { var r = setData.apply(this, arguments); this.extraOptions = null; this.caption.classList.remove("rc-umap-axis-caption"); setStatus(this, "", ""); return r; };
    w.recolour = function () {
      var r = recolour.apply(this, arguments);
      if (applyColumnColours(this.buckets)) this.renderLegend();
      return r;
    };
    w.renderLegend = function () {
      var r = renderLegend.apply(this, arguments), c = this.buckets && this.buckets.column;
      if (c && c.extra && c.note) {
        var notes = this.legend.querySelectorAll(".rc-umap-legend-note"), note = c.type === "num" ? notes[0] : null;
        if (!note) { note = el("div", "rc-umap-legend-note"); this.legend.appendChild(note); }
        note.textContent = c.note;
      }
      return r;
    };
    w.showTip = function (i) {
      var r = showTip.apply(this, arguments), c = this.buckets && this.buckets.column;
      if (c && c.extra && c.type === "num" && c.back) {
        var v = backValue(c, c.q[i]);
        if (v != null) { var row = el("div", "rc-umap-tip-row"); row.appendChild(el("span", "rc-umap-tip-key", "CPM")); row.appendChild(el("span", null, "≈ " + api.formatNumber(v))); this.tip.appendChild(row); }
      }
      return r;
    };
    w.set = function (msg) { var r = set.apply(this, arguments); if (msg && msg.axes) renderAxes(this); return r; };
    // A colouring that is not on the client yet is asked from the server; the renderer's own handler must not run
    // (it would fall back to the first column), so the event is stopped on its way down.
    w.toolbar.addEventListener("change", function (ev) {
      if (ev.target !== w.colourSelect) return;
      var id = w.colourSelect.value;
      if (!isExtra(id)) { if (isExtra(w.colorBy)) request(w, "off"); setStatus(w, "", ""); return; }
      if (w.data && w.data.columns.some(function (c) { return c.id === id; })) return;
      ev.stopPropagation();
      var label = w.colourSelect.options[w.colourSelect.selectedIndex].textContent;
      w.colourSelect.value = w.colorBy;
      if (id === "x:grade") request(w, "grade", "", label); else request(w, "metric", id.replace(/^x:metric:/, ""), label);
    }, true);
    var b = bar(w);
    if (b) {
      var input = b.querySelector(".rc-umap-extra-gene"), go = function () {
        var v = input.value.trim();
        if (!v) { setStatus(w, "error", "Type a gene symbol first."); return; }
        request(w, "gene", v, v);
      };
      b.querySelector(".rc-umap-extra-go").addEventListener("click", go);
      input.addEventListener("keydown", function (ev) { if (ev.key === "Enter") { ev.preventDefault(); go(); input.blur(); } });
      b.querySelector(".rc-umap-extra-ctx").addEventListener("click", function () { if (w.extraCtx) request(w, "gene", w.extraCtx.id, w.extraCtx.label); });
    }
    return w;
  }

  function setCtx(w, ctx) {
    w.extraCtx = ctx && ctx.id ? ctx : null;
    var b = bar(w); if (!b) return;
    var btn = b.querySelector(".rc-umap-extra-ctx");
    btn.style.display = w.extraCtx ? "" : "none";
    btn.textContent = w.extraCtx ? "Colour by " + w.extraCtx.label : "";
  }

  function handle(msg) {
    var w = enhance(api.instance(msg.id)); if (!w) return;
    if (msg.op === "options") {
      w.extraOptions = msg; setCtx(w, msg.ctx); fillOptions(w); renderAxes(w);
      if (urlGene && !msg.active) { var g = urlGene; urlGene = null; request(w, "gene", g, g); }
    }
    else if (msg.op === "ctx") setCtx(w, msg.ctx);
    else if (msg.op === "status") { w.extraPending = null; setStatus(w, msg.kind, msg.text); }
    else if (msg.op === "column") {
      try {
        if (!w.data) throw new Error("The UMAP is not drawn yet");
        addColumn(w, msg.column);
      } catch (e) { w.extraPending = null; setStatus(w, "error", e.message + ": try again."); }
    }
  }

  function boot() {
    Array.prototype.forEach.call(document.querySelectorAll(".rc-umap"), function (node) { enhance(api.instance(node.id)); });
    if (root.Shiny && Shiny.addCustomMessageHandler && !X.handler) { X.handler = true; Shiny.addCustomMessageHandler("rcUmapExtra", handle); }
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot); else boot();
  if (root.jQuery) root.jQuery(document).on("shiny:connected", boot);
})(typeof window !== "undefined" ? window : globalThis);
