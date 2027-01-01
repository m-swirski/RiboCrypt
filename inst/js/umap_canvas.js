// Select-page UMAP (app v2 phase 3): a small canvas renderer.
//
// One compact JSON payload per collection and embedding is fetched over HTTP (R/umap_payload.R:
// quantised coordinates, Run ids, every colour-by column). Colouring, legend, labels, hover, lasso / box
// selection, zoom and the selection-group colouring are done here; the server only receives the 0-based
// indices of the selected libraries (input <id>_selection) and the chosen colour column (<id>_color). A highlight made
// before the server confirmed the payload is kept and sent on confirmation (<id>_pending: {n, nonce, dropped?}).
//
// Server -> client: Shiny custom message "rcUmap" {id, op: "load", url, gz, key, colorBy} or
// {id, op: "set", colorBy?, axes?, selection? (indices), groups? ([{id, name, color, idx}])}.
// Look: paper Fig. 1C (small opaque points, 12 colours + grey "Other", rare categories drawn last,
// labels on a ring with leader lines, no axes box, two small axis arrows).
(function (root) {
  "use strict";

  // Paper Fig. 1C tissue palette (scripts/01za_fig1_alt_umapzoom.R), in rank order of the categories.
  var PALETTE = ["#2a6fc9", "#3f9b4f", "#4fa6a0", "#c8502c", "#e6913a", "#8b6bb8", "#e7a0a6", "#3a3a3a",
    "#d8b13a", "#9b2d5a", "#7a8c3a", "#1f8a8a"];
  var OTHER = "#c0c0c0", MISSING = "#dedede", DIMMED = "#e6e6e6", OTHER_SELECTED = "#7d7d7d";
  // Selection groups: validated 8-hue categorical order (dataviz reference palette), then repeated.
  var GROUP_PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"];
  // Sequential ramp, one hue, light -> dark.
  var SEQ_STOPS = ["#d6e3f3", "#a9c5e8", "#77a3d8", "#4a82c6", "#2a62a8", "#184682", "#0c2b57"];
  var GROUPS_ID = "__groups";
  // Abbreviations used in the INHIBITOR column of the metadata sheets
  var GLOSSARY = { chx: "cycloheximide", harr: "harringtonine", ltm: "lactimidomycin", tg: "thapsigargin", tm: "tunicamycin",
    puro: "puromycin", ani: "anisomycin", eme: "emetine" };

  function hexToRgb(h) { return [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)]; }
  function sequentialLut(n) {
    var stops = SEQ_STOPS.map(hexToRgb), out = new Array(n);
    for (var i = 0; i < n; i++) {
      var t = (n === 1 ? 0 : i / (n - 1)) * (stops.length - 1), k = Math.min(Math.floor(t), stops.length - 2), f = t - k;
      var c = [0, 1, 2].map(function (j) { return Math.round(stops[k][j] + f * (stops[k + 1][j] - stops[k][j])); });
      out[i] = "rgb(" + c[0] + "," + c[1] + "," + c[2] + ")";
    }
    return out;
  }

  // Payload -> typed arrays. Throws on an unknown schema so a stale client never draws a wrong picture.
  function decodePayload(p) {
    if (!p || p.schema !== 1) throw new Error("Unsupported UMAP payload schema");
    var n = p.n, coords = p.coords.map(function (q, k) {
      var a = new Float32Array(n);
      for (var i = 0; i < n; i++) a[i] = p.origin[k] + q[i] * p.step;
      return a;
    });
    var index = new Map();
    for (var i = 0; i < n; i++) index.set(p.runs[i], i);
    var columns = p.columns.map(function (c) {
      if (c.type === "cat") {
        var counts = new Int32Array(c.levels.length);
        for (var i = 0; i < n; i++) counts[c.codes[i]]++;
        return { id: c.id, label: c.label, type: "cat", levels: c.levels, missing: c.missing, codes: Int32Array.from(c.codes), counts: counts };
      }
      return { id: c.id, label: c.label, type: "num", unit: c.unit || "", scale: c.scale, lo: c.lo, hi: c.hi, min: c.min, max: c.max, q: Uint8Array.from(c.q) };
    });
    return { n: n, runs: p.runs, runIndex: index, coords: coords, dims: p.dims, columns: columns, hover: p.hover || [],
      axisLabels: p.axis_labels || null, collection: p.collection, embedding: p.embedding };
  }

  // Colour buckets of a column: bucket per point, colour + name + count per bucket and the draw order
  // (grey buckets first, then large to small, so rare categories stay visible).
  function colourBuckets(data, colorBy, groups, maxColours) {
    var n = data.n, bucket = new Uint16Array(n), names = [], colors = [], order = [], kind = "cat", title = "", i, col = null;
    maxColours = maxColours || PALETTE.length;
    if (colorBy === GROUPS_ID) {
      kind = "groups"; title = "Selection groups";
      names.push("No group"); colors.push(OTHER);
      (groups || []).forEach(function (g, k) {
        names.push(g.name); colors.push(g.color || GROUP_PALETTE[k % GROUP_PALETTE.length]);
        for (var j = 0; j < g.idx.length; j++) bucket[g.idx[j]] = k + 1;
      });
    } else {
      col = data.columns.filter(function (c) { return c.id === colorBy; })[0] || data.columns[0];
      title = col.label;
      if (col.type === "num") {
        kind = "num"; colors = sequentialLut(255); colors.push(MISSING);
        for (i = 0; i < n; i++) bucket[i] = col.q[i];
        order.push(255); for (i = 0; i < 255; i++) order.push(i);
      } else {
        // levels are sorted by decreasing count; the first `maxColours` real levels get a colour
        var nReal = col.levels.length - (col.missing >= 0 ? 1 : 0), top = Math.min(nReal, maxColours);
        for (i = 0; i < top; i++) { names.push(col.levels[i]); colors.push(PALETTE[i]); }
        var otherIdx = -1, missIdx = -1;
        if (nReal > top) { otherIdx = names.length; names.push("Other"); colors.push(OTHER); }
        if (col.missing >= 0) { missIdx = names.length; names.push(col.levels[col.missing]); colors.push(MISSING); }
        for (i = 0; i < n; i++) {
          var code = col.codes[i];
          bucket[i] = code === col.missing ? missIdx : (code < top ? code : otherIdx);
        }
      }
    }
    var counts = new Int32Array(colors.length);
    for (i = 0; i < n; i++) counts[bucket[i]]++;
    if (kind !== "num") {
      var grey = [], coloured = [];
      for (i = 0; i < colors.length; i++) (colors[i] === OTHER || colors[i] === MISSING ? grey : coloured).push(i);
      grey.sort(function (a, b) { return (colors[a] === MISSING ? 0 : 1) - (colors[b] === MISSING ? 0 : 1); });
      coloured.sort(function (a, b) { return counts[b] - counts[a]; });
      order = grey.concat(coloured);
    }
    // point indices sorted by draw order (counting sort) + bucket offsets
    var rank = new Int32Array(colors.length); order.forEach(function (b, r) { rank[b] = r; });
    var start = new Int32Array(order.length + 1);
    for (i = 0; i < n; i++) start[rank[bucket[i]] + 1]++;
    for (i = 0; i < order.length; i++) start[i + 1] += start[i];
    var fill = start.slice(0, order.length), sorted = new Uint32Array(n);
    for (i = 0; i < n; i++) sorted[fill[rank[bucket[i]]]++] = i;
    return { kind: kind, title: title, column: col, bucket: bucket, names: names, colors: colors, counts: counts,
      order: order, start: start, sorted: sorted };
  }

  function pointInPolygon(x, y, poly) {
    var inside = false;
    for (var i = 0, j = poly.length - 1; i < poly.length; j = i++) {
      var xi = poly[i][0], yi = poly[i][1], xj = poly[j][0], yj = poly[j][1];
      if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) inside = !inside;
    }
    return inside;
  }

  // New selection mask from a polygon (screen coordinates). mode: "replace" | "add" | "subtract".
  function selectPolygon(sx, sy, poly, previous, mode, skip) {
    var n = sx.length, out = new Uint8Array(n), i, minx = Infinity, maxx = -Infinity, miny = Infinity, maxy = -Infinity;
    poly.forEach(function (p) { minx = Math.min(minx, p[0]); maxx = Math.max(maxx, p[0]); miny = Math.min(miny, p[1]); maxy = Math.max(maxy, p[1]); });
    for (i = 0; i < n; i++) {
      var hit = !(skip && skip[i]) && sx[i] >= minx && sx[i] <= maxx && sy[i] >= miny && sy[i] <= maxy && pointInPolygon(sx[i], sy[i], poly);
      out[i] = mode === "add" ? (previous[i] || hit ? 1 : 0) : mode === "subtract" ? (previous[i] && !hit ? 1 : 0) : (hit ? 1 : 0);
    }
    return out;
  }

  // Ring labels as in the paper figure: one label per category at angle of its median point, spread so
  // neighbours keep a minimum angular gap. Returns [{name, x, y (anchor in data units), angle}].
  function ringLabelAngles(angles, minGap) {
    var idx = angles.map(function (a, i) { return i; }).sort(function (a, b) { return angles[a] - angles[b]; });
    var aa = idx.map(function (i) { return angles[i]; }), m = aa.length, it, k, d, moved;
    if (m > 1) for (it = 0; it < 500; it++) {
      moved = false;
      for (k = 1; k < m; k++) if (aa[k] - aa[k - 1] < minGap - 1e-9) { d = (minGap - aa[k] + aa[k - 1]) / 2; aa[k - 1] -= d; aa[k] += d; moved = true; }
      if (aa[0] + 2 * Math.PI - aa[m - 1] < minGap - 1e-9) { d = (minGap - (aa[0] + 2 * Math.PI - aa[m - 1])) / 2; aa[0] += d; aa[m - 1] -= d; moved = true; }
      if (!moved) break;
    }
    var out = new Array(m);
    idx.forEach(function (i, r) { out[i] = aa[r]; });
    return out;
  }

  // Index of the point with most neighbours within `radius` (a sample of 400 candidates for large categories):
  // the leader of a label ends in the main cluster of its category, not between two clusters.
  function densestPoint(xs, ys, radius) {
    var n = xs.length, stepc = Math.max(1, Math.floor(n / 400)), best = 0, bestCount = -1, r2 = radius * radius;
    for (var i = 0; i < n; i += stepc) {
      var count = 0;
      for (var j = 0; j < n; j++) { var dx = xs[i] - xs[j], dy = ys[i] - ys[j]; if (dx * dx + dy * dy <= r2) count++; }
      if (count > bestCount) { bestCount = count; best = i; }
    }
    return { index: best, share: n ? bestCount / n : 0 };
  }

  function median(values) {
    var a = Array.prototype.slice.call(values).sort(function (x, y) { return x - y; }), m = a.length >> 1;
    return a.length ? (a.length % 2 ? a[m] : (a[m - 1] + a[m]) / 2) : NaN;
  }

  function formatNumber(v) {
    if (v == null || !isFinite(v)) return "";
    var a = Math.abs(v);
    if (a >= 1e9) return (v / 1e9).toPrecision(3).replace(/\.?0+$/, "") + " B";
    if (a >= 1e6) return (v / 1e6).toPrecision(3).replace(/\.?0+$/, "") + " M";
    if (a >= 1e4) return Math.round(v).toLocaleString("en-US");
    if (a >= 100 || Number.isInteger(v)) return String(Math.round(v * 10) / 10);
    return String(Number(v.toPrecision(3)));
  }

  // Value of a quantised numeric column (approximate: 254 steps between the colour limits).
  function numericValue(col, q) {
    if (q === 255) return null;
    var lo = col.scale === "log" ? Math.log10(col.lo) : col.lo, hi = col.scale === "log" ? Math.log10(col.hi) : col.hi;
    var t = lo + (hi - lo) * q / 254;
    return col.scale === "log" ? Math.pow(10, t) : t;
  }

  var api = { PALETTE: PALETTE, GROUP_PALETTE: GROUP_PALETTE, GROUPS_ID: GROUPS_ID, decodePayload: decodePayload,
    colourBuckets: colourBuckets, pointInPolygon: pointInPolygon, selectPolygon: selectPolygon,
    ringLabelAngles: ringLabelAngles, sequentialLut: sequentialLut, formatNumber: formatNumber, numericValue: numericValue,
    median: median, densestPoint: densestPoint, instances: {} };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.RcUmap = api;
  if (typeof document === "undefined") return;

  // ------------------------------------------------------------------ widget
  function el(tag, cls, text) { var e = document.createElement(tag); if (cls) e.className = cls; if (text != null) e.textContent = text; return e; }

  function Widget(rootEl) {
    var self = this;
    this.root = rootEl; this.id = rootEl.id;
    this.phone = /Android|iPhone|iPad|iPod/i.test(navigator.userAgent) || window.matchMedia("(max-width: 640px)").matches;
    this.data = null; this.colorBy = null; this.axes = [0, 1]; this.groups = [];
    this.selected = new Uint8Array(0); this.nSelected = 0; this.nonce = 0;
    this.view = null; this.mode = this.phone ? "tap" : "lasso"; this.showLabels = true;
    this.metrics = { paints: 0 };
    this.toolbar = el("div", "rc-umap-toolbar");
    this.body = el("div", "rc-umap-body");
    this.stage = el("div", "rc-umap-stage");
    this.canvas = el("canvas", "rc-umap-canvas"); this.overlay = el("canvas", "rc-umap-overlay");
    this.tip = el("div", "rc-umap-tip"); this.tip.style.display = "none";
    this.message = el("div", "rc-umap-message", "Loading libraries ...");
    this.legend = el("div", "rc-umap-legend");
    this.caption = el("div", "rc-umap-caption");
    this.stage.appendChild(this.canvas); this.stage.appendChild(this.overlay); this.stage.appendChild(this.tip); this.stage.appendChild(this.message);
    this.body.appendChild(this.stage); this.body.appendChild(this.legend);
    rootEl.appendChild(this.toolbar); rootEl.appendChild(this.body); rootEl.appendChild(this.caption);
    this.buildToolbar();
    this.bindPointer();
    if (typeof ResizeObserver !== "undefined") new ResizeObserver(function () { self.resize(); }).observe(this.stage);
    window.addEventListener("resize", function () { self.resize(); });
  }

  Widget.prototype.buildToolbar = function () {
    var self = this, t = this.toolbar;
    var lab = el("label", "rc-umap-colour", "Colour by ");
    this.colourSelect = el("select", "form-select form-select-sm rc-umap-select");
    this.colourSelect.setAttribute("aria-label", "Colour by");
    this.colourSelect.addEventListener("change", function () { self.setColour(self.colourSelect.value, true); });
    lab.appendChild(this.colourSelect); t.appendChild(lab);
    var modes = el("div", "btn-group btn-group-sm rc-umap-modes"); modes.setAttribute("role", "group");
    this.modeButtons = {};
    [["tap", "Tap", "Tap a library for details; the page scrolls normally"], ["lasso", "Lasso", "Draw around libraries to highlight them (Shift adds, Alt removes)"],
      ["box", "Box", "Drag a rectangle to highlight libraries (Shift adds, Alt removes)"], ["zoom", "Zoom", "Drag a rectangle to zoom in; double click resets"]]
      .forEach(function (m) {
        if (m[0] === "tap" && !self.phone) return;
        if ((m[0] === "lasso" || m[0] === "box") && self.phone) return;   // phones: legend taps and the Selection panel pick libraries
        var b = el("button", "btn btn-outline-secondary", m[1]); b.type = "button"; b.title = m[2]; b.dataset.mode = m[0];
        b.addEventListener("click", function () { self.setMode(m[0]); });
        self.modeButtons[m[0]] = b; modes.appendChild(b);
      });
    t.appendChild(modes);
    var mk = function (text, title, fn, cls) { var b = el("button", "btn btn-sm " + (cls || "btn-outline-secondary"), text); b.type = "button"; b.title = title; b.addEventListener("click", fn); t.appendChild(b); return b; };
    this.resetButton = mk("Reset view", "Show all libraries again", function () { self.resetView(); });
    this.labelButton = mk("Labels", "Show or hide the category labels", function () { self.showLabels = !self.showLabels; self.fit(); self.draw(); });
    this.clearButton = mk("Clear highlight", "Remove the highlight (double click on the plot does the same); groups stay", function () { self.clearSelection(true); });
    this.status = el("span", "rc-umap-status"); t.appendChild(this.status);
    this.setMode(this.mode);
  };

  Widget.prototype.setMode = function (mode) {
    this.mode = mode;
    for (var k in this.modeButtons) this.modeButtons[k].classList.toggle("active", k === mode);
    // "tap" keeps native scrolling on phones; the drag modes take the gesture
    this.overlay.style.touchAction = mode === "tap" ? "pan-y" : "none";
    this.overlay.style.cursor = mode === "tap" ? "default" : "crosshair";
  };

  // Early paint: the page carries the payload URLs of the stored products (data-manifest, R: rc_umap_view_manifest()),
  // so the default (or ?collection=) UMAP is fetched as soon as the Select tab is visible, without waiting for the
  // websocket and the server module. The server's "load" message later confirms it (same URL) or replaces it.
  Widget.prototype.early = function () {
    if (this.data || this.loadKey || this.earlyTried || !this.stage.clientWidth) return;
    this.earlyTried = true;
    var manifest = null;
    try { manifest = JSON.parse(this.root.dataset.manifest || "null"); } catch (e) { manifest = null; }
    if (!manifest) return;
    var wanted = new URLSearchParams(window.location.search).get("collection") || this.root.dataset.collection;
    var hit = manifest[wanted];
    if (!hit || /exp=|explorer_recipe/.test(window.location.hash + window.location.search)) return;
    this.provisional = true;
    this.load({ url: hit.url, gz: !!hit.gz, key: hit.url });
  };

  Widget.prototype.confirm = function () {
    this.provisional = false;
    // a highlight made on the early paint, sent before "ready": the server answers "ready" with the highlight it holds
    var held = this.held;
    if (held && this.data && root.Shiny && Shiny.setInputValue) { this.held = null; Shiny.setInputValue(this.id + "_selection", held, { priority: "event" }); }
    if (this.data && root.Shiny && Shiny.setInputValue) Shiny.setInputValue(this.id + "_ready", { key: this.loadKey, n: this.data.n, nonce: Date.now() }, { priority: "event" });
  };

  Widget.prototype.load = function (msg) {
    var self = this, t0 = performance.now();
    if (msg.key === this.loadKey && !msg.early) {     // already fetched (early paint) or being fetched: only confirm
      if (msg.colorBy && this.data && msg.colorBy !== this.colorBy) this.setColour(msg.colorBy, false);
      else if (msg.colorBy) this.colorBy = msg.colorBy;
      return Promise.resolve(this.confirm());
    }
    this.provisional = !!this.provisional && !this.loadKey;
    this.loadKey = msg.key; this.message.textContent = "Loading libraries ..."; this.message.style.display = ""; this.message.classList.remove("rc-umap-error");
    var plain = function () { return fetch(msg.url, { cache: msg.gz ? "force-cache" : "default" }).then(function (r) { if (!r.ok) throw new Error("HTTP " + r.status); return r.text(); }); };
    var inflate = function () {
      return fetch(msg.url + ".gz", { cache: "force-cache" }).then(function (r) {
        if (!r.ok) throw new Error("HTTP " + r.status);
        self.metrics.bytes = Number(r.headers.get("content-length")) || null;
        return new Response(r.body.pipeThrough(new DecompressionStream("deflate"))).text();
      });
    };
    var request = (msg.gz && typeof DecompressionStream !== "undefined") ? inflate().catch(plain) : plain();
    return request.then(function (text) {
      if (self.loadKey !== msg.key) return;   // a newer collection was requested meanwhile
      var t1 = performance.now();
      if (!self.metrics.bytes) self.metrics.bytes = text.length;
      self.setData(decodePayload(JSON.parse(text)), msg);
      self.metrics.fetch_ms = Math.round(t1 - t0); self.metrics.decode_ms = Math.round(performance.now() - t1);
      self.metrics.loaded_at = performance.now(); self.metrics.key = msg.key;
      if (!self.provisional) self.confirm();
    }).catch(function (e) {
      self.message.textContent = "The UMAP could not be loaded: " + e.message; self.message.style.display = "";
    });
  };

  Widget.prototype.setData = function (data, msg) {
    // the server replaced the early payload: the held indices belong to another library order, so they are never sent
    if (this.held) { var lost = this.held; this.held = null; if (lost.n) this.emitPending(0, true); }
    this.data = data; this.selected = new Uint8Array(data.n); this.nSelected = 0; this.groups = []; this.axes = [0, 1];
    this.expanded = false; this.pinned = -1; this.view = null;
    var sel = this.colourSelect; sel.innerHTML = "";
    var add = function (parent, id, label) { var o = el("option", null, label); o.value = id; parent.appendChild(o); };
    var cat = el("optgroup"); cat.label = "Annotation"; var num = el("optgroup"); num.label = "Numeric";
    data.columns.forEach(function (c) { add(c.type === "cat" ? cat : num, c.id, c.label); });
    if (cat.children.length) sel.appendChild(cat);
    if (num.children.length) sel.appendChild(num);
    var grp = el("optgroup"); grp.label = "Selection"; add(grp, GROUPS_ID, "Selection groups"); sel.appendChild(grp);
    var wanted = (msg && msg.colorBy) || this.colorBy;
    var ids = data.columns.map(function (c) { return c.id; });
    this.colorBy = ids.indexOf(wanted) >= 0 ? wanted : (ids.indexOf("tissue") >= 0 ? "tissue" : ids[0]);
    sel.value = this.colorBy;
    this.message.style.display = "none";
    this.recolour(); this.resize(true);
    var cap = data.axisLabels ? "UMAP " + (this.axes[0] + 1) + ": " + data.axisLabels[this.axes[0]] + " · UMAP " + (this.axes[1] + 1) + ": " + data.axisLabels[this.axes[1]] : "";
    this.caption.textContent = cap;
  };

  Widget.prototype.setColour = function (id, user) {
    if (!this.data) { this.colorBy = id; return; }
    var t0 = performance.now();
    this.colorBy = id; this.colourSelect.value = id; this.expanded = false;
    this.recolour(); this.fit(); this.draw();
    this.metrics.recolour_ms = Math.round((performance.now() - t0) * 10) / 10;
    if (user && root.Shiny && Shiny.setInputValue) Shiny.setInputValue(this.id + "_color", id, { priority: "event" });
  };

  Widget.prototype.recolour = function () {
    this.buckets = colourBuckets(this.data, this.colorBy, this.groups);
    this.labelPoints = null;
    this.renderLegend();
  };

  // ---- geometry
  Widget.prototype.resize = function (force) {
    var w = Math.floor(this.stage.clientWidth);
    if (!w) return;
    this.early();
    // phones: at most 60 % of the viewport; desktop: the plot stays inside the first screen, in Select's Advanced
    // with the start of the library table below it (2026-12-10: shorter, was max(380, min(680, 0.9 w, vh - 330)))
    var adv = !!(this.root.closest && this.root.closest(".rc-select-page.rc-adv-open"));
    var h = this.phone ? Math.round(Math.min(w * 0.9, window.innerHeight * 0.6))
                       : Math.round(Math.max(320, Math.min(580, w * 0.72, window.innerHeight - (adv ? 560 : 420))));
    this.root.classList.toggle("rc-umap-narrow", this.root.clientWidth < 700);
    if (!force && w === this.w && h === this.h) return;
    var dpr = window.devicePixelRatio || 1; this.w = w; this.h = h; this.dpr = dpr;
    [this.canvas, this.overlay].forEach(function (c) { c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); c.style.width = w + "px"; c.style.height = h + "px"; });
    this.stage.style.height = h + "px";
    if (this.data) { this.fit(); this.draw(); }
  };

  Widget.prototype.labelsActive = function () {
    return this.showLabels && this.buckets && this.buckets.kind === "cat" && this.w >= 520;
  };

  // Default view: the whole cloud with room for the ring labels (paper: x 1.62 R / 1.42 R, y 1.4 R / 1.3 R).
  Widget.prototype.fit = function () {
    var d = this.data; if (!d || !this.w) return;
    var X = d.coords[this.axes[0]], Y = d.coords[this.axes[1]], n = d.n, i, minx = Infinity, maxx = -Infinity, miny = Infinity, maxy = -Infinity;
    for (i = 0; i < n; i++) { if (X[i] < minx) minx = X[i]; if (X[i] > maxx) maxx = X[i]; if (Y[i] < miny) miny = Y[i]; if (Y[i] > maxy) maxy = Y[i]; }
    var mx = (minx + maxx) / 2, my = (miny + maxy) / 2, R = 0;
    for (i = 0; i < n; i++) { var r = Math.hypot(X[i] - mx, Y[i] - my); if (r > R) R = r; }
    if (!(R > 0)) R = 1;
    this.frame = { mx: mx, my: my, R: R };
    var lab = this.labelsActive(), padX = lab ? 1.5 : 1.04, padY = lab ? 1.3 : 1.04;
    var scale = Math.min(this.w / (2 * R * padX), this.h / (2 * R * padY));
    this.home = { cx: mx, cy: my, scale: scale };
    if (!this.view || this.view.home) this.view = { cx: mx, cy: my, scale: scale, home: true };
    this.project();
  };

  Widget.prototype.project = function () {
    var d = this.data, X = d.coords[this.axes[0]], Y = d.coords[this.axes[1]], n = d.n, v = this.view;
    if (!this.sx || this.sx.length !== n) { this.sx = new Float32Array(n); this.sy = new Float32Array(n); }
    for (var i = 0; i < n; i++) { this.sx[i] = this.w / 2 + (X[i] - v.cx) * v.scale; this.sy[i] = this.h / 2 - (Y[i] - v.cy) * v.scale; }
    var base = Math.sqrt(this.w * this.h / Math.max(n, 1)) * 0.2;
    this.radius = Math.max(1.4, Math.min(4, base)) * Math.min(2.5, Math.sqrt(v.scale / this.home.scale));
  };

  Widget.prototype.toScreen = function (x, y) { var v = this.view; return [this.w / 2 + (x - v.cx) * v.scale, this.h / 2 - (y - v.cy) * v.scale]; };

  // ---- drawing
  Widget.prototype.draw = function (previewMask) {
    var d = this.data; if (!d || !this.w) return;
    var t0 = performance.now(), ctx = this.canvas.getContext("2d"), b = this.buckets, sx = this.sx, sy = this.sy, r = this.radius, TAU = Math.PI * 2;
    var mask = previewMask || this.selected, anySel = previewMask ? true : this.nSelected > 0, i, k, p;
    ctx.setTransform(this.dpr, 0, 0, this.dpr, 0, 0);
    ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, this.w, this.h);
    ctx.globalAlpha = 0.9;
    var path = function (from, to, want) {
      ctx.beginPath();
      for (var j = from; j < to; j++) { p = b.sorted[j]; if (want !== null && mask[p] !== want) continue; ctx.moveTo(sx[p] + r, sy[p]); ctx.arc(sx[p], sy[p], r, 0, TAU); }
      ctx.fill();
    };
    if (anySel) { ctx.fillStyle = DIMMED; path(0, d.n, 0); }
    for (k = 0; k < b.order.length; k++) {
      if (b.start[k] === b.start[k + 1]) continue;
      var colour = b.colors[b.order[k]];
      ctx.fillStyle = anySel && (colour === OTHER || colour === MISSING) ? OTHER_SELECTED : colour;
      path(b.start[k], b.start[k + 1], anySel ? 1 : null);
    }
    ctx.globalAlpha = 1;
    if (this.labelsActive()) this.drawLabels(ctx);
    this.drawAxes(ctx);
    this.metrics.draw_ms = Math.round((performance.now() - t0) * 10) / 10;
    this.metrics.paints++;
    if (!this.metrics.first_paint_at) {
      this.metrics.first_paint_at = performance.now(); this.root.dataset.ready = "1";
    }
    this.updateStatus();
  };

  Widget.prototype.labelLayout = function () {
    if (this.labelPoints) return this.labelPoints;
    var d = this.data, b = this.buckets, X = d.coords[this.axes[0]], Y = d.coords[this.axes[1]], out = [], k, i;
    for (k = 0; k < b.colors.length; k++) {
      if (b.colors[k] === OTHER || b.colors[k] === MISSING || !b.counts[k]) continue;
      var xs = [], ys = [];
      for (i = 0; i < d.n; i++) if (b.bucket[i] === k) { xs.push(X[i]); ys.push(Y[i]); }
      // a label points at the main cluster of its category; categories spread over the whole map get none
      var dense = densestPoint(xs, ys, this.frame.R * 0.12);
      if (dense.share < 0.25) continue;
      out.push({ name: b.names[k], x: xs[dense.index], y: ys[dense.index], color: b.colors[k] });
    }
    var f = this.frame, gap = 2 * Math.PI / (out.length + 6);
    var angles = ringLabelAngles(out.map(function (o) { return Math.atan2(o.y - f.my, o.x - f.mx); }), gap);
    out.forEach(function (o, j) { o.angle = angles[j]; });
    this.labelPoints = out;
    return out;
  };

  Widget.prototype.drawLabels = function (ctx) {
    var self = this, pts = this.labelLayout(), f = this.frame, ring = !!this.view.home;
    ctx.font = "13px system-ui, -apple-system, 'Segoe UI', Roboto, Arial, sans-serif"; ctx.lineWidth = 0.8;
    pts.forEach(function (o) {
      var a = self.toScreen(o.x, o.y);
      if (ring) {
        var c = Math.cos(o.angle), s = Math.sin(o.angle);
        var e = self.toScreen(f.mx + 1.05 * f.R * c, f.my + 1.05 * f.R * s), l = self.toScreen(f.mx + 1.08 * f.R * c, f.my + 1.08 * f.R * s);
        ctx.strokeStyle = "#8a8a8a"; ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(e[0], e[1]); ctx.stroke();
        ctx.fillStyle = "#111111"; ctx.beginPath(); ctx.arc(a[0], a[1], 2, 0, Math.PI * 2); ctx.fill();
        ctx.textAlign = c > 0.25 ? "left" : c < -0.25 ? "right" : "center";
        ctx.textBaseline = Math.abs(c) <= 0.25 ? (s > 0 ? "bottom" : "top") : "middle";
        ctx.fillStyle = "#1a1a1a"; ctx.fillText(o.name, l[0], l[1]);
      } else if (a[0] > 0 && a[0] < self.w && a[1] > 0 && a[1] < self.h) {
        ctx.textAlign = "center"; ctx.textBaseline = "bottom"; ctx.lineWidth = 3; ctx.strokeStyle = "rgba(255,255,255,0.9)";
        ctx.strokeText(o.name, a[0], a[1] - 5); ctx.fillStyle = "#1a1a1a"; ctx.fillText(o.name, a[0], a[1] - 5); ctx.lineWidth = 0.8;
      }
    });
  };

  Widget.prototype.drawAxes = function (ctx) {
    var x0 = 16, y0 = this.h - 16, len = 42;
    ctx.strokeStyle = "#333333"; ctx.fillStyle = "#333333"; ctx.lineWidth = 1;
    var arrow = function (x1, y1) {
      ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke();
      var a = Math.atan2(y1 - y0, x1 - x0);
      ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x1 - 6 * Math.cos(a - 0.4), y1 - 6 * Math.sin(a - 0.4)); ctx.lineTo(x1 - 6 * Math.cos(a + 0.4), y1 - 6 * Math.sin(a + 0.4)); ctx.closePath(); ctx.fill();
    };
    arrow(x0 + len, y0); arrow(x0, y0 - len);
    ctx.font = "11px system-ui, -apple-system, 'Segoe UI', Roboto, Arial, sans-serif"; ctx.textAlign = "left"; ctx.textBaseline = "middle";
    ctx.fillText("UMAP " + (this.axes[0] + 1), x0 + len + 5, y0);
    ctx.save(); ctx.translate(x0, y0 - len - 5); ctx.rotate(-Math.PI / 2); ctx.fillText("UMAP " + (this.axes[1] + 1), 0, 0); ctx.restore();
  };

  Widget.prototype.updateStatus = function () {
    if (!this.data) return;
    var n = this.data.n.toLocaleString("en-US");
    this.status.textContent = this.nSelected ? this.nSelected.toLocaleString("en-US") + " of " + n + " libraries highlighted" : n + " libraries";
    this.clearButton.disabled = !this.nSelected;
    this.resetButton.disabled = !!(this.view && this.view.home);
    this.labelButton.classList.toggle("active", this.showLabels);
    this.root.dataset.selected = String(this.nSelected);
  };

  // ---- legend
  Widget.prototype.renderLegend = function () {
    var self = this, b = this.buckets, L = this.legend; L.innerHTML = "";
    L.appendChild(el("div", "rc-umap-legend-title", b.title));
    if (b.kind === "num") {
      var c = b.column, bar = el("div", "rc-umap-gradient");
      bar.style.background = "linear-gradient(to right, " + sequentialLut(12).join(",") + ")";
      L.appendChild(bar);
      var ends = el("div", "rc-umap-gradient-ends");
      ends.appendChild(el("span", null, (c.min < c.lo ? "≤ " : "") + formatNumber(c.lo)));
      ends.appendChild(el("span", null, (c.max > c.hi ? "≥ " : "") + formatNumber(c.hi)));
      L.appendChild(ends);
      L.appendChild(el("div", "rc-umap-legend-note", (c.unit ? c.unit + "; " : "") + (c.scale === "log" ? "log scale; " : "") + "colour limits = 1st to 99th percentile (range " + formatNumber(c.min) + " to " + formatNumber(c.max) + ")"));
      if (b.counts[255]) { var na = this.legendRow(MISSING, "no value", b.counts[255]); L.appendChild(na); }
      return;
    }
    var list = el("div", "rc-umap-legend-list");
    for (var k = 0; k < b.names.length; k++) {
      if (b.kind === "groups" && k === 0 && !b.counts[0]) continue;
      (function (k) {
        var isOther = b.kind === "cat" && b.colors[k] === OTHER;
        var row = self.legendRow(b.colors[k], isOther ? "Other (" + self.otherLevels().length + " categories)" : b.names[k], b.counts[k]);
        row.title = isOther ? "Show the other categories" : "Highlight these libraries (Shift adds, Alt removes)";
        row.addEventListener("click", function (ev) {
          if (isOther) { self.expanded = !self.expanded; self.renderLegend(); return; }
          self.selectWhere(function (i) { return b.bucket[i] === k; }, ev, b.kind === "cat" ? b.names[k] : null);
        });
        list.appendChild(row);
      })(k);
    }
    if (b.kind === "groups" && b.names.length === 1) list.appendChild(el("div", "rc-umap-legend-note", "No groups yet: highlight libraries and press \"New group\"."));
    L.appendChild(list);
    if (b.kind === "cat" && this.expanded) this.renderOtherLevels(L);
    if (b.kind === "cat") L.appendChild(el("div", "rc-umap-legend-note", "Click a category to highlight its libraries."));
    if (b.kind === "cat" && b.column.id === "inhibitors") {
      var known = b.column.levels.map(function (v) { return GLOSSARY[String(v).toLowerCase()] ? v + " = " + GLOSSARY[String(v).toLowerCase()] : null; }).filter(Boolean);
      if (known.length) L.appendChild(el("div", "rc-umap-legend-note", known.slice(0, 8).join(", ")));
    }
  };

  Widget.prototype.legendRow = function (colour, name, count) {
    var row = el("div", "rc-umap-legend-row"), sw = el("span", "rc-umap-swatch"); sw.style.background = colour;
    row.appendChild(sw); row.appendChild(el("span", "rc-umap-legend-name", name)); row.appendChild(el("span", "rc-umap-legend-count", count.toLocaleString("en-US")));
    return row;
  };

  Widget.prototype.otherLevels = function () {
    var c = this.buckets.column, out = [];
    for (var i = PALETTE.length; i < c.levels.length; i++) if (i !== c.missing) out.push(i);
    return out;
  };

  Widget.prototype.renderOtherLevels = function (L) {
    var self = this, c = this.buckets.column, levels = this.otherLevels(), box = el("div", "rc-umap-other");
    var search = el("input", "form-control form-control-sm"); search.type = "search"; search.placeholder = "Find a category"; search.setAttribute("aria-label", "Find a category");
    var list = el("div", "rc-umap-other-list");
    var fill = function () {
      list.innerHTML = ""; var q = search.value.trim().toLowerCase(), shown = 0;
      levels.forEach(function (code) {
        if (q && c.levels[code].toLowerCase().indexOf(q) < 0) return;
        if (++shown > 200) return;
        var row = self.legendRow(OTHER, c.levels[code], c.counts[code]);
        row.addEventListener("click", function (ev) { self.selectWhere(function (i) { return c.codes[i] === code; }, ev, c.levels[code]); });
        list.appendChild(row);
      });
      if (shown > 200) list.appendChild(el("div", "rc-umap-legend-note", (shown - 200) + " more: type to search"));
    };
    search.addEventListener("input", fill); fill();
    if (levels.length > 12) box.appendChild(search);
    box.appendChild(list); L.appendChild(box);
  };

  // ---- selection
  Widget.prototype.selectWhere = function (test, ev, label) {
    var n = this.data.n, out = new Uint8Array(n), add = ev && ev.shiftKey, sub = ev && ev.altKey, i, all = true;
    for (i = 0; i < n; i++) if (test(i) && !this.selected[i]) { all = false; break; }
    for (i = 0; i < n; i++) {
      var hit = test(i);
      out[i] = add ? (this.selected[i] || hit ? 1 : 0) : sub ? (this.selected[i] && !hit ? 1 : 0) : (hit ? 1 : 0);
    }
    // a second click on an exactly selected category clears it
    if (!add && !sub && all && this.nSelected === out.reduce(function (a, v) { return a + v; }, 0)) out = new Uint8Array(n);
    // a plain click on one category tells the server its name (default name of a group made from it)
    this.pickLabel = (!add && !sub && label) ? { label: label, column: this.buckets.title } : null;
    this.setSelection(out, true, "legend");
    this.pickLabel = null;
  };

  Widget.prototype.setSelection = function (mask, user, source) {
    var n = 0, i; for (i = 0; i < mask.length; i++) n += mask[i];
    if (n === mask.length) { mask = new Uint8Array(mask.length); n = 0; }   // everything = no selection
    this.selected = mask; this.nSelected = n; this.draw();
    if (user) this.emitSelection(source);
  };

  Widget.prototype.clearSelection = function (user) { if (this.data) this.setSelection(new Uint8Array(this.data.n), user, "clear"); };

  Widget.prototype.selectedIndices = function () { var out = []; for (var i = 0; i < this.selected.length; i++) if (this.selected[i]) out.push(i); return out; };

  Widget.prototype.emitPending = function (n, dropped) {
    if (root.Shiny && Shiny.setInputValue) Shiny.setInputValue(this.id + "_pending", { n: n, nonce: this.nonce, dropped: !!dropped }, { priority: "event" });
  };

  Widget.prototype.emitSelection = function (source) {
    this.metrics.selection_sent_at = performance.now();
    var msg = { idx: this.selectedIndices(), n: this.nSelected, source: source || "plot", nonce: ++this.nonce };
    if (this.pickLabel && this.nSelected) { msg.label = this.pickLabel.label; msg.column = this.pickLabel.column; }
    // not confirmed by the server yet (its Run order is unknown): keep the highlight, send it with the confirmation
    if (this.provisional) { this.held = msg; this.emitPending(this.nSelected); return; }
    if (!(root.Shiny && Shiny.setInputValue)) return;
    Shiny.setInputValue(this.id + "_selection", msg, { priority: "event" });
  };

  Widget.prototype.resetView = function () { if (!this.data) return; this.view = null; this.fit(); this.draw(); };

  // ---- pointer handling (mouse, pen and touch through pointer events)
  Widget.prototype.bindPointer = function () {
    var self = this, o = this.overlay, drag = null;
    var pos = function (ev) { var r = o.getBoundingClientRect(); return [ev.clientX - r.left, ev.clientY - r.top]; };
    var clearOverlay = function () { var c = o.getContext("2d"); c.setTransform(self.dpr || 1, 0, 0, self.dpr || 1, 0, 0); c.clearRect(0, 0, self.w, self.h); return c; };
    var polygon = function () { return drag.mode === "lasso" ? drag.pts : [[drag.pts[0][0], drag.pts[0][1]], [drag.last[0], drag.pts[0][1]], [drag.last[0], drag.last[1]], [drag.pts[0][0], drag.last[1]]]; };
    var op = function (ev) { return ev.shiftKey ? "add" : ev.altKey ? "subtract" : "replace"; };
    o.addEventListener("pointerdown", function (ev) {
      if (!self.data || (ev.pointerType === "mouse" && ev.button !== 0)) return;
      var p = pos(ev); drag = { mode: self.mode, pts: [p], last: p, moved: false, id: ev.pointerId };
      if (self.mode !== "tap") { try { o.setPointerCapture(ev.pointerId); } catch (e) { /* synthetic events */ } ev.preventDefault(); }
    });
    o.addEventListener("pointermove", function (ev) {
      if (!self.data) return;
      var p = pos(ev);
      if (!drag || drag.mode === "tap") { if (ev.pointerType === "mouse") self.hover(p); return; }
      if (Math.hypot(p[0] - drag.pts[0][0], p[1] - drag.pts[0][1]) > 4) drag.moved = true;
      drag.last = p; if (drag.mode === "lasso") drag.pts.push(p);
      if (!drag.moved || drag.frame) return;
      drag.frame = requestAnimationFrame(function () {
        if (!drag) return; drag.frame = null;
        var c = clearOverlay(), poly = polygon();
        c.beginPath(); poly.forEach(function (q, i) { if (i) c.lineTo(q[0], q[1]); else c.moveTo(q[0], q[1]); }); c.closePath();
        c.fillStyle = "rgba(42,111,201,0.08)"; c.fill(); c.strokeStyle = "#2a6fc9"; c.lineWidth = 1.2; c.setLineDash(drag.mode === "zoom" ? [4, 3] : []); c.stroke(); c.setLineDash([]);
        if (drag.mode !== "zoom" && poly.length > 2) self.draw(selectPolygon(self.sx, self.sy, poly, self.selected, op(ev)));
      });
      self.tip.style.display = "none";
    });
    var finish = function (ev) {
      if (!drag) return;
      var d = drag; drag = null; if (d.frame) cancelAnimationFrame(d.frame); clearOverlay();
      if (!d.moved) { self.tap(pos(ev)); return; }
      var poly = d.mode === "lasso" ? d.pts : [[d.pts[0][0], d.pts[0][1]], [d.last[0], d.pts[0][1]], [d.last[0], d.last[1]], [d.pts[0][0], d.last[1]]];
      if (d.mode === "zoom") {
        var x0 = Math.min(d.pts[0][0], d.last[0]), x1 = Math.max(d.pts[0][0], d.last[0]), y0 = Math.min(d.pts[0][1], d.last[1]), y1 = Math.max(d.pts[0][1], d.last[1]);
        if (x1 - x0 < 8 || y1 - y0 < 8) return;
        var v = self.view, cx = v.cx + ((x0 + x1) / 2 - self.w / 2) / v.scale, cy = v.cy - ((y0 + y1) / 2 - self.h / 2) / v.scale;
        self.view = { cx: cx, cy: cy, scale: v.scale * Math.min(self.w / (x1 - x0), self.h / (y1 - y0)), home: false };
        self.project(); self.draw(); return;
      }
      if (d.mode === "tap" || poly.length < 3) return;
      self.setSelection(selectPolygon(self.sx, self.sy, poly, self.selected, op(ev)), true, d.mode);
    };
    o.addEventListener("pointerup", finish);
    o.addEventListener("pointercancel", function () { if (drag && drag.frame) cancelAnimationFrame(drag.frame); drag = null; clearOverlay(); if (self.data) self.draw(); });
    o.addEventListener("pointerleave", function () { if (!drag) { self.tip.style.display = "none"; clearOverlay(); } });
    o.addEventListener("dblclick", function () { if (!self.data) return; if (self.nSelected) self.clearSelection(true); else self.resetView(); });
    // no wheel handler: the mouse wheel always scrolls the page (app rule, test_scroll_behaviour.R); zoom = "Zoom" mode
  };

  Widget.prototype.nearest = function (p) {
    var best = -1, bd = Math.pow(Math.max(8, this.radius + 4), 2), sx = this.sx, sy = this.sy;
    for (var i = 0; i < sx.length; i++) { var d = (sx[i] - p[0]) * (sx[i] - p[0]) + (sy[i] - p[1]) * (sy[i] - p[1]); if (d < bd) { bd = d; best = i; } }
    return best;
  };

  Widget.prototype.hover = function (p) {
    var i = this.nearest(p), c = this.overlay.getContext("2d");
    c.setTransform(this.dpr, 0, 0, this.dpr, 0, 0); c.clearRect(0, 0, this.w, this.h);
    if (i < 0) { this.tip.style.display = "none"; return; }
    c.beginPath(); c.arc(this.sx[i], this.sy[i], this.radius + 3, 0, Math.PI * 2); c.strokeStyle = "#111111"; c.lineWidth = 1.5; c.stroke();
    this.showTip(i);
  };

  Widget.prototype.tap = function (p) { if (this.data) this.hover(p); };

  Widget.prototype.showTip = function (i) {
    var d = this.data, t = this.tip, self = this; t.innerHTML = "";
    t.appendChild(el("div", "rc-umap-tip-title", d.runs[i]));
    var ids = d.hover.slice();
    if (this.colorBy !== GROUPS_ID && ids.indexOf(this.colorBy) < 0) ids.push(this.colorBy);
    ids.forEach(function (id) {
      var c = d.columns.filter(function (x) { return x.id === id; })[0]; if (!c) return;
      var value = c.type === "cat" ? c.levels[c.codes[i]] : (c.q[i] === 255 ? "no value" : "≈ " + formatNumber(numericValue(c, c.q[i])) + (c.unit ? " " + c.unit : ""));
      var row = el("div", "rc-umap-tip-row"); row.appendChild(el("span", "rc-umap-tip-key", c.label)); row.appendChild(el("span", null, value)); t.appendChild(row);
    });
    this.groups.forEach(function (g) { if (g.idx.indexOf(i) >= 0) { var row = el("div", "rc-umap-tip-row"); row.appendChild(el("span", "rc-umap-tip-key", "Group")); row.appendChild(el("span", null, g.name)); t.appendChild(row); } });
    t.style.display = "block";
    var x = self.sx[i] + 14, y = self.sy[i] + 14;
    if (x + t.offsetWidth > self.w) x = Math.max(0, self.sx[i] - 14 - t.offsetWidth);
    if (y + t.offsetHeight > self.h) y = Math.max(0, self.sy[i] - 14 - t.offsetHeight);
    t.style.left = x + "px"; t.style.top = y + "px";
  };

  // ---- server messages
  Widget.prototype.set = function (msg) {
    var d = this.data, redraw = false, i;
    if (!d) { if (msg.colorBy) this.colorBy = msg.colorBy; return; }
    if (msg.axes && msg.axes.length === 2 && msg.axes[0] < d.dims && msg.axes[1] < d.dims) {
      this.axes = [msg.axes[0], msg.axes[1]]; this.view = null; this.labelPoints = null; this.fit(); redraw = true;
      this.caption.textContent = d.axisLabels ? "UMAP " + (this.axes[0] + 1) + ": " + d.axisLabels[this.axes[0]] + " · UMAP " + (this.axes[1] + 1) + ": " + d.axisLabels[this.axes[1]] : "";
    }
    if (msg.groups) {
      this.groups = msg.groups.map(function (g) { return { id: g.id, name: g.name, color: g.color, idx: [].concat(g.idx || []) }; });
      if (this.colorBy === GROUPS_ID) { this.recolour(); redraw = true; }
    }
    if (msg.colorBy && msg.colorBy !== this.colorBy) { this.setColour(msg.colorBy, false); redraw = false; }
    if (msg.selection) {
      var mask = new Uint8Array(d.n), idx = [].concat(msg.selection.idx || []);
      for (i = 0; i < idx.length; i++) if (idx[i] >= 0 && idx[i] < d.n) mask[idx[i]] = 1;
      var same = true; for (i = 0; i < d.n; i++) if (mask[i] !== this.selected[i]) { same = false; break; }
      if (!same) { this.setSelection(mask, false); redraw = false; }
    }
    if (redraw) this.draw();
  };

  function instance(id) {
    if (api.instances[id]) return api.instances[id];
    var node = document.getElementById(id);
    if (!node) return null;
    return (api.instances[id] = new Widget(node));
  }
  api.instance = instance;

  function boot() {
    Array.prototype.forEach.call(document.querySelectorAll(".rc-umap"), function (node) { var w = instance(node.id); if (w) w.early(); });
    if (root.Shiny && Shiny.addCustomMessageHandler && !api.handler) {
      api.handler = true;
      Shiny.addCustomMessageHandler("rcUmap", function (msg) {
        var w = instance(msg.id); if (!w) return;
        if (msg.op === "load") w.load(msg);
        else if (msg.op === "error") { if (w.held) { w.held = null; w.emitPending(0); } w.loadKey = null; w.message.textContent = msg.message || "The UMAP is not available."; w.message.style.display = ""; w.message.classList.add("rc-umap-error"); }
        else w.set(msg);
      });
    }
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot); else boot();
  if (root.jQuery) root.jQuery(document).on("shiny:connected", boot);
})(typeof window !== "undefined" ? window : globalThis);
