// RiboCrypt protein structure viewer (NGL, loaded lazily on the first structure).
// Server -> client: Shiny custom message "rc-structure-load" with
//   {id, ngl_url, url, ext, compressed, title, subtitle, n_res, coverage, coverage_label,
//    plddt_in_bfactor, features: {values, labels}}
// All colourings and settings run client side: no server round trip after the load.
(function () {
  if (window.rcStructureViewer) return;
  var viewers = {};
  var nglPromise = null;

  function loadNGL(url) {
    if (window.NGL) return Promise.resolve(window.NGL);
    if (nglPromise) return nglPromise;
    nglPromise = new Promise(function (resolve, reject) {
      var s = document.createElement("script");
      s.src = url; s.async = true;
      s.onload = function () { resolve(window.NGL); };
      s.onerror = function () { nglPromise = null; reject(new Error("could not load the 3D viewer library")); };
      document.head.appendChild(s);
    });
    return nglPromise;
  }

  // ---- colour helpers ----
  var PLDDT_BANDS = [[90, 0x0053d6, "Very high (pLDDT > 90)"], [70, 0x65cbf3, "Confident (70-90)"],
                     [50, 0xffdb13, "Low (50-70)"], [-1, 0xff7d45, "Very low (< 50)"]];
  function plddtColor(v) {
    for (var i = 0; i < PLDDT_BANDS.length; i++) if (v > PLDDT_BANDS[i][0]) return PLDDT_BANDS[i][1];
    return PLDDT_BANDS[3][1];
  }
  // viridis-like ramp (dark purple -> yellow), 0 coverage = light grey
  var RAMP = [[0.0, [68, 1, 84]], [0.25, [59, 82, 139]], [0.5, [33, 145, 140]], [0.75, [94, 201, 98]], [1.0, [253, 231, 37]]];
  function rampColor(t) {
    t = Math.max(0, Math.min(1, t));
    for (var i = 1; i < RAMP.length; i++) {
      if (t <= RAMP[i][0]) {
        var a = RAMP[i - 1], b = RAMP[i], f = (t - a[0]) / (b[0] - a[0]);
        var c = [0, 1, 2].map(function (k) { return Math.round(a[1][k] + f * (b[1][k] - a[1][k])); });
        return (c[0] << 16) | (c[1] << 8) | c[2];
      }
    }
    return 0xfde725;
  }
  function hex(c) { return "#" + ("000000" + c.toString(16)).slice(-6); }
  function hsl(h, s, l) {
    var k = function (n) { return (n + h / 30) % 12; }, a = s * Math.min(l, 1 - l);
    var f = function (n) { return l - a * Math.max(-1, Math.min(k(n) - 3, Math.min(9 - k(n), 1))); };
    return (Math.round(f(0) * 255) << 16) | (Math.round(f(8) * 255) << 8) | Math.round(f(4) * 255);
  }
  var CATEGORICAL = [0x4e79a7, 0xf28e2b, 0xe15759, 0x76b7b2, 0x59a14f, 0xedc948, 0xb07aa1, 0xff9da7,
                     0x9c755f, 0x86bcb6, 0xd37295, 0x8cd17d];
  var SSE = {helix: 0xd6336c, strand: 0xf59f00, coil: 0xc4ccd4};
  function sseOf(atom) {
    var s = atom.sstruc;
    if (s === "h" || s === "g" || s === "i") return "helix";
    if (s === "e" || s === "b") return "strand";
    return "coil";
  }
  var NEUTRAL = 0xd9dde1;

  function schemeFor(v, mode) {
    var NGL = window.NGL, d = v.data;
    if (mode === "plddt") {
      return NGL.ColormakerRegistry.addScheme(function () { this.atomColor = function (a) { return plddtColor(a.bfactor); }; });
    }
    if (mode === "ribo" && d.coverage) {
      var vals = d.coverage.map(function (x) { return v.log ? Math.log2(1 + x) : x; });
      var max = Math.max.apply(null, vals.concat([1e-9]));
      return NGL.ColormakerRegistry.addScheme(function () {
        this.atomColor = function (a) {
          var x = vals[a.resno - 1];
          if (x === undefined || x === null || x <= 0) return NEUTRAL;
          return rampColor(x / max);
        };
      });
    }
    if (mode === "features" && d.features) {
      var f = d.features.values;
      return NGL.ColormakerRegistry.addScheme(function () {
        this.atomColor = function (a) {
          var k = f[a.resno - 1];
          return (k === null || k === undefined || k < 0) ? NEUTRAL : CATEGORICAL[k % CATEGORICAL.length];
        };
      });
    }
    if (mode === "sse") {
      return NGL.ColormakerRegistry.addScheme(function () { this.atomColor = function (a) { return SSE[sseOf(a)]; }; });
    }
    if (mode === "hydrophobicity") return "hydrophobicity";
    // rainbow N -> C
    var n = v.nRes || 1;
    return NGL.ColormakerRegistry.addScheme(function () {
      this.atomColor = function (a) { return hsl(240 * (1 - (a.resno - 1) / Math.max(1, n - 1)), 0.75, 0.5); };
    });
  }

  function legendHTML(v, mode) {
    var d = v.data, items = [];
    if (mode === "plddt") items = PLDDT_BANDS.map(function (b) { return [hex(b[1]), b[2]]; });
    else if (mode === "sse") items = [[hex(SSE.helix), "Helix"], [hex(SSE.strand), "Strand"], [hex(SSE.coil), "Coil / loop"]];
    else if (mode === "features" && d.features) {
      items = d.features.labels.slice(0, 12).map(function (l, i) { return [hex(CATEGORICAL[i % CATEGORICAL.length]), l]; });
      items.push([hex(NEUTRAL), "No UniProt feature"]);
    } else if (mode === "ribo") {
      var grad = "linear-gradient(90deg," + [0, 0.25, 0.5, 0.75, 1].map(function (t) { return hex(rampColor(t)); }).join(",") + ")";
      return '<span class="rcs-grad" style="background:' + grad + '"></span><span>' + (d.coverage_label || "Ribo-seq") +
        (v.log ? " (log2)" : "") + ': low &rarr; high</span><span class="rcs-sw" style="background:' + hex(NEUTRAL) +
        '"></span><span>none</span>';
    } else if (mode === "hydrophobicity") return "<span>Hydrophobicity: hydrophilic (green) &rarr; hydrophobic (red)</span>";
    else {
      var g = "linear-gradient(90deg," + [0, 0.25, 0.5, 0.75, 1].map(function (t) { return hex(hsl(240 * (1 - t), 0.75, 0.5)); }).join(",") + ")";
      return '<span class="rcs-grad" style="background:' + g + '"></span><span>N-terminus &rarr; C-terminus</span>';
    }
    return items.map(function (it) {
      return '<span class="rcs-sw" style="background:' + it[0] + '"></span><span>' + escapeHTML(it[1]) + "</span>";
    }).join("");
  }
  function escapeHTML(s) {
    return String(s).replace(/[&<>"']/g, function (c) { return ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"})[c]; });
  }

  var BACKGROUNDS = {light: "#f4f6f8", white: "#ffffff", dark: "#1f2933", black: "#000000"};

  function applyStyle(v) {
    var comp = v.comp; if (!comp) return;
    comp.removeAllRepresentations();
    var color = schemeFor(v, v.mode);
    var big = (v.nRes || 0) > 1500;
    var main = {color: color};
    if (v.style === "cartoon") comp.addRepresentation("cartoon", main);
    else if (v.style === "cartoon_surface") {
      comp.addRepresentation("cartoon", main);
      comp.addRepresentation("surface", {color: color, opacity: 0.35, side: "front", surfaceType: big ? "sas" : "av", useWorker: true});
    } else if (v.style === "surface") comp.addRepresentation("surface", {color: color, surfaceType: big ? "sas" : "av", useWorker: true});
    else if (v.style === "sticks") comp.addRepresentation("licorice", {color: color, sele: "not hydrogen"});
    else if (v.style === "spheres") comp.addRepresentation("spacefill", {color: color});
    else comp.addRepresentation("backbone", {color: color});
    v.root.querySelector(".rcs-legend").innerHTML = legendHTML(v, v.mode);
  }

  function setInfo(v, html) { v.root.querySelector(".rcs-hover").innerHTML = html; }

  function hoverText(v, atom) {
    if (!atom) return "";
    var i = atom.resno - 1, d = v.data, parts = ["<b>" + escapeHTML(atom.resname) + " " + atom.resno + "</b>"];
    if (d.plddt_in_bfactor) parts.push("pLDDT " + atom.bfactor.toFixed(1));
    parts.push(sseOf(atom));
    if (d.coverage && d.coverage[i] !== undefined) parts.push((d.coverage_label || "Ribo-seq") + " " + (+d.coverage[i]).toFixed(1));
    if (d.features && d.features.values[i] !== null && d.features.values[i] >= 0)
      parts.push(escapeHTML(d.features.labels[d.features.values[i]]));
    return parts.join(" &middot; ");
  }

  function bindControls(v) {
    var r = v.root;
    var q = function (s) { return r.querySelector(s); };
    q(".rcs-color").addEventListener("change", function (e) { v.mode = e.target.value; toggleLog(v); applyStyle(v); });
    q(".rcs-style").addEventListener("change", function (e) { v.style = e.target.value; applyStyle(v); });
    q(".rcs-bg").addEventListener("change", function (e) {
      v.stage.setParameters({backgroundColor: BACKGROUNDS[e.target.value] || e.target.value});
      r.classList.toggle("rcs-dark", e.target.value === "dark" || e.target.value === "black");
    });
    q(".rcs-log").addEventListener("change", function (e) { v.log = e.target.checked; applyStyle(v); });
    q(".rcs-spin").addEventListener("click", function (e) {
      v.spin = !v.spin; v.stage.setSpin(v.spin); e.currentTarget.classList.toggle("active", v.spin);
    });
    q(".rcs-reset").addEventListener("click", function () { v.stage.autoView(400); });
    q(".rcs-full").addEventListener("click", function () { v.stage.toggleFullscreen(r.querySelector(".rcs-stage-wrap")); });
    q(".rcs-png").addEventListener("click", function () {
      v.stage.makeImage({factor: 2, antialias: true, trim: false, transparent: false}).then(function (blob) {
        var a = document.createElement("a");
        a.href = URL.createObjectURL(blob);
        a.download = (v.data.file_label || "structure") + ".png";
        document.body.appendChild(a); a.click(); a.remove();
      });
    });
  }

  function toggleLog(v) {
    var lab = v.root.querySelector(".rcs-log-wrap");
    if (lab) lab.style.display = v.mode === "ribo" ? "" : "none";
  }

  function setOptions(v) {
    var sel = v.root.querySelector(".rcs-color"), d = v.data;
    Array.prototype.forEach.call(sel.options, function (o) {
      var ok = !((o.value === "ribo" && !d.coverage) || (o.value === "features" && !d.features) ||
                 (o.value === "plddt" && !d.plddt_in_bfactor));
      o.disabled = !ok; o.hidden = !ok;
    });
    var pref = d.default_color || "plddt";
    if (sel.querySelector('option[value="' + pref + '"]').disabled) pref = d.plddt_in_bfactor ? "plddt" : "rainbow";
    sel.value = pref; v.mode = pref; toggleLog(v);
  }

  // Fetch the structure file (gzip files are sent with Content-Encoding: gzip, so the browser inflates them)
  function fetchStructure(msg) {
    return fetch(msg.url, {credentials: "same-origin"}).then(function (r) {
      if (!r.ok) throw new Error("structure file HTTP " + r.status);
      if (msg.ext !== "cif") return r.blob();
      return r.text().then(function (t) { return new Blob([cleanCif(t)], {type: "text/plain"}); });
    });
  }
  // NGL 2.0 fails on two categories of AlphaFold DB v6 mmCIF files (_pdbx_audit_revision_history,
  // _struct_conf); drop them (NGL then assigns secondary structure itself).
  function cleanCif(t) {
    return t.split("\n#\n").filter(function (b) {
      return b.indexOf("_pdbx_audit_revision_history.") < 0 && b.indexOf("_struct_conf.") < 0;
    }).join("\n#\n");
  }

  function load(msg) {
    var root = document.getElementById(msg.id);
    if (!root) {  // UI not in the DOM yet (renderUI in flight): retry briefly
      msg._tries = (msg._tries || 0) + 1;
      if (msg._tries < 100) setTimeout(function () { load(msg); }, 50);
      return;
    }
    var status = root.querySelector(".rcs-status");
    status.textContent = "Loading structure...";
    root.querySelector(".rcs-title").textContent = msg.title || "";
    root.querySelector(".rcs-sub").textContent = msg.subtitle || "";
    var t0 = performance.now();
    loadNGL(msg.ngl_url).then(function (NGL) {
      var v = viewers[msg.id];
      var stageEl = root.querySelector(".rcs-stage");
      if (!v || v.stageEl !== stageEl) {
        if (v && v.stage) try { v.stage.dispose(); } catch (e) {}
        var bg = root.querySelector(".rcs-bg").value;
        v = {root: root, stageEl: stageEl, mode: "plddt", style: root.querySelector(".rcs-style").value, log: false, spin: false};
        v.stage = new NGL.Stage(stageEl, {backgroundColor: BACKGROUNDS[bg] || bg, tooltip: false, quality: "medium"});
        v.stage.signals.hovered.add(function (p) {
          var atom = p && (p.atom || p.closestBondAtom);
          setInfo(v, atom ? hoverText(v, atom) : "");
        });
        window.addEventListener("resize", function () { v.stage.handleResize(); });
        viewers[msg.id] = v;
        bindControls(v);
      }
      v.data = msg;
      v.stage.removeAllComponents();
      return fetchStructure(msg).then(function (blob) {
        return v.stage.loadFile(blob, {ext: msg.ext, defaultRepresentation: false});
      })
        .then(function (comp) {
          v.comp = comp;
          var n = 0;
          comp.structure.eachResidue(function (r) { if (r.resno > n) n = r.resno; });
          v.nRes = n;
          setOptions(v);
          applyStyle(v);
          comp.autoView();
          var ms = Math.round(performance.now() - t0);
          status.textContent = n + " residues, drawn in " + ms + " ms";
          root.setAttribute("data-rcs-ready", "1");
          root.setAttribute("data-rcs-ms", ms);
        });
    }).catch(function (e) {
      status.textContent = "Could not show the structure: " + (e && e.message ? e.message : e);
    });
  }

  // Handshake: each new viewer container tells the server it is ready (handler registered, element in
  // the DOM); the server then sends "rc-structure-load". Avoids messages that arrive before this script.
  function announce() {
    document.querySelectorAll(".rcs-root:not([data-rcs-announced])").forEach(function (root) {
      root.setAttribute("data-rcs-announced", "1");
      var input = root.getAttribute("data-ready-input");
      if (input && window.Shiny && Shiny.setInputValue) Shiny.setInputValue(input, Date.now(), {priority: "event"});
    });
  }
  function setup() {
    Shiny.addCustomMessageHandler("rc-structure-load", load);
    announce();
    new MutationObserver(function () { announce(); }).observe(document.body, {childList: true, subtree: true});
  }
  window.rcStructureViewer = {load: load, viewers: viewers};
  if (window.Shiny && Shiny.addCustomMessageHandler) setup();
  else document.addEventListener("shiny:connected", setup, {once: true});
})();
