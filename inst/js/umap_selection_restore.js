// Select page: remember the last selection per species in the browser (app v2 phase 3, ideas S7).
// The server sends the groups as JSON after every change ("save" / "forget") and asks for them when a collection
// opens ("query"); the answer goes back as a Shiny input. localStorage can be missing, full or blocked (private
// windows): every access is wrapped, and the page works without it.
// Custom message "rcSelectRestore": {op: "query", input, collection} | {op: "save", collection, json} |
// {op: "forget", collection}. Stored value: {v: 1, t: <ms>, s: <json text>} under "rc.select.last::<collection>".
(function (root) {
  "use strict";
  var PREFIX = "rc.select.last::", MAX_CHARS = 1500000;
  function storage() { try { return root.localStorage || null; } catch (e) { return null; } }
  function key(collection) { return PREFIX + String(collection || ""); }
  function save(store, collection, json, now) {
    if (!store || !collection || typeof json !== "string" || json.length > MAX_CHARS) return false;
    try { store.setItem(key(collection), JSON.stringify({ v: 1, t: now || Date.now(), s: json })); return true; } catch (e) { return false; }
  }
  function load(store, collection) {
    if (!store || !collection) return null;
    try {
      var raw = store.getItem(key(collection)); if (!raw) return null;
      var o = JSON.parse(raw);
      return o && o.v === 1 && typeof o.s === "string" ? o.s : null;
    } catch (e) { return null; }
  }
  function forget(store, collection) {
    if (!store || !collection) return false;
    try { store.removeItem(key(collection)); return true; } catch (e) { return false; }
  }
  // Does a URL carry a selection or a view setting (share link, Observatory URL, explorer recipe)? Asked at page load,
  // before the app rewrites the URL: a link with any state is never mixed with the stored selection (Hakon 2026-12-13).
  // Same list as rc_link_state_keys() in R/app_link_state.R (a test compares them).
  var URL_KEYS = ["subset", "subset_hash", "run", "runs", "study", "selection", "selections", "explorer_recipe", "libraries", "scope",
    "locus", "locus_set", "motif", "isoform", "region", "tab", "translon",
    "dstudy", "dcontrast", "dview", "dmeasures", "dsource", "dref", "dcmp", "dwithin", "min_reads", "scale", "site", "other_species", "top_n", "rl_value", "rl_group", "rl_sort", "rl_reads", "rl_quality", "preset", "hv",
    "tsearch", "tcols", "torder", "tside", "tsimple", "ov",
    "qc_mapper", "qc_anchor", "qc_scope", "qc_grade_by", "qc_colour", "qc_hist", "qc_x", "qc_y",
    "ml_window", "ml_norm", "ml_colour", "ml_min", "ml_order", "ml_max", "ml_within", "ml_a", "ml_b",
    "gene", "tx", "library", "obs_state", "census_species", "census_by"];
  function urlHasSelection(search, hash) {
    var names = [];
    try {
      new URLSearchParams(String(search || "")).forEach(function (v, k) { names.push(k); });
      var h = String(hash || ""), i = h.indexOf("?");
      if (i >= 0) new URLSearchParams(h.slice(i + 1)).forEach(function (v, k) { names.push(k); });
    } catch (e) { return false; }
    return names.some(function (k) { return URL_KEYS.indexOf(k) >= 0; });
  }
  var api = { key: key, save: save, load: load, forget: forget, storage: storage, urlHasSelection: urlHasSelection, URL_KEYS: URL_KEYS };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.RcSelectRestore = api;
  if (typeof document === "undefined") return;
  var arrivedWithSelection = urlHasSelection(root.location.search, root.location.hash);
  function boot() {
    if (!(root.Shiny && Shiny.addCustomMessageHandler) || api.handler) return;
    api.handler = true;
    Shiny.addCustomMessageHandler("rcSelectRestore", function (m) {
      if (m.op === "save") api.lastSaved = save(storage(), m.collection, m.json);
      else if (m.op === "forget") forget(storage(), m.collection);
      else if (m.op === "query") Shiny.setInputValue(m.input, { collection: m.collection, json: load(storage(), m.collection), url_selection: arrivedWithSelection, nonce: Date.now() }, { priority: "event" });
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot); else boot();
  if (root.jQuery) root.jQuery(document).on("shiny:connected", boot);
})(typeof window !== "undefined" ? window : globalThis);
