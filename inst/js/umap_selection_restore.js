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
  var api = { key: key, save: save, load: load, forget: forget, storage: storage };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  root.RcSelectRestore = api;
  if (typeof document === "undefined") return;
  function boot() {
    if (!(root.Shiny && Shiny.addCustomMessageHandler) || api.handler) return;
    api.handler = true;
    Shiny.addCustomMessageHandler("rcSelectRestore", function (m) {
      if (m.op === "save") api.lastSaved = save(storage(), m.collection, m.json);
      else if (m.op === "forget") forget(storage(), m.collection);
      else if (m.op === "query") Shiny.setInputValue(m.input, { collection: m.collection, json: load(storage(), m.collection), nonce: Date.now() }, { priority: "event" });
    });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot); else boot();
  if (root.jQuery) root.jQuery(document).on("shiny:connected", boot);
})(typeof window !== "undefined" ? window : globalThis);
