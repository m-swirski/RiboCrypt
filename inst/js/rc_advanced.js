// Progressive disclosure (design 2026-12-04): power-user controls live in a closed <details class="rc-advanced">.
// The inputs stay bound while hidden (URLs, share links, bookmarks and server code read them unchanged).
// data-rc-defaults = JSON {inputId: defaultValue}; when any of them holds another value (restored link,
// bookmark, recipe, server update) the drawer opens so the active setting is never invisible.
(function () {
  if (window.rcAdvanced) return;
  function defaultsOf(d) { try { return JSON.parse(d.getAttribute('data-rc-defaults') || '{}'); } catch (e) { return {}; } }
  function differs(value, def) {
    if (value === undefined || value === null) return false;
    if (Array.isArray(value)) value = value.join(',');
    if (value === '') return false;  // selectize / select without choices yet (still loading), not a user setting
    var v = String(value), d = String(def);
    if (/^(true|false)$/i.test(v) && /^(true|false)$/i.test(d)) return v.toLowerCase() !== d.toLowerCase();  // R TRUE vs JS true
    return v !== d;
  }
  // input id -> [[drawer, default], ...], parsed once: check() runs for every input change (hundreds while a session
  // starts) and parsing every drawer's JSON each time cost ~0.4 s of client CPU per page load (2026-12-09).
  // Rebuilt when an input of a drawer not indexed yet is bound (new UI) or an indexed drawer left the page. No live
  // HTMLCollection here: on a page that is still changing it walks the whole document on every access.
  var index = null, members = [];
  function lookup(id) {
    if (index === null || members.some(function (d) { return !d.isConnected; })) {
      index = {}; members = Array.prototype.slice.call(document.querySelectorAll('details.rc-advanced'));
      members.forEach(function (d) {
        var defs = defaultsOf(d);
        Object.keys(defs).forEach(function (k) { (index[k] = index[k] || []).push([d, defs[k]]); });
      });
    }
    return Object.prototype.hasOwnProperty.call(index, id) ? index[id] : null;
  }
  function check(id, value) {
    var hits = lookup(id);
    if (!hits) return;
    hits.forEach(function (h) { if (!h[0].open && differs(value, h[1])) h[0].open = true; });
  }
  function scan() {
    document.querySelectorAll('details.rc-advanced').forEach(function (d) {
      var defs = defaultsOf(d);
      Object.keys(defs).forEach(function (id) {
        var e = document.getElementById(id);
        if (!e) return;
        var v = e.type === 'checkbox' ? e.checked : ('value' in e ? e.value : undefined);  // checkbox value is always 'on'
        if (differs(v, defs[id])) d.open = true;
      });
    });
  }
  window.rcAdvanced = { check: check, scan: scan, differs: differs, reindex: function () { index = null; } };
  if (window.jQuery) {
    jQuery(document).on('shiny:inputchanged', function (ev) { check(ev.name, ev.value); });
    jQuery(document).on('shiny:bound', function (ev) {  // an input of a drawer that is not indexed yet: new UI
      var d = ev.target && ev.target.closest ? ev.target.closest('details.rc-advanced') : null;
      if (d && members.indexOf(d) < 0) index = null;
    });
    jQuery(document).on('shiny:sessioninitialized', function () { setTimeout(scan, 0); });
  }
  if (typeof module !== 'undefined' && module.exports) module.exports = { differs: differs, check: check };
})();
