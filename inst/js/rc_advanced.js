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
  function check(id, value) {
    document.querySelectorAll('details.rc-advanced').forEach(function (d) {
      var defs = defaultsOf(d);
      if (Object.prototype.hasOwnProperty.call(defs, id) && differs(value, defs[id])) d.open = true;
    });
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
  window.rcAdvanced = { check: check, scan: scan, differs: differs };
  if (window.jQuery) {
    jQuery(document).on('shiny:inputchanged', function (ev) { check(ev.name, ev.value); });
    jQuery(document).on('shiny:sessioninitialized', function () { setTimeout(scan, 0); });
  }
  if (typeof module !== 'undefined' && module.exports) module.exports = { differs: differs };
})();
