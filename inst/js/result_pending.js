// result_pending.js (QA 2026-12-14 04): while a page computes the result of a new choice (Differential: study or
// contrast), the summary and the exports of the previous result must not stay visible and active next to the new
// name. A container marked data-rc-pending-inputs="id1 id2 ..." and data-rc-pending-output="<output id>" gets the
// class rc-result-pending at once when one of those inputs changes (client side: the server is busy fitting or
// reading, so nothing it sends would arrive earlier); its [data-rc-pending-action] links and buttons are disabled.
// Both come back together when the summary output (data-rc-pending-output) is sent again: value or error.
// A container with data-rc-pending-recalc="<output id>" is pending while that output recalculates (daily QA
// 2026-12-14 D1: the Heatmap's "Meta-loci of this set" waits until the redraw it hands off is rendered).
(function () {
  var CLASS = 'rc-result-pending';
  function list(el, attr) { return String((el.getAttribute && el.getAttribute(attr)) || '').split(/\s+/).filter(Boolean); }
  function actions(el) { return el.querySelectorAll ? Array.prototype.slice.call(el.querySelectorAll('[data-rc-pending-action]')) : []; }
  function setPending(el, on) {
    if (on) el.classList.add(CLASS); else el.classList.remove(CLASS);
    actions(el).forEach(function (a) {
      if (on) { a.setAttribute('aria-disabled', 'true'); a.setAttribute('tabindex', '-1'); a.classList.add('disabled'); }
      else { a.removeAttribute('aria-disabled'); a.removeAttribute('tabindex'); a.classList.remove('disabled'); }
      if ('disabled' in a && String(a.tagName || '').toUpperCase() === 'BUTTON') a.disabled = !!on;
    });
  }
  // an input of a container changed: pending (returns the containers marked)
  function onInputChanged(roots, name) {
    var hit = [];
    roots.forEach(function (el) { if (list(el, 'data-rc-pending-inputs').indexOf(name) >= 0) { setPending(el, true); hit.push(el); } });
    return hit;
  }
  // an output started recalculating: containers waiting for it are pending
  function onRecalculating(roots, name) {
    var hit = [];
    roots.forEach(function (el) { if (name && el.getAttribute('data-rc-pending-recalc') === name) { setPending(el, true); hit.push(el); } });
    return hit;
  }
  // an output was sent (value or error): containers whose summary (or awaited output) it is are current again
  function onOutput(roots, name) {
    var hit = [];
    roots.forEach(function (el) {
      var mine = el.getAttribute('data-rc-pending-output') === name || el.getAttribute('data-rc-pending-recalc') === name;
      if (name && mine && el.classList.contains(CLASS)) { setPending(el, false); hit.push(el); }
    });
    return hit;
  }
  // Shiny's own client data (.clientdata_output_<id>_width/_hidden/_bg/..., .clientValue-...) is never a pending input
  // and is sent ~10,000 times per session (every output resize / show); a document query per event cost 1.4-1.9 s of
  // main thread in the Heatmap Update plot flow (profile 2026-12-24).
  function internalInput(name) { return typeof name === 'string' && name.charAt(0) === '.'; }
  var api = { CLASS: CLASS, internalInput: internalInput, onInputChanged: onInputChanged, onRecalculating: onRecalculating, onOutput: onOutput, setPending: setPending };
  if (typeof module !== 'undefined' && module.exports) { module.exports = api; return; }
  if (window.rcResultPending) return;
  window.rcResultPending = api;
  var roots = function () { return Array.prototype.slice.call(document.querySelectorAll('[data-rc-pending-inputs],[data-rc-pending-recalc]')); };
  // a click on a disabled export does nothing (an <a download> ignores the disabled attribute)
  document.addEventListener('click', function (e) {
    var a = e.target && e.target.closest ? e.target.closest('.' + CLASS + ' [data-rc-pending-action]') : null;
    if (a) { e.preventDefault(); e.stopImmediatePropagation(); }
  }, true);
  function hook() {
    if (!window.jQuery) return setTimeout(hook, 50);
    jQuery(document).on('shiny:inputchanged', function (e) { if (!internalInput(e.name)) onInputChanged(roots(), e.name); });
    jQuery(document).on('shiny:value shiny:error', function (e) { onOutput(roots(), e.name || (e.target && e.target.id)); });
    jQuery(document).on('shiny:recalculating', function (e) { onRecalculating(roots(), e.name || (e.target && e.target.id)); });
  }
  hook();
})();
