// First-render gate (Håkon 2026-12-09: "if a user enters with a non default url, like straight to browser, ... it
// should render browser first (and all it needs), the organism wheel does not have to render until browser is done").
// Tells the server (input$rc_first_render) and the page (document event "rc:first-render", window.rcFirstRender.done)
// when the tab the visitor landed on has finished its first render: the server waits for it before it builds the
// modules of hidden pages in idle time (on_first_tab(prewarm = ...)), Home defers its atlas work while hidden.
// Rendered = Shiny idle, no auto-draw click waiting, no visible output recalculating, every visible Plotly output that
// got a value drawn,
// for `quietMs` in a row; or `maxMs` after the page started (never blocks the idle work for longer).
(function () {
  var opts = { pollMs: 150, quietMs: 500, maxMs: 15000 };
  // Pure decision on a snapshot (exported for the Node test): {busy, values, outputs: [{visible, recalculating,
  // plotly, hasValue, drawn}]} -> true when the landing tab has rendered
  function settled(s) {
    if (s.busy || s.values < 1) return false;
    for (var i = 0; i < s.outputs.length; i++) {
      var o = s.outputs[i];
      if (!o.visible) continue;
      if (o.recalculating) return false;
      if (o.plotly && o.hasValue && !o.drawn) return false;
    }
    return true;
  }
  if (typeof module !== 'undefined' && module.exports) { module.exports = { settled: settled, opts: opts }; return; }
  if (window.rcFirstRender) return;
  var state = window.rcFirstRender = { done: false, ms: null, reason: null };
  var valued = {}, nValues = 0, quietSince = null, timer = null, started = null;
  // Shown on screen: laid out with a size and not visibility:hidden (a hidden page can be laid out invisibly so its
  // outputs render in idle time, e.g. the gene card). offsetParent first: one layout per poll, styles of few elements.
  function visible(el) {
    if (el.offsetParent === null || !(el.offsetWidth || el.offsetHeight)) return false;
    if (el.checkVisibility) return el.checkVisibility({ visibilityProperty: true, checkVisibilityCSS: true });
    return getComputedStyle(el).visibility !== 'hidden';
  }
  function snapshot() {
    var outs = document.querySelectorAll('.shiny-bound-output'), list = [];
    for (var i = 0; i < outs.length; i++) {
      var el = outs[i];
      if (!visible(el)) { list.push({ visible: false }); continue; }
      var plotly = el.classList.contains('plotly') && el.classList.contains('html-widget-output');
      list.push({ visible: true, recalculating: el.classList.contains('recalculating'), plotly: plotly,
                  hasValue: !!valued[el.id], drawn: !plotly || !!(el._fullLayout && el.querySelector('.main-svg')) });
    }
    return { busy: document.documentElement.classList.contains('shiny-busy'), values: nValues, outputs: list };
  }
  function finish(reason) {
    if (state.done) return;
    state.done = true; state.ms = Math.round(performance.now()); state.reason = reason;
    clearInterval(timer);
    var tab = null;
    try { var a = document.querySelector('#navbarID a.active, .navbar a.nav-link.active'); tab = a && a.getAttribute('data-value'); } catch (e) {}
    if (window.Shiny && window.Shiny.setInputValue)
      window.Shiny.setInputValue('rc_first_render', { ms: state.ms, reason: reason, tab: tab }, { priority: 'event' });
    try { document.dispatchEvent(new CustomEvent('rc:first-render', { detail: state })); } catch (e) {}
  }
  function poll() {
    if (state.done) return;
    var now = performance.now();
    if (now - started > opts.maxMs) return finish('timeout');
    // cheap checks first: no DOM scan while the server computes or before the first output arrived
    // (an auto-draw click still waiting for its selects, rc_flow_js() clickWhenReady, counts as not drawn)
    if (nValues < 1 || window.rcPendingClicks > 0 || document.documentElement.classList.contains('shiny-busy') ||
        !settled(snapshot())) { quietSince = null; return; }
    if (quietSince === null) quietSince = now;
    if (now - quietSince >= opts.quietMs) finish('rendered');
  }
  if (!window.jQuery) return;
  jQuery(document).on('shiny:value', function (e) { if (!valued[e.name]) { valued[e.name] = true; nValues++; } });
  jQuery(document).on('shiny:sessioninitialized', function () {
    if (timer) return;
    started = performance.now();
    timer = setInterval(poll, opts.pollMs);
  });
})();
