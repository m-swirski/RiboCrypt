// Tracks plot redraws with Plotly.react when the figure keeps its structure (t1210-rc-speed-r4, Håkon 2026-12-10).
// Plotly outputs with class "rc-plotly-react-tracks": a new value whose structure signature (axes of the layout,
// the axis pair and type of every trace kind, plot height) equals the drawn one runs the htmlwidget's own
// renderValue with two substitutions: Plotly.purge only drops the event listeners (and the RiboCrypt hook
// cleanups) instead of tearing down the DOM and WebGL contexts, and Plotly.newPlot becomes Plotly.react. Every
// handler of the widget and of the render hooks (render_on_zoom, select_region_on_click, local y zoom, dynamic
// display) is bound again exactly as after a newPlot. A changed structure (subplots / rows added or removed,
// heatmap <-> profile, frames, junction / mappability / multimapper tracks, height) takes the full purge + newPlot.
// options(RiboCrypt.tracks_plotly_react = FALSE) leaves the class off (old path for every redraw).
(function () {
  function signature(x) {
    if (!x || !x.data || !x.layout) return null;
    var lay = x.layout, axes = [], kinds = {};
    for (var k in lay) if (/^[xy]axis\d*$/.test(k)) axes.push(k + ':' + JSON.stringify((lay[k] || {}).domain || null) + ':' + ((lay[k] || {}).type || ''));
    axes.sort();
    for (var i = 0; i < x.data.length; i++) {
      var t = x.data[i] || {};
      kinds[(t.type || 'scatter') + '|' + (t.xaxis || 'x') + '|' + (t.yaxis || 'y')] = true;
    }
    return JSON.stringify([axes, Object.keys(kinds).sort(), lay.height || null, !!(x.layout.transition)]);
  }

  function reactPurge(gd) {
    if (typeof gd._localYCleanup === 'function') gd._localYCleanup();
    if (typeof gd._rcDynamicCleanup === 'function') gd._rcDynamicCleanup();
    if (typeof gd.removeAllListeners === 'function') gd.removeAllListeners();
  }

  // Render hooks marked rc_predraw (dynamic display client, local y zoom) run once before the draw with
  // elem = null and put the figure in the state they would restyle / relayout it to right after the draw, so a
  // Tracks draw is one Plotly call instead of draw + restyle + relayout (rc_loadtime 2026-12-24;
  // options(RiboCrypt.tracks_predraw = FALSE) leaves the markers off). Each hook checks
  // the drawn plot again and restyles / relayouts only if it differs from the prepared state.
  // as htmlwidgets' tryEval (hook code may end with ';')
  function toFunction(code) {
    try { return (0, eval)('(' + code + ')'); } catch (e) { if (!(e instanceof SyntaxError)) throw e; }
    return (0, eval)(code);
  }

  // rc_predraw = "react": only when the draw goes through Plotly.react (local y zoom: on a purge + newPlot draw a predrawn
  // y range lost the top tick label and grid line in the screenshot, review2 2026-12-24; there it relayouts after the draw)
  function predraw(el, data, react) {
    var x = data && data.x, hooks = data && data.jsHooks && data.jsHooks.render;
    if (!x || !Array.isArray(x.data) || !x.layout || !Array.isArray(hooks) || (x.frames && x.frames.length)) return;
    var xa = x.layout.xaxis || {}, m = x.layout.margin || {}, dom = Array.isArray(xa.domain) ? xa.domain : [0, 1];
    var width = ((el && el.clientWidth) || 800) - (typeof m.l === 'number' ? m.l : 80) - (typeof m.r === 'number' ? m.r : 80);
    for (var i = 0; i < hooks.length; i++) {
      var h = hooks[i];
      if (!h || !h.data || !h.data.rc_predraw || typeof h.code !== 'string') continue;
      if (h.data.rc_predraw === 'react' && !react) continue;
      try {
        h.data.__length_px = width * (dom[1] - dom[0]);
        toFunction(h.code)(null, x, h.data);
      } catch (e) { if (window.console) console.error('RiboCrypt predraw', e); }
    }
  }

  function patch() {
    if (!window.Shiny || !Shiny.outputBindings || !Shiny.outputBindings.getBindings) return false;
    var list = Shiny.outputBindings.getBindings(), entry = null;
    for (var i = 0; i < list.length; i++) if ((list[i].name || (list[i].binding && list[i].binding.name)) === 'plotly') entry = list[i];
    if (!entry || !entry.binding) return false;
    var b = entry.binding;
    if (b.__rcTracksReact) return true;
    var orig = b.renderValue;
    b.renderValue = function (el, data) {
      if (!(el.classList && el.classList.contains('rc-plotly-react-tracks'))) return orig.call(this, el, data);
      var x = data && data.x, inst = el.htmlwidget_data_init_result;
      var sig = signature(x);
      var same = sig !== null && !(x.frames && x.frames.length) && el.__rcTracksSig === sig && inst && inst.plotly && el._fullLayout && window.Plotly && Plotly.react;
      el.__rcTracksSig = sig;
      el.__rcTracksLast = same ? 'react' : 'newPlot';
      predraw(el, data, !!same);
      if (!same) return orig.call(this, el, data);
      var P = window.Plotly, purge = P.purge, newPlot = P.newPlot;
      P.purge = function (gd) { reactPurge(gd); };
      P.newPlot = function (gd, fig) { return P.react(gd, fig.data, fig.layout, fig.config); };
      try { return orig.call(this, el, data); } finally { P.purge = purge; P.newPlot = newPlot; }
    };
    b.__rcTracksReact = true;
    return true;
  }
  if (typeof module !== 'undefined' && module.exports) { module.exports = {signature: signature, reactPurge: reactPurge, predraw: predraw}; return; }
  // the plotly binding can register after the connection (Plotly loaded per session): patch on the first value
  // of a Tracks plot too ("shiny:value" fires before the binding renders it)
  if (!patch() && window.jQuery) {
    jQuery(document).on('shiny:connected', function () { patch(); });
    jQuery(document).on('shiny:value', function (e) {
      var el = e.target; if (el && el.classList && el.classList.contains('rc-plotly-react-tracks')) patch(); });
  }
})();
