// Export menu (R/rc_export.R): "Figure (PNG / SVG)" downloads the plotly graph of a page.
// The server sends {plotId, format, filename, scope, scale}; the graph is the element with that id
// (a plotly output div), else the first visible .js-plotly-plot inside `scope` (a CSS selector) or
// inside the active tab pane. Pure helpers are exported for the node test (test_rc_export_js.R).
(function (root) {
  'use strict';
  function isPlot(el) { return !!(el && el.classList && el.classList.contains('js-plotly-plot')); }
  function visible(el) { return !!(el && (el.offsetWidth || el.offsetHeight || (el.getClientRects && el.getClientRects().length))); }
  // Find the plotly graph div: by id (the div itself or a plot inside it), then by scope, then the active tab.
  function findPlot(doc, plotId, scope) {
    var el = plotId ? doc.getElementById(plotId) : null;
    if (isPlot(el)) return el;
    if (el && el.querySelector) { var inner = el.querySelector('.js-plotly-plot'); if (inner) return inner; }
    var roots = [];
    if (scope) { var s = doc.querySelector(scope); if (s) roots.push(s); }
    var pane = doc.querySelector('.tab-pane.active');
    if (pane) roots.push(pane);
    for (var i = 0; i < roots.length; i++) {
      var plots = roots[i].querySelectorAll('.js-plotly-plot');
      for (var j = 0; j < plots.length; j++) if (visible(plots[j])) return plots[j];
      if (plots.length) return plots[0];
    }
    return null;
  }
  function safeName(name) {
    var x = String(name || 'ribocrypt').replace(/[^A-Za-z0-9._-]+/g, '_').replace(/^_+|_+$/g, '');
    return x || 'ribocrypt';
  }
  function imageOptions(gd, msg) {
    var format = msg.format === 'svg' ? 'svg' : 'png';
    var w = (gd && gd.offsetWidth) || 900, h = (gd && gd.offsetHeight) || 500;
    return { format: format, filename: safeName(msg.filename), width: w, height: h,
             scale: format === 'png' ? (msg.scale || 2) : 1 };
  }
  function exportImage(msg) {
    var doc = root.document;
    var gd = findPlot(doc, msg.plotId, msg.scope);
    var report = function (ok, error) {
      if (msg.resultInputId && root.Shiny && root.Shiny.setInputValue)
        root.Shiny.setInputValue(msg.resultInputId, { ok: ok, error: error || '', format: msg.format, nonce: Math.random() }, { priority: 'event' });
    };
    if (!gd || !root.Plotly) { report(false, 'No figure on this page yet'); return null; }
    var opts = imageOptions(gd, msg);
    return root.Plotly.downloadImage(gd, opts).then(function () { report(true); }, function (e) { report(false, String(e)); });
  }
  var api = { findPlot: findPlot, safeName: safeName, imageOptions: imageOptions, exportImage: exportImage };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  root.rcExport = api;
  if (root.Shiny && root.Shiny.addCustomMessageHandler && !root.rcExportInstalled) {
    root.rcExportInstalled = true;
    root.Shiny.addCustomMessageHandler('rc-export-image', exportImage);
  }
})(typeof window !== 'undefined' ? window : globalThis);
