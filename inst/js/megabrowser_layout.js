(function () {
  // Heatmap matrices arrive as base64 little-endian float32, row-major (megabrowser_matrix_base64);
  // htmlwidgets evaluates window.rcMegaDecode(...) in the widget payload. NaN -> null (missing cell).
  window.rcMegaDecode = function (b64, rows, cols) {
    const bin = atob(b64), bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    const values = new Float32Array(bytes.buffer), z = new Array(rows);
    for (let r = 0; r < rows; r++) {
      const row = new Array(cols);
      for (let c = 0; c < cols; c++) { const v = values[r * cols + c]; row[c] = v === v ? v : null; }
      z[r] = row;
    }
    return z;
  };
  if (window.rcMegaLayoutBound) return;
  window.rcMegaLayoutBound = true;
  const pending = new WeakMap();
  // Binned overview (more libraries than rows sent): a y zoom asks the server for the visible rows at
  // full resolution (input <ns>mb_zoom_rows -> message "rc-mega-rows"); a full-range view restores
  // the overview kept on the plot.
  function zoomRange(event) {
    if (Array.isArray(event['yaxis.range'])) return event['yaxis.range'];
    if (event['yaxis.range[0]'] !== undefined) return [event['yaxis.range[0]'], event['yaxis.range[1]']];
    return null;
  }
  function onZoom(plot, event) {
    const trace = plot.data && plot.data[0];
    if (!trace || !trace.meta || !trace.meta.rc_mega_binned || !plot.rcMegaOverview) return;
    const range = zoomRange(event);
    if (!range && !event['yaxis.autorange']) return;
    const y0 = range ? Math.min(range[0], range[1]) : 0.5, y1 = range ? Math.max(range[0], range[1]) : trace.meta.rc_mega_rows + 0.5;
    clearTimeout(plot.rcMegaZoomTimer);
    if (y1 - y0 >= trace.meta.rc_mega_rows - 0.5) {
      if (plot.rcMegaZoomed) {
        plot.rcMegaZoomed = false;
        window.Plotly.restyle(plot, plot.rcMegaOverview, [0]);
      }
      return;
    }
    const prefix = plot.id.replace(/myPlotlyPlot$/, '');
    plot.rcMegaZoomTimer = setTimeout(function () {
      if (window.Shiny) window.Shiny.setInputValue(prefix + 'mb_zoom_rows', {y0: y0, y1: y1}, {priority: 'event'});
    }, 150);
  }
  function bindZoom(plot, tries) {
    const trace = plot && plot.data && plot.data[0];
    if (!trace) { if (tries > 0) setTimeout(function () { bindZoom(plot, tries - 1); }, 200); return; }
    if (typeof plot.on !== 'function' || !trace.meta || !trace.meta.rc_mega_binned) return;
    plot.rcMegaOverview = {z: [trace.z], y: [trace.y], customdata: [trace.customdata], text: [trace.text]};
    plot.rcMegaZoomed = false;
    if (plot.rcMegaZoomFn) plot.removeListener('plotly_relayout', plot.rcMegaZoomFn);
    plot.rcMegaZoomFn = function (event) { onZoom(plot, event); };
    plot.on('plotly_relayout', plot.rcMegaZoomFn);
  }
  if (window.Shiny && window.Shiny.addCustomMessageHandler) {
    window.Shiny.addCustomMessageHandler('rc-mega-rows', function (msg) {
      const plot = document.getElementById(msg.id);
      if (!plot || !plot.data) return;
      const update = {z: [window.rcMegaDecode(msg.z, msg.rows, msg.cols)], y: [msg.y]};
      if (msg.customdata) update.customdata = [window.rcMegaDecode(msg.customdata, msg.rows, msg.cols)];
      if (msg.text) update.text = [msg.text];
      plot.rcMegaZoomed = true;
      window.Plotly.restyle(plot, update, [0]);
    });
  }
  function margins(workspace, plot) {
    if (!plot.closest('.mega-plot-main')) return;
    if (!plot.rcMegaMargins) plot.rcMegaMargins = {left: plot._fullLayout.margin.l, right: plot._fullLayout.margin.r};
    const small = workspace.clientWidth < 600;
    const left = small ? 30 : plot.rcMegaMargins.left;
    const right = small ? 10 : plot.rcMegaMargins.right;
    if (plot._fullLayout.margin.l !== left || plot._fullLayout.margin.r !== right) {
      window.Plotly.relayout(plot, {'margin.l': left, 'margin.r': right});
    }
  }
  function resize(workspace) {
    cancelAnimationFrame(pending.get(workspace));
    pending.set(workspace, requestAnimationFrame(function () {
      workspace.querySelectorAll('.js-plotly-plot').forEach(function (plot) {
        if (plot._fullLayout && plot.offsetWidth && plot.offsetHeight) {
          margins(workspace, plot);
          window.Plotly.Plots.resize(plot);
        }
      });
    }));
  }
  window.addEventListener('resize', function () {
    document.querySelectorAll('.mega-workspace').forEach(resize);
  });
  jQuery(document).on('shiny:value', function (event) {
    const target = event.target && typeof event.target.closest === 'function' ? event.target : document.getElementById(event.name);
    if (target && /myPlotlyPlot$/.test(target.id || '')) setTimeout(function () { bindZoom(target, 10); }, 0);
    const workspace = target && target.closest('.mega-workspace');
    if (workspace && workspace.clientWidth < 600) setTimeout(function () {resize(workspace);}, 150);
  });
  document.addEventListener('input', function (event) {
    if (!event.target.matches('.mega-height-control')) return;
    const workspace = event.target.closest('.mega-workspace');
    workspace.style.setProperty('--mega-height', event.target.value + 'px');
    resize(workspace);
  });
  document.addEventListener('change', function (event) {
    if (!event.target.matches('.mega-sidebar-control,.mega-focus-control')) return;
    const workspace = event.target.closest('.mega-workspace');
    if (event.target.matches('.mega-sidebar-control')) workspace.classList.toggle('mega-hide-sidebar', !event.target.checked);
    else workspace.classList.toggle('mega-focus-heatmap', event.target.checked);
    resize(workspace);
  });
  document.addEventListener('click', function (event) {
    const button = event.target.closest('.mega-reset-view');
    if (!button) return;
    const workspace = button.closest('.mega-workspace');
    const plot = workspace.querySelector('[id$="-myPlotlyPlot"]');
    if (plot && plot._fullLayout) plot.emit('plotly_doubleclick');
  });
}());
