(function () {
  // Heatmap matrices arrive as base64 little-endian float32, row-major (megabrowser_matrix_base64);
  // htmlwidgets evaluates window.rcMegaDecode(...) in the widget payload.
  window.rcMegaDecode = function (b64, rows, cols) {
    const bin = atob(b64), bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    return window.rcMegaRows(new Float32Array(bytes.buffer), rows, cols);
  };
  // Float32Array (row-major) -> array of row views (no copy). A missing cell stays NaN: plotly's heatmap calc
  // cleans NaN and null alike (both become a gap), so the image, colour scale and hover are the same as with
  // nested arrays of numbers / null, and building 1.3 M boxed numbers (~40 ms + GC, ~250 ms per ATF4 draw) is gone.
  window.rcMegaRows = function (values, rows, cols) {
    const z = new Array(rows);
    for (let r = 0; r < rows; r++) z[r] = values.subarray(r * cols, (r + 1) * cols);
    return z;
  };
  // Zoom / pan of the heatmap -> its peer tracks, in the browser (R: megabrowser_add_peer_sync(); the same relayouts
  // as the former server sync sync_megabrowser_x_shiny(): x range to the top summary and gene model, y range to the
  // sidebar, whose rows run the other way). data = {y_max, x_reset, x_peers, y_peer}; bound again after every render.
  function rcMegaAxisEvent(ev, axes) {
    for (let i = 0; i < axes.length; i++) {
      const ax = axes[i], r0 = ev[ax + '.range[0]'], r1 = ev[ax + '.range[1]'], r = ev[ax + '.range'];
      if (r0 !== undefined && r0 !== null && r1 !== undefined && r1 !== null) return {r: [r0, r1]};
      if (Array.isArray(r) && r.length === 2) return {r: [r[0], r[1]]};
      if (ev[ax + '.autorange'] === true) return {auto: true};
    }
    return {};
  }
  function rcMegaSidebarY(y0, y1, yMax) {
    if (yMax !== null && yMax !== undefined) { y0 = (yMax + 1) - y0; y1 = (yMax + 1) - y1; }
    const range = [y0, y1].sort(function (a, b) { return b - a; });
    return {yaxis: {range: range, autorange: false, showticklabels: false, ticks: '', showgrid: false, zeroline: false, title: null}};
  }
  window.rcMegaPeerSyncEvent = function (ev, data) {
    const out = {x: null, y: null};
    if (!ev) return out;
    const xed = rcMegaAxisEvent(ev, ['xaxis', 'xaxis2', 'xaxis3']), yed = rcMegaAxisEvent(ev, ['yaxis', 'yaxis2', 'yaxis3']);
    if (xed.r) out.x = {'xaxis.range': xed.r, 'xaxis.autorange': false};
    else if (xed.auto) out.x = Array.isArray(data.x_reset) && data.x_reset.length === 2 ?
      {'xaxis.range': [data.x_reset[0], data.x_reset[1]], 'xaxis.autorange': false} : {'xaxis.autorange': true};
    const yMax = typeof data.y_max === 'number' ? data.y_max : null;
    if (yed.r) out.y = rcMegaSidebarY(yed.r[0], yed.r[1], yMax);
    else if (yed.auto) out.y = yMax !== null ? rcMegaSidebarY(0.5, yMax + 0.5, yMax) :
      {yaxis: {autorange: 'reversed', showticklabels: false, ticks: '', showgrid: false, zeroline: false, title: null}};
    return out;
  };
  window.rcMegaPeerSync = function (el, data) {
    if (!el || typeof el.on !== 'function') return;
    el.rcMegaSync = data || {};
    if (el.rcMegaSyncFn && typeof el.removeListener === 'function') el.removeListener('plotly_relayout', el.rcMegaSyncFn);
    el.rcMegaSyncFn = function (ev) {
      const sync = window.rcMegaPeerSyncEvent(ev, el.rcMegaSync), d = el.rcMegaSync;
      const apply = function (id, update) { const peer = document.getElementById(id);
        if (peer && peer._fullLayout && window.Plotly) window.Plotly.relayout(peer, update); };
      if (sync.x) (d.x_peers || []).forEach(function (id) { apply(id, Object.assign({}, sync.x)); });
      if (sync.y && d.y_peer) apply(d.y_peer, sync.y);
    };
    el.on('plotly_relayout', el.rcMegaSyncFn);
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
  // Large matrices arrive by reference (trace.meta.rc_blob.<field> = {url, rows, cols}; R: rc_matrix_ref):
  // fetch the float32 bytes (gzip over HTTP), restyle the trace, then bind the zoom on the real rows.
  // A reference that is gone (evicted server store) falls back to the websocket path: the session sends
  // the overview rows as message "rc-mega-rows" (input <ns>mb_zoom_rows with overview = true).
  function loadBlobs(plot, trace) {
    const refs = trace.meta.rc_blob, fields = Object.keys(refs), stamp = (plot.rcMegaBlobStamp || 0) + 1;
    plot.rcMegaBlobStamp = stamp;
    plot.rcMegaBlobLoading = true;
    Promise.all(fields.map(function (field) {
      const ref = refs[field];
      return fetch(ref.url, {credentials: 'same-origin'}).then(function (response) {
        if (!response.ok) throw new Error('blob ' + response.status);
        return response.arrayBuffer();
      }).then(function (buffer) {
        if (buffer.byteLength !== ref.rows * ref.cols * 4) throw new Error('blob size');
        return window.rcMegaRows(new Float32Array(buffer), ref.rows, ref.cols);
      });
    })).then(function (values) {
      if (plot.rcMegaBlobStamp !== stamp || !plot.data || !plot.data[0] || !plot.data[0].meta || plot.data[0].meta.rc_blob !== refs) return;
      const update = {};
      fields.forEach(function (field, i) { update[field] = [values[i]]; });
      plot.rcMegaBlobLoading = false;
      plot.rcMegaBlobLoaded = trace.meta.rc_blob;
      return window.Plotly.restyle(plot, update, [0]).then(function () { bindZoom(plot, 0); });
    }).catch(function () {
      if (plot.rcMegaBlobStamp !== stamp) return;
      plot.rcMegaBlobLoading = false;
      plot.rcMegaBlobLoaded = trace.meta.rc_blob;
      const prefix = plot.id.replace(/myPlotlyPlot$/, '');
      if (window.Shiny) window.Shiny.setInputValue(prefix + 'mb_zoom_rows',
        {y0: 0.5, y1: trace.meta.rc_mega_rows + 0.5, overview: true}, {priority: 'event'});
    });
  }
  // Any other plot whose traces carry meta.rc_blob (Meta-loci heatmaps): fetch each referenced matrix and
  // restyle its trace. A reference that is gone sets input <plot id>_blob_missing (the page may redraw).
  function loadTraceBlobs(plot, tries) {
    if (!plot || !plot.data) { if (tries > 0) setTimeout(function () { loadTraceBlobs(plot, tries - 1); }, 200); return; }
    plot.data.forEach(function (trace, index) {
      const refs = trace.meta && trace.meta.rc_blob;
      if (!refs || trace.rcBlobState) return;
      trace.rcBlobState = 'loading';
      const fields = Object.keys(refs);
      Promise.all(fields.map(function (field) {
        const ref = refs[field];
        return fetch(ref.url, {credentials: 'same-origin'}).then(function (response) {
          if (!response.ok) throw new Error('blob ' + response.status);
          return response.arrayBuffer();
        }).then(function (buffer) {
          if (buffer.byteLength !== ref.rows * ref.cols * 4) throw new Error('blob size');
          return window.rcMegaRows(new Float32Array(buffer), ref.rows, ref.cols);
        });
      })).then(function (values) {
        if (!plot.data || plot.data[index] !== trace) return;
        const update = {};
        fields.forEach(function (field, i) { update[field] = [values[i]]; });
        trace.rcBlobState = 'loaded';
        return window.Plotly.restyle(plot, update, [index]);
      }).catch(function (error) {
        trace.rcBlobState = 'missing';
        console.warn('RiboCrypt: heatmap data of ' + plot.id + ' is no longer available', error);
        if (window.Shiny) window.Shiny.setInputValue(plot.id + '_blob_missing', {trace: index, nonce: Math.random()}, {priority: 'event'});
      });
    });
  }
  function bindZoom(plot, tries) {
    const trace = plot && plot.data && plot.data[0];
    if (!trace) { if (tries > 0) setTimeout(function () { bindZoom(plot, tries - 1); }, 200); return; }
    if (trace.meta && trace.meta.rc_blob && plot.rcMegaBlobLoaded !== trace.meta.rc_blob) {
      if (!plot.rcMegaBlobLoading || plot.rcMegaBlobFor !== trace.meta.rc_blob) { plot.rcMegaBlobFor = trace.meta.rc_blob; loadBlobs(plot, trace); }
      return;
    }
    if (typeof plot.on !== 'function' || !trace.meta || !trace.meta.rc_mega_binned) return;
    plot.rcMegaOverview = {z: [trace.z], y: [trace.y], customdata: [trace.customdata], text: [trace.text]};
    plot.rcMegaZoomed = false;
    if (plot.rcMegaZoomFn) plot.removeListener('plotly_relayout', plot.rcMegaZoomFn);
    plot.rcMegaZoomFn = function (event) { onZoom(plot, event); };
    plot.on('plotly_relayout', plot.rcMegaZoomFn);
  }
  // A click on a heatmap cell becomes input <ns>mb_click only after the double-click window has passed:
  // plotly emits plotly_click for both clicks of a double-click (zoom reset), which opened two stacked
  // "Open library" dialogs (UI test 2026-12-02). A second click / double-click cancels the pending one.
  const CLICK_DELAY_MS = 300;
  function bindClick(plot, tries) {
    if (!plot || typeof plot.on !== 'function' || !plot.data) {
      if (tries > 0) setTimeout(function () { bindClick(plot, tries - 1); }, 200);
      return;
    }
    if (plot.rcMegaClickFn) plot.removeListener('plotly_click', plot.rcMegaClickFn);
    if (plot.rcMegaDblFn) plot.removeListener('plotly_doubleclick', plot.rcMegaDblFn);
    const prefix = plot.id.replace(/myPlotlyPlot$/, '');
    const cancel = function () { clearTimeout(plot.rcMegaClickTimer); plot.rcMegaClickTimer = null; };
    plot.rcMegaClickFn = function (data) {
      const second = data && data.event && data.event.detail > 1;
      const recentDouble = plot.rcMegaDblAt && Date.now() - plot.rcMegaDblAt < 2 * CLICK_DELAY_MS;
      cancel();
      if (second || recentDouble) return;
      const point = data && data.points && data.points[0];
      if (!point) return;
      const value = {x: point.x, y: point.y, nonce: Date.now()};
      plot.rcMegaClickTimer = setTimeout(function () {
        plot.rcMegaClickTimer = null;
        if (window.Shiny) window.Shiny.setInputValue(prefix + 'mb_click', value, {priority: 'event'});
      }, CLICK_DELAY_MS);
    };
    plot.rcMegaDblFn = function () { plot.rcMegaDblAt = Date.now(); cancel(); };
    plot.on('plotly_click', plot.rcMegaClickFn);
    plot.on('plotly_doubleclick', plot.rcMegaDblFn);
  }
  if (window.Shiny && window.Shiny.addCustomMessageHandler) {
    window.Shiny.addCustomMessageHandler('rc-mega-rows', function (msg) {
      const plot = document.getElementById(msg.id);
      if (!plot || !plot.data) return;
      const update = {z: [window.rcMegaDecode(msg.z, msg.rows, msg.cols)], y: [msg.y]};
      if (msg.customdata) update.customdata = [window.rcMegaDecode(msg.customdata, msg.rows, msg.cols)];
      if (msg.text) update.text = [msg.text];
      if (msg.overview) {   // rows of the whole view (blob fallback): they are the overview, not a zoom
        window.Plotly.restyle(plot, update, [0]).then(function () { bindZoom(plot, 0); });
        return;
      }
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
    if (target && /myPlotlyPlot$/.test(target.id || '')) setTimeout(function () { bindZoom(target, 10); bindClick(target, 10); }, 0);
    else if (target && target.classList && target.classList.contains('plotly')) setTimeout(function () { loadTraceBlobs(target, 10); }, 0);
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
