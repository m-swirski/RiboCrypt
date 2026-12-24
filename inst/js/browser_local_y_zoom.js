(elem, x, config) => {
  // elem = null: called by browser_plotly_react.js before the first draw ("predraw", marker rc_predraw) to put the y ranges this hook
  // would relayout to into x.layout, so the plot is drawn once. Only for axes with a fixed range and tick mode
  // (then _fullLayout equals x.layout and the originals are the server's axes) and no stacked traces.
  const prepare = !elem;
  if (prepare && !(x && Array.isArray(x.data) && x.layout)) return false;
  const prepared = !prepare && config.__originals;
  if (!prepare) { delete config.__originals; if (elem._localYCleanup) elem._localYCleanup(); }
  if (config.manual || !config.axes.length) return false;
  const checkbox = document.getElementById(config.input_id);
  const layoutOf = prepare ? x.layout : elem._fullLayout;
  if (prepare && !config.axes.every(name => { const a = layoutOf[name];
    return a && a.autorange === false && Array.isArray(a.range) && a.range.length === 2 && typeof a.tickmode === 'string'; })) return false;
  if (prepare && x.data.some(trace => trace.stackgroup)) return false;
  const originals = prepared || new Map(config.axes.map(name => {
    const axis = layoutOf[name];
    return [name, {range: axis.range.slice(), tickmode: axis.tickmode,
      tickvals: axis.tickvals || null, ticktext: axis.ticktext || null}];
  }));
  let scheduled = null;
  let disposed = false;
  const finite = value => typeof value === 'number' && Number.isFinite(value);

  // Include boundary intersections of lines and filled polygons, not just vertices.
  const traceMaximum = (trace, low, high) => {
    let maximum = 0;
    const x = trace.x || [], y = trace.y || [];
    const lines = trace.type !== 'bar' && (trace.fill && trace.fill !== 'none' ||
      (trace.mode || '').includes('lines'));
    for (let i = 0; i < x.length; i++) {
      if (!finite(x[i]) || !finite(y[i])) continue;
      if (x[i] >= low && x[i] <= high) maximum = Math.max(maximum, y[i]);
      if (!lines || !i || !finite(x[i - 1]) || !finite(y[i - 1]) || x[i] === x[i - 1]) continue;
      for (const edge of [low, high]) {
        if (edge < Math.min(x[i - 1], x[i]) || edge > Math.max(x[i - 1], x[i])) continue;
        maximum = Math.max(maximum, y[i - 1] +
          (y[i] - y[i - 1]) * (edge - x[i - 1]) / (x[i] - x[i - 1]));
      }
    }
    return maximum;
  };

  const changesFor = (fullLayout, data, dynamicActive) => {
    const range = fullLayout.xaxis.range;
    const low = Math.min(...range), high = Math.max(...range);
    const full = config.full_range;
    const fullView = low <= full[0] && high >= full[1];
    // Dynamic mode swaps raw and smoothed values without rebuilding the plot.
    // Recalculate the full-view range as well so it follows the active profile.
    const local = ((!checkbox || checkbox.checked) && !fullView) ||
      (dynamicActive && fullView);
    const changes = {};
    for (const [name, original] of originals) {
      const axis = fullLayout[name];
      const ref = name.replace('axis', '');
      let maximum = 0;
      if (local) for (const [index, trace] of data.entries()) {
        if ((trace.yaxis || 'y') !== ref || trace.visible === false || trace.visible === 'legendonly') continue;
        const hover = Array.isArray(trace.hoverinfo) ? trace.hoverinfo : [trace.hoverinfo];
        if (hover.length && hover.every(value => value === 'skip')) continue;
        // Overlays that must not drive the y scale (e.g. all-mapper area scaled to unique mappers).
        if (trace.meta && trace.meta.rc_y_ignore) continue;
        // Plotly's calculated stack coordinates include interpolation and cumulative height.
        const calculated = trace.stackgroup && elem.calcdata?.[index];
        const values = calculated ? {...trace, x: calculated.map(point => point.x),
          y: calculated.map(point => point.y)} : trace;
        maximum = Math.max(maximum, traceMaximum(values, low, high));
      }
      const desired = local ? {range: [0, maximum > 0 ? maximum * 1.05 : 1],
        tickmode: 'auto', tickvals: null, ticktext: null} : original;
      for (const [key, value] of Object.entries(desired)) {
        if (JSON.stringify(axis[key] ?? null) !== JSON.stringify(value)) changes[name + '.' + key] = value;
      }
      if (axis.autorange !== false) changes[name + '.autorange'] = false;
    }
    return changes;
  };
  if (prepare) {
    // the dynamic display hook runs before this one and sets elem.__rcDynamicActive (prepared: x.__rcDynamicClient)
    const changes = changesFor(x.layout, x.data, !!x.__rcDynamicClient);
    for (const [key, value] of Object.entries(changes)) {
      const [name, field] = key.split('.');
      if (value === null) delete x.layout[name][field]; else x.layout[name][field] = value;
    }
    config.__originals = originals;
    return true;
  }
  const update = () => {
    scheduled = null;
    if (disposed || !elem._fullLayout) return;
    const changes = changesFor(elem._fullLayout, elem.data, elem.__rcDynamicActive);
    if (Object.keys(changes).length) Plotly.relayout(elem, changes);
  };
  const schedule = () => {
    if (scheduled === null && !disposed) scheduled = requestAnimationFrame(update);
  };
  const onRelayout = event => {
    if (Object.keys(event).some(key => /^xaxis\d*\.(range|autorange)/.test(key))) schedule();
  };
  const namespace = '.localY_' + elem.id.replace(/[^a-zA-Z0-9]/g, '_');
  if (checkbox) $(checkbox).on('change' + namespace, schedule);
  elem.on('plotly_relayout', onRelayout);
  elem.on('plotly_restyle', schedule);
  elem.on('plotly_animated', schedule);
  elem._localYCleanup = () => {
    disposed = true;
    if (scheduled !== null) cancelAnimationFrame(scheduled);
    if (checkbox) $(checkbox).off('change' + namespace, schedule);
    elem.removeListener('plotly_relayout', onRelayout);
    elem.removeListener('plotly_restyle', schedule);
    elem.removeListener('plotly_animated', schedule);
  };
  schedule();
}
