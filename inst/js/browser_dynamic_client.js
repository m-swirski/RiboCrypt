(elem, x, config) => {
  // Called with elem = null by browser_plotly_react.js before the first draw ("predraw", marker rc_predraw): the traces of x.data are
  // put in the state the first update() below would restyle them to, so the plot is drawn once (no raw -> smoothed
  // restyle after the draw). The draw-time call then reuses the prepared entries and skips that restyle when the
  // drawn x range and gl line width equal the prepared ones (otherwise it restyles as before).
  const prepare = !elem;
  if (prepare && !(x && Array.isArray(x.data) && x.layout)) return false;
  const prepared = !prepare && config.__prepared;
  if (!prepare) {
    delete config.__prepared;
    if (elem._rcDynamicCleanup) elem._rcDynamicCleanup();
    elem.__rcDynamicActive = true;
  }
  const traces = prepare ? x.data : (elem.data || []);
  const findEntries = () => {
    const groups = {};
    for (let i = 0; i < traces.length; i++) {
      const meta = traces[i].meta || {};
      if (!meta.rc_columns_switch) continue;
      const key = meta.rc_columns_group + ':' + meta.rc_columns_frame;
      const g = groups[key] ||= {track: Number(String(meta.rc_columns_group).replace('track_', '')) - 1,
        frame: String(meta.rc_columns_frame)};
      g[meta.rc_columns_switch === 'gl_subset' ? 'gl' : 'line'] = i;
    }
    return Object.values(groups).filter(g => g.gl !== undefined && g.line !== undefined)
      .map(g => ({...g, x: traces[g.line].x, raw: traces[g.line].y,
        smooth: config.tracks[g.track]?.[g.frame]}))
      // y arrives as a JSON string (7 significant digits, much smaller than the double array)
      .map(g => { if (g.smooth && typeof g.smooth.y === 'string') g.smooth.y = JSON.parse(g.smooth.y); return g; });
  };
  const entries = prepared && prepared.entries.every(g => traces[g.line] && traces[g.gl]) ? prepared.entries : findEntries();
  if (!entries.length || entries.some(g => !g.smooth)) {
    if (prepare) return false;
    console.error('Dynamic browser profiles could not be matched to tracks');
    return;
  }
  const lowerBound = (x, value) => { let lo=0, hi=x.length; while(lo<hi) { const mid=(lo+hi)>>1; if(x[mid]<value) lo=mid+1; else hi=mid; } return lo; };
  const hidden = new Set();
  // The restyle of one view: indices and attribute arrays (one value per index)
  const viewUpdate = (range, lengthPx) => {
    if (!range || range.length !== 2) return null;
    const lo = Math.min(...range), hi = Math.max(...range), span = hi-lo+1;
    if (!Number.isFinite(span) || span <= 0) return null;
    const mode = span > 10000 ? 'lines' : span > 500 ? 'area' : 'columns';
    const key = `${mode}:${lo}:${hi}`;
    const width = Math.max(1, Math.min(12, Math.round((lengthPx || 800) / span * 8) / 10));
    const make = () => {
      const indices = entries.map(g => g.line).concat(entries.map(g => g.gl));
      const lineData = entries.map(g => {
        if (mode === 'columns') return {x:[null], y:[null]};
        // Keep neighbours for interpolation at viewport boundaries.
        const start = Math.max(0, lowerBound(g.x, lo) - 1);
        const end = Math.min(g.x.length, lowerBound(g.x, hi) + 1);
        return {x:g.x.slice(start, end), y:g.smooth.y.slice(start, end)};
      });
      const glData = entries.map(g => {
        if (mode !== 'columns') return {x:[null], y:[null], text:[null]};
        const x=[], y=[], text=[];
        for(let i=lowerBound(g.x, lo); i<g.x.length && g.x[i]<=hi; i++) {
          const px=g.x[i], value=g.raw[i];
          if (!Number.isFinite(px) || !Number.isFinite(value)) continue;
          const label=`position: ${px}<br>count: ${value}<br>frame: ${g.frame}`;
          x.push(px,px,null); y.push(0,value,null); text.push(label,label,null);
        }
        return x.length ? {x,y,text} : {x:[null],y:[null],text:[null]};
      });
      return {indices, update: {
        x:lineData.map(v=>v.x).concat(glData.map(v=>v.x)),
        y:lineData.map(v=>v.y).concat(glData.map(v=>v.y)),
        text:entries.map(()=>null).concat(glData.map(v=>v.text)),
        fill:entries.map(()=>mode === 'area' ? 'tozeroy' : 'none').concat(entries.map(()=>'none')),
        fillcolor:entries.map(g=>g.smooth.fill).concat(entries.map(()=>'rgba(0,0,0,0)')),
        'line.color':entries.map(g=>mode === 'area' ? 'black' : g.smooth.color).concat(entries.map(g=>g.smooth.color)),
        'line.width':entries.map(()=>mode === 'area' ? 0.4 : 0.8).concat(entries.map(()=>width)),
        'line.simplify':lineData.map(v=>config.simplify !== false && mode !== 'columns' && v.x.length > 5000).concat(entries.map(()=>false)),
        visible:entries.map(g=>mode !== 'columns' && !hidden.has(g.frame)).concat(
          entries.map(g=>hidden.has(g.frame) ? 'legendonly' : true))
      }};
    };
    return {mode, key, width, make};
  };
  if (prepare) {
    const xa = x.layout.xaxis || {};
    if (xa.autorange !== false || !Array.isArray(xa.range)) return false;
    const view = viewUpdate(xa.range, config.__length_px);
    if (!view) return false;
    const {indices, update} = view.make();
    // what Plotly.restyle(gd, update, indices) does to gd.data (null removes the attribute): new traces are built first
    // (shallow copies, nested objects copied) and swapped in at the end, so an error leaves x.data untouched
    const next = indices.map(index => ({...x.data[index]}));
    for (const [attr, values] of Object.entries(update)) {
      const path = attr.split('.');
      next.forEach((trace, j) => {
        let target = trace;
        for (let p = 0; p < path.length - 1; p++) {
          const child = target[path[p]];
          target = target[path[p]] = child !== null && typeof child === 'object' ? {...child} : {};
        }
        const leaf = path[path.length - 1];
        if (values[j] === null || values[j] === undefined) delete target[leaf]; else target[leaf] = values[j];
      });
    }
    indices.forEach((index, j) => { x.data[index] = next[j]; });
    config.__prepared = {entries, key: view.key, width: view.width};
    x.__rcDynamicClient = true;
    return true;
  }
  let running = false, pending = false, disposed = false, lastKey = '', lastMode = '';
  const announce = mode => {
    if (mode === lastMode) return;
    lastMode = mode;
    const status = document.getElementById(config.status_id);
    if (status) status.textContent = `Current: ${mode}, k=${mode === 'columns' ? 1 : 9}`;
    if (window.Shiny) Shiny.setInputValue(config.input_id, mode, {priority:'event'});
  };
  if (prepared) {
    const view = viewUpdate(elem._fullLayout?.xaxis?.range, elem._fullLayout?.xaxis?._length);
    // drawn exactly as prepared: nothing to restyle for this view
    if (view && view.key === prepared.key && view.width === prepared.width) { lastKey = view.key; announce(view.mode); }
  }
  const update = async () => {
    if (disposed) return;
    if (running) { pending = true; return; }
    const view = viewUpdate(elem._fullLayout?.xaxis?.range, elem._fullLayout?.xaxis?._length);
    if (!view) return;
    if (view.key === lastKey) return;
    lastKey = view.key; running = true;
    try {
      const {indices, update} = view.make();
      // One Plotly update avoids drawing the full old and new plot separately.
      await Plotly.restyle(elem, update, indices);
      if (disposed) return;
      announce(view.mode);
    } finally {
      running = false;
      if (pending) { pending = false; requestAnimationFrame(update); }
    }
  };
  const onRelayout = event => {
    if (Object.keys(event).some(k => /^xaxis\d*\.(range|autorange)/.test(k))) requestAnimationFrame(update);
  };
  const onLegend = event => {
    const meta = elem.data?.[event.curveNumber]?.meta;
    if (!meta?.rc_columns_switch) return;
    const frame = String(meta.rc_columns_frame);
    if (hidden.has(frame)) hidden.delete(frame); else hidden.add(frame);
    lastKey = ''; requestAnimationFrame(update);
    return false;
  };
  elem.on('plotly_relayout', onRelayout);
  elem.on('plotly_legendclick', onLegend);
  elem._rcDynamicCleanup = () => { disposed = true; elem.removeListener('plotly_relayout', onRelayout); elem.removeListener('plotly_legendclick', onLegend); elem.__rcDynamicActive = false; };
  update();
};
