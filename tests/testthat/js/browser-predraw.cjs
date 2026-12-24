// Tracks predraw (browser_plotly_react.js predraw() + rc_predraw render hooks): the figure drawn once in its
// prepared state ends equal to the old draw + restyle (dynamic display) + relayout (local y zoom), with no
// Plotly call after the draw; a drawn plot that differs from the prepared one (gl line width) is restyled.
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const js = name => fs.readFileSync(process.env.RIBOCRYPT_JS_DIR ? path.join(process.env.RIBOCRYPT_JS_DIR, name) :
  path.resolve(__dirname, '../../../inst/js', name), 'utf8');
const dynamicSrc = js('browser_dynamic_client.js'), localYSrc = js('browser_local_y_zoom.js');
global.document = {getElementById: () => null};
global.$ = () => ({on() {}, off() {}});
global.window = global;
const api = require(process.env.RIBOCRYPT_JS_DIR ? path.join(process.env.RIBOCRYPT_JS_DIR, 'browser_plotly_react.js') :
  path.resolve(__dirname, '../../../inst/js/browser_plotly_react.js'));
const copy = o => JSON.parse(JSON.stringify(o));

// Plotly.restyle / relayout semantics on gd.data / gd.layout (null removes the attribute)
function setPath(target, attr, value) {
  const p = attr.split('.');
  for (let i = 0; i < p.length - 1; i++) { if (typeof target[p[i]] !== 'object' || target[p[i]] === null) target[p[i]] = {}; target = target[p[i]]; }
  if (value === null || value === undefined) delete target[p[p.length - 1]]; else target[p[p.length - 1]] = value;
}
function makeElem(fig, lengthPx) {
  const calls = [], handlers = {}, frames = [];
  const elem = {id: 'browser-c', data: fig.data, layout: fig.layout,
    on: (n, f) => (handlers[n] ||= []).push(f), removeListener() {}};
  const syncFull = () => { elem._fullLayout = copy(elem.layout); elem._fullLayout.xaxis._length = lengthPx; };
  syncFull();
  global.requestAnimationFrame = f => { frames.push(f); return frames.length; };
  global.cancelAnimationFrame = () => {};
  global.Plotly = {
    restyle: (gd, upd, idx) => { calls.push('restyle'); for (const [k, v] of Object.entries(upd)) idx.forEach((i, j) => setPath(gd.data[i], k, v[j]));
      (handlers.plotly_restyle || []).forEach(f => f()); return Promise.resolve(); },
    relayout: (gd, upd) => { calls.push('relayout'); for (const [k, v] of Object.entries(upd)) { const [a, f] = k.split('.'); setPath(gd.layout[a], f, v); } syncFull();
      (handlers.plotly_relayout || []).forEach(f => f(upd)); return Promise.resolve(); }};
  const flush = async () => { for (let n = 0; n < 20 && frames.length; n++) { const f = frames.splice(0); for (const g of f) await g(); await new Promise(r => setImmediate(r)); } };
  return {elem, calls, flush};
}

function figure(n, xRange) {
  const frames = ['0', '1', '2'], colors = ['#F8766D', '#00BA38', '#619CFF'];
  const data = [], tracks = [{}];
  frames.forEach((f, k) => data.push({type: 'scattergl', mode: 'lines', meta: {rc_columns_switch: 'gl_subset', rc_columns_group: 'track_1', rc_columns_frame: f},
    visible: 'legendonly', hoverinfo: 'text', line: {color: colors[k], width: 6, simplify: false}, x: [null], y: [null], text: null, yaxis: 'y'}));
  frames.forEach((f, k) => {
    const x = [], y = [], s = [];
    for (let p = 1 + k; p <= n; p += 3) { x.push(p); y.push((p * 7919) % 23); s.push(((p * 7919) % 23) / 3.3); }
    data.push({type: 'scatter', mode: 'lines', meta: {rc_columns_switch: 'line', rc_columns_group: 'track_1', rc_columns_frame: f},
      visible: true, line: {color: colors[k], width: 0.8, simplify: false}, x, y, yaxis: 'y'});
    tracks[0][f] = {y: JSON.stringify(s), color: colors[k], fill: 'rgba(1,2,3,0.5)'};
  });
  data.push({type: 'scatter', mode: 'lines', x: [1, n], y: [0, 0], hoverinfo: ['skip', 'skip'], yaxis: 'y'});
  const layout = {xaxis: {autorange: false, range: xRange || [1, n]}, yaxis: {autorange: false, range: [0, 30], tickmode: 'array', tickvals: [0, 22], ticktext: ['0', '22']}};
  const hooks = () => [{code: dynamicSrc, data: {tracks: copy(tracks), input_id: 'm', status_id: 's', simplify: true, rc_predraw: true}},
    {code: localYSrc, data: {axes: ['yaxis'], input_id: 'ly', manual: false, full_range: [1, n], rc_predraw: 'react'}}];
  return {data, layout, hooks};
}
const runHooks = (elem, x, hooks) => hooks.forEach(h => (0, eval)(h.code)(elem, x, h.data));

async function compare(n, xRange, lengthPx, predrawLength, react = true) {
  const f = figure(n, xRange);
  // old: draw raw, then hooks restyle + relayout
  const oldX = {data: copy(f.data), layout: copy(f.layout)};
  const A = makeElem(oldX, lengthPx); runHooks(A.elem, oldX, f.hooks()); await A.flush();
  // new: predraw, draw, hooks
  const newX = {data: copy(f.data), layout: copy(f.layout)}, hooks = f.hooks();
  api.predraw({clientWidth: predrawLength + 160}, {x: newX, jsHooks: {render: hooks}}, react);
  const B = makeElem(newX, lengthPx); runHooks(B.elem, newX, hooks); await B.flush();
  return {A, B};
}

test('area view: one draw, same data and layout as draw + restyle + relayout', async () => {
  const {A, B} = await compare(1419, null, 1400, 1400);
  assert.deepEqual(A.calls, ['restyle', 'relayout']);
  assert.deepEqual(B.calls, []);
  assert.deepEqual(B.elem.data, A.elem.data);
  assert.deepEqual(B.elem.layout, A.elem.layout);
  assert.equal(A.elem.data[3].fill, 'tozeroy');
});

test('lines view of a long transcript', async () => {
  const {A, B} = await compare(30000, null, 1400, 1400);
  assert.deepEqual(B.calls, []);
  assert.deepEqual(B.elem.data, A.elem.data);
  assert.deepEqual(B.elem.layout, A.elem.layout);
});

test('columns view; a drawn width other than the prepared one is restyled to the same state', async () => {
  const same = await compare(1419, [100, 400], 1400, 1400);
  assert.deepEqual(same.B.calls, []);
  assert.deepEqual(same.B.elem.data, same.A.elem.data);
  assert.deepEqual(same.B.elem.layout, same.A.elem.layout);
  const other = await compare(1419, [100, 400], 1400, 600);
  assert.deepEqual(other.B.calls, ['restyle']);
  assert.deepEqual(other.B.elem.data, other.A.elem.data);
  assert.deepEqual(other.B.elem.layout, other.A.elem.layout);
});

test('no predraw without the marker, for autorange axes or stacked traces', async () => {
  const f = figure(1419);
  const x = {data: copy(f.data), layout: copy(f.layout)}, hooks = f.hooks();
  hooks.forEach(h => { delete h.data.rc_predraw; });
  api.predraw({clientWidth: 1560}, {x, jsHooks: {render: hooks}}, true);
  assert.deepEqual(x, {data: f.data, layout: f.layout});
  const y = {data: copy(f.data), layout: copy(f.layout)};
  y.layout.yaxis.autorange = true;
  const h2 = f.hooks();
  api.predraw({clientWidth: 1560}, {x: y, jsHooks: {render: h2}}, true);
  assert.equal(y.data[3].fill, 'tozeroy');                    // dynamic state prepared
  assert.deepEqual(y.layout.yaxis.range, [0, 30]);             // y left to the draw-time hook
  assert.equal(h2[1].data.__originals, undefined);
});

test('newPlot draws: dynamic state predrawn, local y relayouts after the draw (same final state)', async () => {
  const {A, B} = await compare(1419, null, 1400, 1400, false);
  assert.deepEqual(B.calls, ['relayout']);
  assert.deepEqual(B.elem.data, A.elem.data);
  assert.deepEqual(B.elem.layout, A.elem.layout);
});

test('a failing dynamic predraw leaves x.data untouched', () => {
  const f = figure(1419);
  const x = {data: copy(f.data), layout: copy(f.layout)}, hooks = f.hooks();
  // trace 5 (frame 2 line) throws when read: the old in-place restyle had already changed traces 3 and 4
  Object.defineProperty(x.data[5], 'line', {get() { throw new Error('boom'); }, enumerable: true});
  const err = console.error; console.error = () => {};
  try { api.predraw({clientWidth: 1560}, {x, jsHooks: {render: hooks.slice(0, 1)}}, true); } finally { console.error = err; }
  assert.deepEqual(x.data[3], f.data[3]);
  assert.deepEqual(x.data[4], f.data[4]);
  assert.deepEqual(x.data[0], f.data[0]);
  assert.equal(x.__rcDynamicClient, undefined);
});
