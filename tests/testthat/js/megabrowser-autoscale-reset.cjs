// addMegabrowserDoubleClickReset() render hook: modebar Autoscale on one linked track resets all of them.
// RC_MB_RESET_HOOK: file with the hook code (function(el, x, data)); RC_MB_RESET_DATA: its data as JSON.
const test = require('node:test');
const assert = require('node:assert');
const fs = require('fs');
const hook = eval('(' + fs.readFileSync(process.env.RC_MB_RESET_HOOK, 'utf8') + ')');
const data = JSON.parse(fs.readFileSync(process.env.RC_MB_RESET_DATA, 'utf8'));

function fakePlot(id) {
  const handlers = {};
  return { id, handlers, layout: {}, _fullLayout: {},
    on(ev, fn) { (handlers[ev] = handlers[ev] || []).push(fn); },
    removeListener(ev, fn) { handlers[ev] = (handlers[ev] || []).filter(f => f !== fn); },
    purge() { for (const k of Object.keys(handlers)) delete handlers[k]; },
    emit(ev, payload) { (handlers[ev] || []).forEach(fn => fn(payload)); },
    addEventListener() {}, querySelectorAll() { return []; } };
}
const tick = () => new Promise(r => setTimeout(r, 5));

function setup() {
  const calls = [];
  const plots = { main: fakePlot('main') };
  for (const id of data.peer_ids) plots[id] = fakePlot(id);
  global.document = { getElementById: id => plots[id] || null };
  global.Plotly = { relayout(target, layout) { calls.push([target.id, layout]); } };
  return { calls, plots };
}

test('autoscale on a track resets it and its peers', async () => {
  const { calls, plots } = setup();
  hook(plots.main, { layout: { yaxis: { range: [0, 1.5], autorange: false } } }, data);
  plots.main.emit('plotly_relayout', { 'xaxis.autorange': true, 'yaxis.autorange': true });
  await tick();
  assert.deepStrictEqual(calls.map(c => c[0]), ['main', ...data.peer_ids]);
  assert.deepStrictEqual(calls[0][1]['xaxis.range'], data.reset_layout['xaxis.range']);
  assert.strictEqual(calls[0][1]['xaxis.autorange'], false);
  // the clicked plot gets back the y range it was rendered with (reset layout has none)
  assert.deepStrictEqual(calls[0][1]['yaxis.range'], [0, 1.5]);
  assert.strictEqual(calls[0][1]['yaxis.autorange'], false);
  for (const c of calls.slice(1)) assert.deepStrictEqual(c[1], data.peer_reset_layout);
});

test('zoom events and repeated renders do not add resets', async () => {
  const { calls, plots } = setup();
  hook(plots.main, { layout: {} }, data);
  hook(plots.main, { layout: {} }, data);   // re-render without purge: one handler only
  plots.main.emit('plotly_relayout', { 'xaxis.range[0]': 3, 'xaxis.range[1]': 9 });
  await tick();
  assert.strictEqual(calls.length, 0);
  plots.main.emit('plotly_relayout', { 'xaxis.autorange': true });
  await tick();
  assert.strictEqual(calls.filter(c => c[0] === 'main').length, 1);
  assert.strictEqual(calls[0][1]['yaxis.range'], undefined);   // no rendered y range: left to plotly
});

test('a re-render that purges the listeners binds the reset again', async () => {
  const { calls, plots } = setup();
  hook(plots.main, { layout: {} }, data);
  plots.main.purge();                        // plotly R binding: Plotly.purge() before Plotly.newPlot()
  hook(plots.main, { layout: {} }, data);
  plots.main.emit('plotly_relayout', { 'xaxis.autorange': true });
  await tick();
  assert.strictEqual(calls.filter(c => c[0] === 'main').length, 1);
});

test('a peer with its own reset layout (the heatmap) uses it', async () => {
  const { calls, plots } = setup();
  const heat = plots[data.peer_ids[0]];
  hook(heat, { layout: {} }, Object.assign({}, data, { reset_layout: { 'xaxis.range': [1, 100], 'xaxis.autorange': false,
    'yaxis.range': [0.5, 10.5], 'yaxis.autorange': false }, peer_ids: [] }));
  hook(plots.main, { layout: { yaxis: { range: [0, 2], autorange: false } } }, data);
  plots.main.emit('plotly_relayout', { 'xaxis.autorange': true });
  await tick();
  const toHeat = calls.find(c => c[0] === heat.id);
  assert.deepStrictEqual(toHeat[1]['yaxis.range'], [0.5, 10.5]);
  const toOther = calls.find(c => c[0] === data.peer_ids[1]);
  assert.deepStrictEqual(toOther[1], data.peer_reset_layout);
});
