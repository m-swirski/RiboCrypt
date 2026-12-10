// browser_plotly_react.js: structure signature decides Plotly.react (same structure) vs purge + newPlot
const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_TRACKS_REACT_JS);

const fig = (over = {}) => Object.assign({
  data: [{ type: 'scatter', xaxis: 'x', yaxis: 'y' }, { type: 'scatter', xaxis: 'x', yaxis: 'y' }, { type: 'scatter', xaxis: 'x', yaxis: 'y2' }],
  layout: { height: 600, xaxis: { domain: [0, 1] }, yaxis: { domain: [0.5, 1] }, yaxis2: { domain: [0, 0.4] } },
}, over);

test('new gene with the same tracks (more or fewer traces per axis) keeps the signature', () => {
  const a = fig(), b = fig();
  b.data = b.data.concat([{ type: 'scatter', xaxis: 'x', yaxis: 'y2' }]);
  b.layout = Object.assign({}, b.layout, { xaxis: { domain: [0, 1], range: [10, 500] }, shapes: [{ type: 'rect' }] });
  assert.strictEqual(api.signature(a), api.signature(b));
});

test('structure changes give a new signature (full newPlot)', () => {
  const base = api.signature(fig());
  const moreRows = fig(); moreRows.layout = Object.assign({}, moreRows.layout, { yaxis3: { domain: [0, 0.2] } });
  assert.notStrictEqual(api.signature(moreRows), base);                       // track added (junctions, RNA, ...)
  const domains = fig(); domains.layout = Object.assign({}, domains.layout, { yaxis2: { domain: [0, 0.3] } });
  assert.notStrictEqual(api.signature(domains), base);                        // rows resized
  const heat = fig(); heat.data = [{ type: 'heatmap', xaxis: 'x', yaxis: 'y' }].concat(heat.data.slice(2));
  assert.notStrictEqual(api.signature(heat), base);                           // heatmap <-> profile
  const gl = fig(); gl.data = gl.data.concat([{ type: 'scattergl', xaxis: 'x', yaxis: 'y' }]);
  assert.notStrictEqual(api.signature(gl), base);                             // frames / dynamic display traces
  const tall = fig(); tall.layout = Object.assign({}, tall.layout, { height: 700 });
  assert.notStrictEqual(api.signature(tall), base);                           // height
  const logy = fig(); logy.layout = Object.assign({}, logy.layout, { yaxis: { domain: [0.5, 1], type: 'log' } });
  assert.notStrictEqual(api.signature(logy), base);                           // axis type
  assert.strictEqual(api.signature(null), null);
});

test('reactPurge runs the RiboCrypt hook cleanups and drops the event listeners only', () => {
  const calls = [];
  const gd = { _localYCleanup: () => calls.push('y'), _rcDynamicCleanup: () => calls.push('d'), removeAllListeners: () => calls.push('rm'), children: [1] };
  api.reactPurge(gd);
  assert.deepStrictEqual(calls, ['y', 'd', 'rm']);
  assert.deepStrictEqual(gd.children, [1]);
});
