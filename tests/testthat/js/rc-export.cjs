const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_EXPORT_JS);

function el(id, cls, children) {
  return { id, classList: { contains: (c) => (cls || []).includes(c) }, offsetWidth: 800, offsetHeight: 400,
           children: children || [],
           querySelector(sel) { return this.querySelectorAll(sel)[0] || null; },
           querySelectorAll(sel) { const c = sel.replace('.', ''); const out = [];
             (function walk(n) { n.children.forEach((k) => { if (k.classList.contains(c)) out.push(k); walk(k); }); })(this); return out; } };
}
function doc(byId, pane) {
  return { getElementById: (id) => byId[id] || null, querySelector: (sel) => (sel === '.tab-pane.active' ? pane : byId[sel.replace('#', '')] || null) };
}

test('findPlot: by id, inside the output div, then first plot of the active tab', () => {
  const plot = el('p', ['js-plotly-plot']);
  const wrap = el('w', [], [el('inner', ['js-plotly-plot'])]);
  const pane = el('pane', [], [el('other', ['js-plotly-plot'])]);
  assert.strictEqual(api.findPlot(doc({ p: plot }, pane), 'p').id, 'p');
  assert.strictEqual(api.findPlot(doc({ w: wrap }, pane), 'w').id, 'inner');
  assert.strictEqual(api.findPlot(doc({}, pane), 'missing').id, 'other');
  assert.strictEqual(api.findPlot(doc({}, pane), null).id, 'other');
  assert.strictEqual(api.findPlot(doc({}, el('pane', [])), null), null);
});

test('safeName and imageOptions', () => {
  assert.strictEqual(api.safeName('RiboCrypt census: Homo sapiens / tissue'), 'RiboCrypt_census_Homo_sapiens_tissue');
  assert.strictEqual(api.safeName(''), 'ribocrypt');
  const gd = { offsetWidth: 640, offsetHeight: 320 };
  assert.deepStrictEqual(api.imageOptions(gd, { format: 'png', filename: 'a b' }), { format: 'png', filename: 'a_b', width: 640, height: 320, scale: 2 });
  assert.strictEqual(api.imageOptions(gd, { format: 'svg', filename: 'x' }).scale, 1);
  assert.strictEqual(api.imageOptions(gd, { format: 'gif', filename: 'x' }).format, 'png');
});
