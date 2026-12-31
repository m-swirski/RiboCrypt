// rc_table_scroll.js: opening a column filter keeps the horizontal scroll; header and body stay together.
const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_TABLE_SCROLL_JS);
const view = { width: 1363, height: 936 };

test('placement: under the filter box, inside the window, above when there is no room below', () => {
  assert.deepStrictEqual(api.placement({ left: 800, top: 300, bottom: 326 }, { width: 200, height: 70 }, view, 4), { left: 800, top: 326 });
  assert.deepStrictEqual(api.placement({ left: 1300, top: 300, bottom: 326 }, { width: 200, height: 70 }, view, 4), { left: 1159, top: 326 });
  assert.deepStrictEqual(api.placement({ left: -50, top: 300, bottom: 326 }, { width: 200, height: 70 }, view, 4), { left: 4, top: 326 });
  assert.deepStrictEqual(api.placement({ left: 800, top: 890, bottom: 916 }, { width: 200, height: 70 }, view, 4), { left: 800, top: 820 });
});

// a column as DT builds it: the box writes the slider and the search text through the box's own handlers
function fakeTable(cols) {
  const log = { draws: 0 }; const hooks = [];
  const draw = () => { if (hooks.every(h => h() !== false)) log.draws++; };
  const search = cols.map(c => c.search || ''); let global = '';
  const cells = cols.map((c, i) => ({ type: c.type, box: c.search || '', slider: c.search || 'full', i }));
  const input = cell => ({ length: 1, val(v) { if (v === undefined) return cell.box; cell.box = v; return this; },
    trigger(e) { if (cell.type === 'number') { if ((e === 'input' && cell.box === '') || e === 'change') { cell.slider = cell.box || 'full'; search[cell.i] = cell.box; draw(); } }
      else if (e === 'input') { search[cell.i] = cell.box; draw(); } return this; },
    parent() { return { removeClass() {} }; } });
  const $ = x => x === 'node' ? { on(e, f) { hooks.push(f); }, off(e, f) { hooks.splice(hooks.indexOf(f), 1); } } :
    { attr: () => x.type, children: () => ({ first: () => ({ children: () => input(x) }) }) };
  const table = { table: () => ({ node: () => 'node' }), search(v) { if (v === undefined) return global; global = v; },
    column: i => ({ search(v) { if (v === undefined) return search[i]; search[i] = v; } }), draw };
  return { $, table, log, search, cells, each: { each(f) { cells.forEach((c, i) => f.call(c, i)); } } };
}
test('applyFilters: box, slider and applied search change together, with one draw', () => {
  const t = fakeTable([{ type: 'character', search: 'PRJNA727298' }, { type: 'number', search: '2.96 ... 117.03' }, { type: 'number' }]);
  assert.strictEqual(api.applyFilters(t.$, t.table, t.each, [], ''), true);
  assert.deepStrictEqual(t.search, ['', '', '']);
  assert.deepStrictEqual(t.cells.map(c => c.box), ['', '', '']);
  assert.strictEqual(t.cells[1].slider, 'full');
  assert.strictEqual(t.log.draws, 1);
  assert.strictEqual(api.applyFilters(t.$, t.table, t.each, [], ''), false);
  assert.strictEqual(t.log.draws, 1);
  assert.strictEqual(api.applyFilters(t.$, t.table, t.each, ['kidney', '5 ... 9'], 'x'), true);
  assert.strictEqual(t.cells[1].slider, '5 ... 9');
  assert.deepStrictEqual(t.search, ['kidney', '5 ... 9', '']);
  assert.strictEqual(t.log.draws, 2);
});

test('bodyFollows: only a header that scrolled by itself moves the body', () => {
  assert.strictEqual(api.bodyFollows(1265, 1971, 1700, 1700), true);   // Tab to a header cell outside the view
  assert.strictEqual(api.bodyFollows(1700, 1971, 1700, 1700), false);  // already together
  assert.strictEqual(api.bodyFollows(900, 1971, 1100, 900), false);    // wheel: the header trails a moving body
  assert.strictEqual(api.bodyFollows(1971, 1971, 1972, 1972), false);  // 1 px rounding at the right end
  assert.strictEqual(api.bodyFollows(1971, 1971, 1986, 1986), false);  // header narrower than the body by a scrollbar
});
