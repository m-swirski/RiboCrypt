// selectize_server_value.js: a server-side selectize update shows its value before the choices arrive.
const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_SERVER_VALUE_JS);

function fakeSelectize({ mode = 'single', maxItems = 1, focused = false } = {}) {
  const inst = {
    settings: { mode, maxItems, valueField: 'value', labelField: 'label' },
    options: {}, items: [], isFocused: focused, handlers: {}, changes: 0,
    on(ev, fn) { (this.handlers[ev] = this.handlers[ev] || []).push(fn); },
    trigger(ev, d) { (this.handlers[ev] || []).forEach((f) => f(d)); },
    addOption(o) { if (!this.options[o.value]) this.options[o.value] = o; },  // selectize ignores existing values
    updateOption(v, o) { this.options[v] = o; },
    setValue(v) { if (this.options[v]) { this.items = [v]; this.changes++; } },
    clear() { this.items = []; this.changes++; },
    removeOption(v) { delete this.options[v]; },
  };
  return inst;
}

test('selects the value as a provisional option, relabelled when the choices load', () => {
  const s = fakeSelectize();
  assert.strictEqual(api.provisional(s, 'ATF4-ATF4'), true);
  assert.deepStrictEqual(s.items, ['ATF4-ATF4']);
  assert.strictEqual(s.options['ATF4-ATF4'].label, 'ATF4-ATF4');
  s.addOption({ value: 'ATF4-ATF4', label: 'ATF4 (real)' });  // the server's choices arrive
  s.trigger('load', [{ value: 'ATF4-ATF4', label: 'ATF4 (real)' }, { value: 'B', label: 'B' }]);
  assert.strictEqual(s.options['ATF4-ATF4'].label, 'ATF4 (real)');
  assert.strictEqual(s.options['ATF4-ATF4']._rcProvisional, undefined);
});

test('leaves focused boxes, multi-selects, filled boxes and empty values alone', () => {
  assert.strictEqual(api.provisional(fakeSelectize({ focused: true }), 'A'), false);
  assert.strictEqual(api.provisional(fakeSelectize({ mode: 'multi', maxItems: null }), 'A'), false);
  const s = fakeSelectize(); s.options.X = { value: 'X', label: 'X' }; s.items = ['X'];
  assert.strictEqual(api.provisional(s, 'A'), false);
  assert.strictEqual(api.provisional(fakeSelectize(), ''), false);
  assert.strictEqual(api.provisional(fakeSelectize(), null), false);
  assert.strictEqual(api.provisional(fakeSelectize(), ['A', 'B']), false);
  assert.strictEqual(api.provisional(undefined, 'A'), false);
});

test('an option the box already has is selected without a provisional copy', () => {
  const s = fakeSelectize(); s.options.A = { value: 'A', label: 'Alpha' };
  assert.strictEqual(api.provisional(s, 'A'), true);
  assert.strictEqual(s.options.A.label, 'Alpha');
});

test('a value that is not among the server choices is dropped on the first load', () => {
  const s = fakeSelectize();
  api.provisional(s, 'NOT-A-CHOICE');
  s.trigger('load', [{ value: 'A', label: 'A' }]);
  assert.deepStrictEqual(s.items, []);
  assert.strictEqual(s.options['NOT-A-CHOICE'], undefined);
});

test('later searches (filtered loads) do not drop the selected value', () => {
  const s = fakeSelectize();
  api.provisional(s, 'ATF4-ATF4');
  s.trigger('load', [{ value: 'ATF4-ATF4', label: 'ATF4-ATF4' }]);
  s.trigger('load', [{ value: 'XBP1', label: 'XBP1' }]);  // a typed query
  assert.deepStrictEqual(s.items, ['ATF4-ATF4']);
});

test('only gene boxes get the provisional value (other server-side selects keep Shiny order)', () => {
  assert.strictEqual(api.eligible({ id: 'browser-gene' }), true);
  assert.strictEqual(api.eligible({ id: 'gene' }), true);
  assert.strictEqual(api.eligible({ id: 'browser_allsamp-gene' }), true);
  assert.strictEqual(api.eligible({ id: 'observatory-selector-dff' }), false);
  assert.strictEqual(api.eligible({ id: 'browser-dff' }), false);
  assert.strictEqual(api.eligible({ id: 'other_gene_x' }), false);
  assert.strictEqual(api.eligible(null), false);
});
