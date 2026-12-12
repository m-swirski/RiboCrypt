// QA round 2, 03: the translon page export waits for a pending filter (args: action JS, tracker JS)
const test = require('node:test'); const assert = require('node:assert');
const fs = require('fs');
const action = fs.readFileSync(process.env.RC_ACTION_JS, 'utf8');
const tracker = fs.readFileSync(process.env.RC_TRACKER_JS, 'utf8');
function fakeTable() {
  const data = {}; const handlers = {}; const cHandlers = [];
  const node = { data };
  const $ = (x) => {
    if (x === node) return { data: (k, v) => v === undefined ? data[k] : (data[k] = v) };
    if (x === 'container') return { on: (ev, sel, fn) => cHandlers.push(fn) };
    return { addClass() { return this; }, removeClass() { return this; }, attr() { return this; }, removeAttr() { return this; } };
  };
  const table = {
    table: () => ({ node: () => node, container: () => 'container' }),
    on: (ev, fn) => { (handlers[ev.split('.')[0]] ||= []).push(fn); },
    off: (ev) => { handlers[ev.split('.')[0]] = (handlers[ev.split('.')[0]] || []).slice(0, 1); },
    fire: (ev) => (handlers[ev] || []).slice().forEach(f => f()),
  };
  return { $, table, typed: () => cHandlers.forEach(f => f()) };
}
test('export runs at once when settled, and only after the next draw while a filter is pending', () => {
  const f = fakeTable(); let runs = [];
  global.$ = f.$; global.$.fn = { dataTable: { ext: { buttons: { csvHtml5: { action: () => runs.push(f.table.table().node().data.rcPending) } } } } };
  new Function('table', tracker)(f.table);
  const act = eval('(' + action + ')');
  act.call({}, {}, f.table, {}, {});
  assert.deepStrictEqual(runs, [undefined]);           // nothing pending: immediate export
  f.typed();                                             // user typed a filter, request not answered yet
  act.call({}, {}, f.table, {}, {});
  assert.strictEqual(runs.length, 1);                    // not exported from the stale page
  f.table.fire('preXhr'); f.table.fire('draw');
  assert.deepStrictEqual(runs, [undefined, false]);      // exported after the filtered draw
});
