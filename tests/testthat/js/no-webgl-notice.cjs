// no_webgl_notice.js: plotly's per-graph "WebGL is not supported" overlays collapse to one notice.
const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_NO_WEBGL_JS);

function fakeDoc() {
  const byId = {};
  const el = (tag) => ({ tagName: tag, nodeType: 1, children: [], style: {}, attrs: {}, listeners: {},
    classList: { _c: [], contains(c) { return this._c.includes(c); } },
    set className(v) { this.classList._c = v.split(/\s+/); }, get className() { return this.classList._c.join(' '); },
    set id(v) { this._id = v; byId[v] = this; }, get id() { return this._id; },
    setAttribute(k, v) { this.attrs[k] = v; }, appendChild(c) { this.children.push(c); return c; },
    addEventListener(t, f) { this.listeners[t] = f; }, querySelector() { return null; } });
  const body = el('body');
  return { body, head: el('head'), documentElement: el('html'), createElement: el, getElementById: (i) => byId[i] || null };
}

test('one notice however many overlays plotly adds', () => {
  const doc = fakeDoc();
  const overlay = () => { const d = doc.createElement('div'); d.className = 'no-webgl'; return d; };
  assert.strictEqual(api.onMutations(doc, [{ addedNodes: [overlay(), overlay()] }]), true);
  api.onMutations(doc, [{ addedNodes: [overlay()] }]);
  api.onMutations(doc, [{ addedNodes: [overlay()] }]);
  const notices = doc.body.children.filter((c) => c.id === api.NOTICE_ID);
  assert.strictEqual(notices.length, 1);
  assert.match(notices[0].children[0].textContent, /cannot use WebGL/);
});

test('a dismissed notice is not shown again', () => {
  const doc = fakeDoc();
  assert.strictEqual(api.showNotice(doc), true);
  const n = doc.getElementById(api.NOTICE_ID);
  n.children[1].listeners.click();
  assert.strictEqual(n.style.display, 'none');
  assert.strictEqual(api.showNotice(doc), false);
});

test('unrelated nodes do not show the notice; overlays are hidden by CSS', () => {
  const doc = fakeDoc();
  const d = doc.createElement('div'); d.className = 'js-plotly-plot';
  assert.strictEqual(api.onMutations(doc, [{ addedNodes: [d, { nodeType: 3 }] }]), false);
  assert.strictEqual(doc.getElementById(api.NOTICE_ID), null);
  assert.match(api.CSS, /\.no-webgl\{display:none !important;\}/);
});
