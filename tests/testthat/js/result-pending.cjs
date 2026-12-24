// result_pending.js: QA 2026-12-14 04 (Differential summary + exports invalidated together at contrast change) and
// daily D1 (Heatmap "Meta-loci of this set" disabled while the heatmap redraws).
const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_RESULT_PENDING_JS);

function el(tag, attrs = {}, kids = []) {
  const e = { tagName: tag, attrs: Object.assign({}, attrs), _c: new Set(), kids, disabled: tag === 'BUTTON' ? false : undefined,
    getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }, setAttribute(k, v) { this.attrs[k] = String(v); },
    removeAttribute(k) { delete this.attrs[k]; },
    querySelectorAll(sel) { assert.strictEqual(sel, '[data-rc-pending-action]'); return this.kids.filter(k => 'data-rc-pending-action' in k.attrs); } };
  if (tag !== 'BUTTON') delete e.disabled;
  e.classList = { add: c => e._c.add(c), remove: c => e._c.delete(c), contains: c => e._c.has(c) };
  return e;
}

test('a contrast change hides the summary and disables every export at once; the new summary restores both', () => {
  const dl = el('A', { 'data-rc-pending-action': '' }), all = el('A', { 'data-rc-pending-action': '' });
  const menu = el('DIV', { 'data-rc-pending-action': '' }), other = el('A');
  const root = el('DIV', { 'data-rc-pending-inputs': 'de-source de-study de-contrast', 'data-rc-pending-output': 'de-status' }, [dl, all, menu, other]);
  assert.deepStrictEqual(api.onInputChanged([root], 'de-view'), []);        // a plot option is not a new result
  assert.strictEqual(root.classList.contains(api.CLASS), false);
  assert.deepStrictEqual(api.onInputChanged([root], 'de-contrast'), [root]);
  assert.strictEqual(root.classList.contains(api.CLASS), true);
  for (const a of [dl, all, menu]) {
    assert.strictEqual(a.getAttribute('aria-disabled'), 'true');
    assert.strictEqual(a.getAttribute('tabindex'), '-1');
    assert.strictEqual(a.classList.contains('disabled'), true);
  }
  assert.strictEqual(other.getAttribute('aria-disabled'), null);
  assert.deepStrictEqual(api.onOutput([root], 'de-plot'), []);               // another output: still pending
  assert.strictEqual(root.classList.contains(api.CLASS), true);
  assert.deepStrictEqual(api.onOutput([root], 'de-status'), [root]);         // the new summary (value or error)
  assert.strictEqual(root.classList.contains(api.CLASS), false);
  for (const a of [dl, all, menu]) {
    assert.strictEqual(a.getAttribute('aria-disabled'), null);
    assert.strictEqual(a.getAttribute('tabindex'), null);
    assert.strictEqual(a.classList.contains('disabled'), false);
  }
});

test('the Heatmap handoff button is disabled while the heatmap recalculates and enabled when it is sent', () => {
  const btn = el('BUTTON', { 'data-rc-pending-action': '' });
  const tool = el('DIV', { 'data-rc-pending-recalc': 'mb-myPlotlyPlot' }, [btn]);
  assert.deepStrictEqual(api.onRecalculating([tool], 'mb-other'), []);
  assert.strictEqual(btn.disabled, false);
  assert.deepStrictEqual(api.onRecalculating([tool], 'mb-myPlotlyPlot'), [tool]);
  assert.strictEqual(btn.disabled, true);
  assert.deepStrictEqual(api.onOutput([tool], 'mb-display_counts'), []);    // the row count arrives first: still waiting
  assert.strictEqual(btn.disabled, true);
  api.onOutput([tool], 'mb-myPlotlyPlot');
  assert.strictEqual(btn.disabled, false);
  assert.strictEqual(tool.classList.contains(api.CLASS), false);
});

test('Shiny client data inputs are internal (skipped without a document query); module inputs are not', () => {
  assert.strictEqual(api.internalInput('.clientdata_output_mb-myPlotlyPlot_width'), true);
  assert.strictEqual(api.internalInput('.clientValue-default-plotlyCrosstalkOpts'), true);
  assert.strictEqual(api.internalInput('de-contrast'), false);
  assert.strictEqual(api.internalInput(undefined), false);
});
