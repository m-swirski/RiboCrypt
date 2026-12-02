// early_tab.js: pane selectors of navbar links; a menu toggle ("#") is never passed to querySelector.
const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_EARLY_TAB_JS);

test('paneSelector: element ids only', () => {
  assert.strictEqual(api.paneSelector('#tab-1716-1'), '#tab-1716-1');
  for (const h of ['#', '', null, undefined, '#tab 1', '?level=data#Studies', 'https://x.org/#a', '#1abc']) assert.strictEqual(api.paneSelector(h), null, String(h));
});
