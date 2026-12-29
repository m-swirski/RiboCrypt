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

test('bodyFollows: only a header that scrolled by itself moves the body', () => {
  assert.strictEqual(api.bodyFollows(1265, 1971, 1700, 1700), true);   // Tab to a header cell outside the view
  assert.strictEqual(api.bodyFollows(1700, 1971, 1700, 1700), false);  // already together
  assert.strictEqual(api.bodyFollows(900, 1971, 1100, 900), false);    // wheel: the header trails a moving body
  assert.strictEqual(api.bodyFollows(1971, 1971, 1972, 1972), false);  // 1 px rounding at the right end
  assert.strictEqual(api.bodyFollows(1971, 1971, 1986, 1986), false);  // header narrower than the body by a scrollbar
});
