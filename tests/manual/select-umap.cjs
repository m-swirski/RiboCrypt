// Real-browser check of the Select page UMAP and the selection groups (app v2 phase 3).
//
//   RC_APP_URL=http://127.0.0.1:7791/ node tests/manual/select-umap.cjs [desktop|phone] [screenshot dir]
//
// Needs a running dev app with the human and mouse collections and Playwright
// (RC_PLAYWRIGHT, default /tmp/ribocrypt_browser_bench/node_modules/playwright).
// Steps: first paint -> recolour (categorical, numeric) -> lasso -> group -> second group from a legend click ->
// set operation -> shared subset reaches a level page (MegaBrowser reference groups) -> back: groups persist ->
// share link round trip -> clear -> collection switch. Exits 1 when a check fails.
const { chromium } = require(process.env.RC_PLAYWRIGHT || '/tmp/ribocrypt_browser_bench/node_modules/playwright');
const base = process.env.RC_APP_URL || 'http://127.0.0.1:7791/';
const mode = process.argv[2] || 'desktop';
const shots = process.argv[3] || null;
const PHONE_UA = 'Mozilla/5.0 (Linux; Android 14; Pixel 8) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Mobile Safari/537.36';
const results = [];
const check = (name, ok, detail) => { results.push({ name, ok: !!ok, detail }); console.log((ok ? 'ok   ' : 'FAIL ') + name + (detail !== undefined ? '  [' + detail + ']' : '')); };
const W = () => Object.values(window.RcUmap.instances)[0];

(async () => {
  const browser = await chromium.launch({ args: ['--no-sandbox'] });
  const ctx = await browser.newContext(mode === 'phone'
    ? { viewport: { width: 412, height: 915 }, deviceScaleFactor: 2.625, isMobile: true, hasTouch: true, userAgent: PHONE_UA }
    : { viewport: { width: 1600, height: 1000 } });
  const page = await ctx.newPage();
  const errors = []; page.on('pageerror', e => errors.push(String(e)));
  const shot = async (name) => { if (shots) { await page.locator('.rc-umap').scrollIntoViewIfNeeded().catch(() => {}); await page.waitForTimeout(300); await page.screenshot({ path: `${shots}/${mode}_${name}.png` }); } };
  const ready = (p = page) => p.waitForFunction(() => { const c = document.querySelector('.rc-umap'); return c && c.dataset.ready === '1' && c.querySelector('canvas').offsetWidth > 0; }, null, { timeout: 120000 });
  const tableTotal = () => page.evaluate(() => { const e = document.querySelector('[id$="libraries_data_table"] .dataTables_info'); const m = e && e.textContent.replace(/,/g, '').match(/out of (\d+)/); return m ? Number(m[1]) : null; });
  const waitTable = (n) => page.waitForFunction((n) => { const e = document.querySelector('[id$="libraries_data_table"] .dataTables_info'); const m = e && e.textContent.replace(/,/g, '').match(/out of (\d+)/); return m && Number(m[1]) === n; }, n, { timeout: 30000 }).then(() => true).catch(() => false);
  const groupNames = () => page.evaluate(() => Array.from(document.querySelectorAll('.rc-selgroups-row .rc-selgroups-rename')).map(e => e.value));
  const drag = async (pts) => {
    const box = await page.locator('.rc-umap-overlay').boundingBox();
    const xy = pts.map(([fx, fy]) => [box.x + box.width * fx, box.y + box.height * fy]);
    await page.mouse.move(xy[0][0], xy[0][1]); await page.mouse.down();
    for (const q of xy.slice(1)) await page.mouse.move(q[0], q[1], { steps: 6 });
    await page.mouse.up();
  };

  // 1. first paint
  const t0 = Date.now();
  await page.goto(base + '?level=select&collection=all_samples-Homo_sapiens', { timeout: 120000 });
  await ready();
  const firstPaint = Date.now() - t0;
  const m = await page.evaluate(() => { const w = Object.values(window.RcUmap.instances)[0]; return { n: w.data.n, fetch: w.metrics.fetch_ms, decode: w.metrics.decode_ms, draw: w.metrics.draw_ms, bytes: w.metrics.bytes, colour: w.colorBy, mode: w.mode }; });
  check('first paint: canvas drawn', m.n > 1000, `${firstPaint} ms after navigation; ${m.n} libraries; fetch ${m.fetch} ms, decode ${m.decode} ms, draw ${m.draw} ms, ${Math.round(m.bytes / 1024)} KB`);
  check('default colouring is tissue', m.colour === 'tissue', m.colour);
  check('no plotly UMAP on the Select page', await page.locator('[id$="libraries_umap_plot"]').count() === 0);
  const n = m.n;
  check('table lists every library', await waitTable(n), await tableTotal());
  if (mode === 'desktop') {
    const bb = await page.locator('[id$="subset_builder-use_metadata"]').boundingBox();
    check('"Use as selection" is inside the first screen', bb && bb.y + bb.height < 1000, bb ? Math.round(bb.y) : 'not found');
  } else {
    const order = await page.evaluate(() => { const y = s => document.querySelector(s).getBoundingClientRect().top; return [y('.rc-selection-panel'), y('.rc-umap'), y('.rc-umap-legend'), y('.rc-umap-stage'), y('[id$="libraries_data_table"]')]; });
    check('phone order: Selection panel, UMAP, legend below the plot, table', order[0] < order[1] && order[2] > order[3] && order[4] > order[2], order.map(Math.round).join(','));
    check('phone: no page-level sideways scroll', await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth + 1));
  }
  const chips = () => page.evaluate(() => Array.from(document.querySelectorAll('#rc-context-bar .rc-ctx-chip-name')).map(e => e.textContent));
  await shot('1_first_paint');

  // 2. recolour without a server round trip
  for (const id of ['inhibitors', 'frame0', 'BioProject', 'tissue']) {
    const has = await page.evaluate((id) => !!Object.values(window.RcUmap.instances)[0].data.columns.find(c => c.id === id), id);
    if (!has) { check('recolour ' + id, true, 'column not in this payload: skipped'); continue; }
    await page.selectOption('.rc-umap-select', id);
    const r = await page.evaluate(() => { const w = Object.values(window.RcUmap.instances)[0]; return { ms: w.metrics.recolour_ms, title: w.legend.querySelector('.rc-umap-legend-title').textContent, rows: w.legend.querySelectorAll('.rc-umap-legend-row').length }; });
    check('recolour ' + id, r.ms < 200 && r.title.length > 0, `${r.ms} ms, legend "${r.title}", ${r.rows} rows`);
    if (id !== 'tissue') await shot('2_colour_' + id);
  }

  // 3. highlight libraries: lasso on desktop, a legend tap on phones (no lasso tools there) -> table and counts follow
  await page.locator('.rc-umap').scrollIntoViewIfNeeded();
  if (mode === 'phone') {
    check('phone starts in tap mode without lasso tools', m.mode === 'tap' && await page.locator('.rc-umap-modes button[data-mode="lasso"]').count() === 0, m.mode);
    await page.locator('.rc-umap-legend-row').nth(2).click();
  } else {
    await drag([[0.30, 0.30], [0.62, 0.28], [0.66, 0.62], [0.34, 0.66], [0.30, 0.30]]);
  }
  const nSel = await page.evaluate(() => Object.values(window.RcUmap.instances)[0].nSelected);
  check('libraries highlighted', nSel > 0 && nSel < n, nSel);
  check('table follows the highlight', await waitTable(nSel), await tableTotal());
  const current = async () => page.locator('.rc-selgroups-current').innerText();
  await page.waitForFunction((k) => document.querySelector('.rc-selgroups-current').textContent.replace(/,/g, '').includes(String(k)), nSel, { timeout: 15000 }).catch(() => {});
  check('Selection panel counts the highlight', (await current()).replace(/,/g, '').includes(String(nSel)), await current());
  await shot('3_highlight');

  // 4. group from the selection; it becomes the shared subset and the colouring
  await page.fill('[id$="groups-new_name"]', 'lasso A');
  await page.click('[id$="groups-add"]');
  await page.waitForSelector('.rc-selgroups-row', { timeout: 15000 });
  check('group created with its name', (await groupNames()).join('|') === 'lasso A', (await groupNames()).join('|'));
  await page.waitForFunction(() => Object.values(window.RcUmap.instances)[0].colorBy === '__groups', null, { timeout: 15000 }).catch(() => {});
  check('first group switches the colouring to selection groups', await page.evaluate(() => Object.values(window.RcUmap.instances)[0].colorBy) === '__groups');
  await page.waitForFunction(() => Array.from(document.querySelectorAll('#rc-context-bar .rc-ctx-chip-name')).some(e => e.textContent === 'lasso A'), null, { timeout: 15000 }).catch(() => {});
  check('context bar shows the group', (await chips()).includes('lasso A'), (await chips()).join('|'));

  // 5. the highlight is cleared once it became a group: table back to all, group kept
  check('after "New group": highlight cleared, table shows all libraries', await waitTable(n), await tableTotal());
  check('UMAP highlight cleared', await page.waitForFunction(() => Object.values(window.RcUmap.instances)[0].nSelected === 0, null, { timeout: 15000 }).then(() => true).catch(() => false));
  check('the group stays', (await groupNames()).length === 1);

  // 6. second group from a legend click (metadata category)
  await page.selectOption('.rc-umap-select', 'tissue');
  const firstRow = page.locator('.rc-umap-legend-row').first();
  const catName = await firstRow.locator('.rc-umap-legend-name').innerText();
  const catN = Number((await firstRow.locator('.rc-umap-legend-count').innerText()).replace(/,/g, ''));
  await firstRow.click();
  check('legend click selects the category', await waitTable(catN), `${catName}: ${catN}`);
  await page.waitForFunction((k) => document.querySelector('.rc-selgroups-current').textContent.replace(/,/g, '').includes(String(k)), catN, { timeout: 15000 }).catch(() => {});
  await page.click('[id$="groups-add"]');
  await page.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length === 2, null, { timeout: 15000 });
  const names2 = await groupNames();
  check('second group, named after the category', names2.length === 2 && names2[1] === catName, names2.join('|'));
  await page.selectOption('.rc-umap-select', '__groups');
  await shot('4_two_groups');

  // 7. rename + set operation (exclude the selection from group 1)
  await page.locator('.rc-selgroups-row').first().locator('.rc-selgroups-rename').fill('lasso renamed');
  await page.locator('.rc-selgroups-row').first().locator('.rc-selgroups-rename').dispatchEvent('change');
  await page.waitForFunction(() => document.querySelector('.rc-selgroups-row .rc-selgroups-rename').value === 'lasso renamed' && /lasso renamed/.test(document.querySelector('.rc-umap-legend').innerText), null, { timeout: 15000 }).catch(() => {});
  check('rename reaches the UMAP legend', /lasso renamed/.test(await page.locator('.rc-umap-legend').innerText()));
  await page.selectOption('.rc-umap-select', 'tissue');
  await page.locator('.rc-umap-legend-row').first().click();      // highlight the first category again for the set operation
  await page.waitForFunction(() => /highlighted/.test(document.querySelector('.rc-selgroups-current').textContent) && !/Nothing/.test(document.querySelector('.rc-selgroups-current').textContent), null, { timeout: 15000 }).catch(() => {});
  await page.waitForFunction(() => !document.querySelector('.rc-selgroups-row button:nth-child(4)').disabled, null, { timeout: 15000 }).catch(() => {});
  const before = await page.locator('.rc-selgroups-row').first().locator('.rc-selgroups-n').innerText();
  await page.locator('.rc-selgroups-row').first().locator('button').nth(3).click();
  await page.waitForTimeout(1500);
  const after = await page.locator('.rc-selgroups-row').first().locator('.rc-selgroups-n').innerText();
  check('set operation (exclude selection) is applied or refused with a notice', before !== after || /left unchanged|did not change/.test(await page.locator('body').innerText()), `${before} -> ${after}`);
  await page.locator('.rc-umap-toolbar button', { hasText: 'Clear highlight' }).click();
  check('clear highlight: table shows all libraries again', await waitTable(n), await tableTotal());

  // 8. level page gets the subset (the context bar and the page read the same shared selection)
  const expected = await groupNames();
  await page.locator('[id$="subset_builder-level_global"]').scrollIntoViewIfNeeded();
  await page.click('[id$="subset_builder-level_global"]');
  const okLevel = await page.waitForFunction((names) => { const tab = document.querySelector('.navbar .nav-link.active, .navbar .dropdown-item.active'); const c = Array.from(document.querySelectorAll('#rc-context-bar .rc-ctx-chip-name')).map(e => e.textContent); return names.every(x => c.includes(x)) && document.querySelector('[id^="global-"]') && document.querySelector('[id^="global-"]').offsetParent !== null; }, expected, { timeout: 60000 }).then(() => true).catch(() => false);
  check('Global page is open with the groups of the shared selection', okLevel, (await chips()).join('|'));
  const bodyHas = await page.waitForFunction((names) => names.every(x => document.body.innerText.includes(x)), expected, { timeout: 30000 }).then(() => true).catch(() => false);
  check('level page names the groups', bodyHas, expected.join('|'));
  await page.waitForTimeout(1500);
  await shot('5_level_global');

  // 10. back to Select: groups and UMAP are still there
  await page.goto(page.url().split('#')[0].split('?')[0] + '#Observatory').catch(() => {});
  await page.evaluate(() => { const a = Array.from(document.querySelectorAll('.navbar a')).find(x => /Select/.test(x.textContent)); if (a) a.click(); });
  await ready();
  check('back on Select: groups persist', (await groupNames()).join('|') === expected.join('|'), (await groupNames()).join('|'));
  check('back on Select: UMAP still shows the groups', await page.evaluate(() => Object.values(window.RcUmap.instances)[0].groups.length) === expected.length);

  // 11. remove all groups, then switch collection: nothing stale
  await page.locator('[id$="groups-clear"]').scrollIntoViewIfNeeded();
  await page.click('[id$="groups-clear"]');
  await page.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length === 0, null, { timeout: 15000 }).catch(() => {});
  await page.waitForFunction(() => Array.from(document.querySelectorAll('#rc-context-bar .rc-ctx-chip-name')).some(e => e.textContent === 'All libraries'), null, { timeout: 15000 }).catch(() => {});
  check('clear selection: context bar back to all libraries', (await chips()).join('|') === 'All libraries', (await chips()).join('|'));
  // quick filter + recipe name (T12): Tissue -> first value -> "Use as selection" names the group after the value
  await page.click('[id$="subset_builder-quick_tissue"]');
  await page.waitForFunction(() => document.querySelector('[id$="subset_builder-filter_column"]').value === 'TISSUE', null, { timeout: 15000 }).catch(() => {});
  check('quick filter opens the tissue filter', await page.evaluate(() => document.querySelector('[id$="subset_builder-filter_column"]').value) === 'TISSUE');
  await page.waitForTimeout(800);
  await page.evaluate(() => { const sel = document.querySelector('[id$="subset_builder-filter_values"]').selectize; sel.addOption({ value: 'liver', label: 'liver' }); sel.setValue(['liver']); });
  await page.waitForFunction(() => /liver/.test(document.querySelector('[id$="subset_builder-metadata_preview"]').innerText), null, { timeout: 15000 }).catch(() => {});
  await page.click('[id$="subset_builder-use_metadata"]');
  await page.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length === 1, null, { timeout: 15000 }).catch(() => {});
  check('metadata filter TISSUE = liver makes a group named "liver"', (await groupNames()).join('|') === 'liver', (await groupNames()).join('|'));
  await shot('7_metadata_group');

  // 12. share link round trip with this selection (links carry selections up to 4,000 characters; larger ones
  //     travel as a hash that only the same session can resolve: known limit of the share link, not of Select)
  await page.click('[id$="subset_builder-level_global"]');
  await page.waitForFunction(() => { const e = document.querySelector('[id^="global-"]'); return e && e.offsetParent !== null; }, null, { timeout: 60000 }).catch(() => {});
  await page.waitForTimeout(1000);
  const copy = page.locator('.rc-share-link button:visible').first();
  await copy.click();
  const link = await page.waitForFunction(() => { const e = Array.from(document.querySelectorAll('.rc-share-link input[aria-label="Share link"]')).find(x => x.value && x.offsetParent !== null); return e ? e.value : null; }, null, { timeout: 15000 }).then(h => h.jsonValue()).catch(() => null);
  check('share link carries the selection', !!link && /[?&]subset=/.test(link), link ? link.length + ' characters' : 'none');
  if (link) {
    const p2 = await ctx.newPage();
    const u = new URL(link);
    await p2.goto(base.replace(/\/$/, '') + '/' + u.search + u.hash, { timeout: 120000 });
    await p2.waitForFunction(() => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected(), null, { timeout: 60000 });
    await p2.waitForFunction(() => Array.from(document.querySelectorAll('#rc-context-bar .rc-ctx-chip-name')).some(e => e.textContent === 'liver'), null, { timeout: 30000 }).catch(() => {});
    await p2.evaluate(() => { const a = Array.from(document.querySelectorAll('.navbar a')).find(x => /Select/.test(x.textContent)); if (a) a.click(); });
    const okShare = await p2.waitForFunction(() => { const g = Array.from(document.querySelectorAll('.rc-selgroups-row .rc-selgroups-rename')).map(e => e.value); const w = window.RcUmap && Object.values(RcUmap.instances)[0]; return g.join('|') === 'liver' && w && w.groups.length === 1; }, null, { timeout: 60000 }).then(() => true).catch(() => false);
    check('share link round trip: the selection comes back as a group on Select and on the UMAP', okShare, (await p2.evaluate(() => Array.from(document.querySelectorAll('.rc-selgroups-row .rc-selgroups-rename')).map(e => e.value))).join('|'));
    await p2.close();
  }
  await page.evaluate(() => { const a = Array.from(document.querySelectorAll('.navbar a')).find(x => /Select/.test(x.textContent)); if (a) a.click(); });
  await ready();
  await page.locator('[id$="groups-clear"]').scrollIntoViewIfNeeded();
  await page.click('[id$="groups-clear"]');
  await page.goto(base + '?level=select&collection=all_samples-Mus_musculus', { timeout: 120000 });
  await ready();
  const mouse = await page.evaluate(() => { const w = Object.values(window.RcUmap.instances)[0]; return { n: w.data.n, coll: w.data.collection, sel: w.nSelected, groups: w.groups.length }; });
  check('collection switch: mouse UMAP, no selection, no groups', mouse.coll === 'all_samples-Mus_musculus' && mouse.sel === 0 && mouse.groups === 0, JSON.stringify(mouse));
  check('collection switch: table lists the mouse libraries', await waitTable(mouse.n), await tableTotal());
  await shot('6_mouse');

  check('no JavaScript errors', errors.length === 0, errors.slice(0, 3).join(' | '));
  await browser.close();
  const failed = results.filter(r => !r.ok);
  console.log(`\n${results.length - failed.length} / ${results.length} checks passed (${mode})`);
  process.exit(failed.length ? 1 : 0);
})().catch(e => { console.error(e); process.exit(2); });
