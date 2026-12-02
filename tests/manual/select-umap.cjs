// Real-browser check of the Select page UMAP and the selection groups (app v2 phase 3).
//
//   RC_APP_URL=http://127.0.0.1:7791/ node tests/manual/select-umap.cjs [desktop|phone] [screenshot dir]
//
// Needs a running dev app with the human and mouse collections and Playwright
// (RC_PLAYWRIGHT, default /tmp/ribocrypt_browser_bench/node_modules/playwright).
// Steps: first paint -> recolour (categorical, numeric) -> lasso -> group -> second group from a legend click ->
// set operation -> shared subset reaches a level page (MegaBrowser reference groups) -> back: groups persist ->
// share link round trip -> clear -> collection switch. B2: colour by gene / metric / QC grade, axis titles (2b),
// preset chips (13), last selection per species in localStorage (14). Exits 1 when a check fails.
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

  // 2b. extra colourings (B2.1): gene, context-bar gene, library metric, QC grade, axis titles
  const extra = () => page.evaluate(() => { const w = Object.values(window.RcUmap.instances)[0]; const c = w.buckets.column || {}; return { colour: w.colorBy, label: c.label, ms: w.metrics.extra_ms, round: w.metrics.extra_round_ms, n: w.metrics.extra_n || 0, state: w.root.dataset.extra,
    title: w.legend.querySelector('.rc-umap-legend-title').textContent, note: (w.legend.querySelector('.rc-umap-legend-note') || {}).textContent || '', status: document.querySelector('.rc-umap-extra-status').textContent }; });
  const waitExtra = (k) => page.waitForFunction((k) => { const w = Object.values(window.RcUmap.instances)[0]; return (w.metrics.extra_n || 0) >= k && w.root.dataset.extra !== 'busy'; }, k, { timeout: 90000 }).then(() => true).catch(() => false);
  check('gene box is on the page', await page.locator('.rc-umap-extra-gene').count() === 1);
  await page.waitForFunction(() => !!Object.values(window.RcUmap.instances)[0].extraOptions, null, { timeout: 30000 }).catch(() => {});
  await page.fill('.rc-umap-extra-gene', 'ALB');
  await page.click('.rc-umap-extra-go');
  const busy = await page.evaluate(() => document.querySelector('.rc-umap-extra-status').textContent);
  check('gene request shows a loading state at once', /Loading ALB/.test(busy) || (await extra()).colour === 'x:gene', busy);
  check('ALB values arrive', await waitExtra(1));
  let e1 = await extra();
  check('UMAP is coloured by ALB, legend with units', e1.colour === 'x:gene' && /ALB/.test(e1.title) && /log10\(CPM \+ 1\)/.test(e1.note), `${e1.title}; ${e1.note.slice(0, 90)}`);
  check('recolour after the values arrived < 300 ms', e1.ms < 300, `${e1.ms} ms on the client (decode + recolour + draw); ${e1.round} ms from the click to the picture`);
  const alb = await page.evaluate(() => { const w = Object.values(window.RcUmap.instances)[0]; const g = w.data.columns.find(c => c.id === 'x:gene'), t = w.data.columns.find(c => c.id === 'tissue'), cl = w.data.columns.find(c => c.id === 'cell_line');
    const med = (a) => { a.sort((x, y) => x - y); return a.length ? a[a.length >> 1] : null; };
    const liver = [], hep = [], rest = []; const li = t ? t.levels.indexOf('liver') : -1, hi = cl ? cl.levels.findIndex(v => /^hep ?g2$/i.test(v)) : -1;
    for (let i = 0; i < w.data.n; i++) { if (g.q[i] === 255) continue; if (hi >= 0 && cl.codes[i] === hi) hep.push(g.q[i]); if (li >= 0 && t.codes[i] === li) liver.push(g.q[i]); else rest.push(g.q[i]); }
    return { liver: med(liver), nLiver: liver.length, hepg2: med(hep), nHep: hep.length, rest: med(rest), hi: g.hi, missing: Array.from(g.q).filter(v => v === 255).length }; });
  check('ALB lights up liver and HepG2 (median colour step of 254)', alb.liver > alb.rest + 80 && alb.hepg2 > alb.rest + 80, JSON.stringify(alb));
  await shot('8_gene_ALB');
  await page.fill('.rc-umap-extra-gene', 'NOTAGENE1');
  await page.locator('.rc-umap-extra-gene').press('Enter');
  await page.waitForFunction(() => document.querySelector('.rc-umap-extra-status').classList.contains('rc-umap-extra-error'), null, { timeout: 30000 }).catch(() => {});
  e1 = await extra();
  check('unknown gene: message, colouring unchanged', /not a gene/.test(e1.status) && e1.colour === 'x:gene', e1.status);
  const hasCtx = await page.evaluate(() => { const b = document.querySelector('.rc-umap-extra-ctx'); return b.style.display !== 'none' ? b.textContent : ''; });
  if (hasCtx) {
    await page.click('.rc-umap-extra-ctx');
    await waitExtra(2); e1 = await extra();
    check('one click colours by the context-bar gene', e1.colour === 'x:gene' && e1.title.indexOf(hasCtx.replace('Colour by ', '')) === 0, `${hasCtx} -> ${e1.title}`);
  } else check('one click colours by the context-bar gene', true, 'no gene in the context bar yet: skipped');
  const k0 = (await extra()).n;
  const metricIds = await page.evaluate(() => Array.from(document.querySelectorAll('.rc-umap-select optgroup[data-extra] option')).map(o => o.value));
  check('library metrics and QC grade are offered', metricIds.includes('x:grade') && metricIds.includes('x:metric:frame0') && metricIds.includes('x:metric:score_TOP'), metricIds.length + ' options');
  await page.selectOption('.rc-umap-select', 'x:metric:score_TOP');
  await waitExtra(k0 + 1); e1 = await extra();
  check('colour by a library metric (5\'TOP score)', e1.colour === 'x:metric:score_TOP' && /TOP/.test(e1.title) && e1.ms < 300, `${e1.title}; ${e1.ms} ms; ${e1.note.slice(0, 80)}`);
  await shot('8_metric_TOP');
  await page.selectOption('.rc-umap-select', 'x:grade');
  await waitExtra(k0 + 2); e1 = await extra();
  const gradeRows = await page.evaluate(() => Array.from(document.querySelectorAll('.rc-umap-legend-row')).map(r => r.querySelector('.rc-umap-legend-name').textContent + ':' + r.querySelector('.rc-umap-swatch').style.background));
  check('QC grade is categorical with its own colours', e1.colour === 'x:grade' && gradeRows.length >= 4 && /^A:rgb\(24, 79, 149\)/.test(gradeRows[0]), gradeRows.join(' '));
  await shot('8_grade');
  const axes = await page.evaluate(() => Array.from(document.querySelectorAll('.rc-umap-axis-title')).map(b => ({ text: b.textContent, tip: b.title })));
  if (axes.length) {
    check('axis titles carry the stored meaning; tooltip gives the within-study correlation', axes.length === 2 && /^UMAP 1/.test(axes[0].text) && /Within-study Pearson correlation/.test(axes[0].tip) && /[+-]0\.\d\d/.test(axes[0].tip), axes.map(a => a.text).join(' | '));
    const weakKept = await page.evaluate(() => { const o = Object.values(window.RcUmap.instances)[0].extraOptions.axes; return o.every(a => !/weak/.test(a.label) || document.querySelector('.rc-umap-axis-caption').textContent.includes(a.label)); });
    check('the word "weak" of the annotation is kept', weakKept);
    await page.locator('.rc-umap-axis-title').first().click();
    check('tap on an axis title shows the explanation (phones have no hover)', await page.locator('.rc-umap-axis-detail').isVisible());
    await page.locator('.rc-umap-axis-title').first().click();
  } else check('axis titles', true, 'no axis annotation for the current UMAP fit: nothing shown (correct)');
  await page.selectOption('.rc-umap-select', 'tissue');
  check('back to a payload column', (await extra()).colour === 'tissue');
  if (mode === 'phone') check('phone: gene box does not widen the page', await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth + 1));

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

  // 10. back to Select: groups and UMAP are still there.
  //  a) in the same session (navbar, no page load): the groups never left the server state.
  //  b) after a full page load: since the T3 history the level page's entry is "?<query>#global", so a goto to
  //     "/#Observatory" is a new document and a new Shiny session; the groups come back from the per-species
  //     localStorage copy (S7), about 2 s after the UMAP has drawn (query -> server -> groups). The old step checked
  //     right after ready() and so raced the restore (bug 12 of phase 5: groups looked lost).
  const upperGroups = () => page.evaluate(() => Object.values(window.RcUmap.instances)[0].groups.length);
  await page.evaluate(() => { window.__rcSameDoc = 1; });
  await page.evaluate(() => { const a = Array.from(document.querySelectorAll('.navbar a')).find(x => /Select/.test(x.textContent)); if (a) a.click(); });
  await ready();
  await page.waitForFunction((k) => document.querySelectorAll('.rc-selgroups-row').length === k, expected.length, { timeout: 15000 }).catch(() => {});
  check('back on Select (navbar): same page, no reload', await page.evaluate(() => window.__rcSameDoc === 1));
  check('back on Select: groups persist', (await groupNames()).join('|') === expected.join('|'), (await groupNames()).join('|'));
  check('back on Select: UMAP still shows the groups', await upperGroups() === expected.length);
  await page.click('[id$="subset_builder-level_global"]');
  await page.waitForFunction(() => { const e = document.querySelector('[id^="global-"]'); return e && e.offsetParent !== null; }, null, { timeout: 60000 }).catch(() => {});
  await page.goto(page.url().split('#')[0].split('?')[0] + '#Observatory').catch(() => {});
  await page.evaluate(() => { const a = Array.from(document.querySelectorAll('.navbar a')).find(x => /Select/.test(x.textContent)); if (a) a.click(); });
  await ready();
  const tRestore = Date.now();
  await page.waitForFunction((k) => document.querySelectorAll('.rc-selgroups-row').length === k && Object.values(window.RcUmap.instances)[0].groups.length === k, expected.length, { timeout: 30000 }).catch(() => {});
  check('after a page load: groups restored from the browser copy', (await groupNames()).join('|') === expected.join('|'), `${(await groupNames()).join('|')}; ${Date.now() - tRestore} ms after the UMAP drew`);
  check('after a page load: UMAP shows the restored groups', await upperGroups() === expected.length);
  check('after a page load: "Restored your last selection" notice', /Restored your last selection/.test(await page.locator('.rc-restore-notice').innerText().catch(() => '')));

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

  // 13. preset chips (B2.2): live counts, a click makes named groups
  const chipList = () => page.evaluate(() => Array.from(document.querySelectorAll('.rc-preset-chip')).map(c => ({ id: c.dataset.preset, label: c.querySelector('.rc-preset-label').textContent, count: c.querySelector('.rc-preset-count').textContent })));
  await page.waitForFunction(() => document.querySelectorAll('.rc-preset-chip').length >= 3, null, { timeout: 30000 }).catch(() => {});
  const mouseChips = await chipList();
  check('mouse: preset chips with libraries and studies', mouseChips.length >= 3 && mouseChips.every(c => /^[\d,]+ libraries · [\d,]+ stud(y|ies)$/.test(c.count)), mouseChips.map(c => c.label + ' [' + c.count + ']').join('; '));
  await page.goto(base + '?level=select&collection=all_samples-Homo_sapiens', { timeout: 120000 });
  await ready();
  await page.waitForFunction(() => !!document.querySelector('.rc-preset-chip[data-preset="frozen_chx"]'), null, { timeout: 30000 }).catch(() => {});
  await page.waitForFunction(() => !!document.querySelector('.rc-preset-chip[data-preset="grade_a"]'), null, { timeout: 30000 }).catch(() => {});
  const humanChips = await chipList();
  check('human: presets incl. the QC grade one (grades arrive a moment later)', humanChips.some(c => c.id === 'grade_a') && humanChips.some(c => c.id === 'frozen_chx'), humanChips.map(c => c.label + ' [' + c.count + ']').join('; '));
  check('no group restored on a first visit', (await groupNames()).length === 0 && await page.locator('.rc-restore-notice').count() === 0);
  if (mode === 'desktop') {
    const order = await page.evaluate(() => [document.querySelector('.rc-presets').getBoundingClientRect().top, document.querySelector('.rc-selection-panel').getBoundingClientRect().top]);
    check('chips sit above the selection builder', order[0] < order[1], order.map(Math.round).join(' < '));
  }
  await shot('9_presets');
  const chip = humanChips.find(c => c.id === 'frozen_chx');
  await page.click('.rc-preset-chip[data-preset="frozen_chx"]');
  await page.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length === 2, null, { timeout: 15000 }).catch(() => {});
  const presetGroups = await groupNames();
  const presetN = await page.evaluate(() => Array.from(document.querySelectorAll('.rc-selgroups-row .rc-selgroups-n')).map(e => Number(e.textContent.replace(/,/g, '').match(/\d+/)[0])));
  check('preset click makes named groups', presetGroups.join('|') === 'frozen|chx', presetGroups.join('|'));
  check('chip count = libraries of its groups', chip && presetN.reduce((a, b) => a + b, 0) === Number(chip.count.replace(/,/g, '').match(/^(\d+)/)[1]), `${chip && chip.count} vs ${presetN.join(' + ')}`);
  await page.waitForFunction(() => { try { return !!localStorage.getItem('rc.select.last::all_samples-Homo_sapiens'); } catch (e) { return false; } }, null, { timeout: 15000 }).catch(() => {});
  await shot('9_preset_groups');

  // 14. the last selection of the species comes back after a reload, with a dismissible notice
  await page.goto(base + '?level=select&collection=all_samples-Homo_sapiens', { timeout: 120000 });
  await ready();
  await page.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length === 2, null, { timeout: 30000 }).catch(() => {});
  check('reload: last selection restored', (await groupNames()).join('|') === 'frozen|chx', (await groupNames()).join('|'));
  const noticeText = await page.locator('.rc-restore-notice').innerText().catch(() => '');
  check('notice "Restored your last selection"', /Restored your last selection/.test(noticeText), noticeText.replace(/\s+/g, ' '));
  await shot('9_restored');
  await page.click('.rc-restore-close');
  await page.waitForFunction(() => !document.querySelector('.rc-restore-notice'), null, { timeout: 15000 }).catch(() => {});
  check('notice dismissed, groups stay', await page.locator('.rc-restore-notice').count() === 0 && (await groupNames()).length === 2);
  // a selection that arrives by URL is never overridden
  if (link) {
    const u = new URL(link);
    await page.goto(base.replace(/\/$/, '') + '/' + u.search + u.hash, { timeout: 120000 });
    await page.waitForFunction(() => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected(), null, { timeout: 60000 });
    await page.waitForFunction(() => Array.from(document.querySelectorAll('#rc-context-bar .rc-ctx-chip-name')).some(e => e.textContent === 'liver'), null, { timeout: 30000 }).catch(() => {});
    await page.evaluate(() => { const a = Array.from(document.querySelectorAll('.navbar a')).find(x => /Select/.test(x.textContent)); if (a) a.click(); });
    await page.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length >= 1, null, { timeout: 60000 }).catch(() => {});
    await page.waitForTimeout(2500);
    check('selection from the URL wins over the stored one', (await groupNames()).join('|') === 'liver' && await page.locator('.rc-restore-notice').count() === 0, (await groupNames()).join('|'));
  }
  // "Start empty" removes the restored groups and forgets them
  await page.goto(base + '?level=select&collection=all_samples-Homo_sapiens', { timeout: 120000 });
  await ready();
  await page.waitForSelector('.rc-restore-notice', { timeout: 30000 }).catch(() => {});
  await page.locator('.rc-restore-notice a').click().catch(() => {});
  await page.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length === 0, null, { timeout: 15000 }).catch(() => {});
  await page.waitForFunction(() => { try { return !localStorage.getItem('rc.select.last::all_samples-Homo_sapiens'); } catch (e) { return true; } }, null, { timeout: 15000 }).catch(() => {});
  await page.goto(base + '?level=select&collection=all_samples-Homo_sapiens', { timeout: 120000 });
  await ready();
  await page.waitForTimeout(3000);
  check('"Start empty" forgets the stored selection', (await groupNames()).length === 0 && await page.locator('.rc-restore-notice').count() === 0);
  // blocked storage (private windows): the page works, nothing is restored
  const ctx2 = await browser.newContext({ viewport: { width: 1200, height: 900 } });
  await ctx2.addInitScript(() => { Object.defineProperty(window, 'localStorage', { get() { throw new Error('blocked'); } }); });
  const p3 = await ctx2.newPage(); const errors3 = []; p3.on('pageerror', e => errors3.push(String(e)));
  await p3.goto(base + '?level=select&collection=all_samples-Homo_sapiens', { timeout: 120000 });
  await ready(p3);
  await p3.waitForFunction(() => !!document.querySelector('.rc-preset-chip[data-preset="mito"]'), null, { timeout: 30000 }).catch(() => {});
  await p3.click('.rc-preset-chip[data-preset="mito"]');
  const okBlocked = await p3.waitForFunction(() => document.querySelectorAll('.rc-selgroups-row').length === 1, null, { timeout: 15000 }).then(() => true).catch(() => false);
  check('blocked localStorage: presets and groups still work, no script error', okBlocked && errors3.length === 0, errors3.slice(0, 2).join(' | '));
  await ctx2.close();

  check('no JavaScript errors', errors.length === 0, errors.slice(0, 3).join(' | '));
  await browser.close();
  const failed = results.filter(r => !r.ok);
  console.log(`\n${results.length - failed.length} / ${results.length} checks passed (${mode})`);
  process.exit(failed.length ? 1 : 0);
})().catch(e => { console.error(e); process.exit(2); });
