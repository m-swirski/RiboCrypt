// Draw on arrival (phase 3, T2) with timings. Run right after an app start for the cold numbers.
//   RC_APP_URL=... node tests/manual/draw_on_arrival.cjs [desktop|phone] [shots] [cold|warm]
// cold: the Heatmap page asks first ("Draw heatmap"), a press draws it; a second visit draws by itself.
const { check, idle, tab, input, open, shot, visibleText, plotDrawn, run, mode, base } = require('./rc_lib.cjs');
const phase = process.argv[4] || 'cold';
const sec = t0 => ((Date.now() - t0) / 1000).toFixed(1);
async function arrive(ctx, path, sel, timeout) {  // seconds from navigation start to a drawn plot (no click)
  const page = await ctx.newPage(); const t0 = Date.now();
  await page.goto(base + path, { timeout: 120000 });
  const ok = await plotDrawn(page, sel, timeout);
  return { page, ok, s: sec(t0) };
}
run(async ctx => {
  const mb = '#browser_allsamp-myPlotlyPlot';
  if (phase === 'cold') {
    const page = await ctx.newPage(); let t0 = Date.now();
    await page.goto(base + '#MegaBrowser', { timeout: 120000 });
    await page.waitForSelector('#browser_allsamp-rc_draw', { state: 'visible', timeout: 90000 });
    const text = await visibleText(page, '#browser_allsamp-rc_arrival');
    check(/Heatmap of ATF4 in [0-9,]+ libraries takes about [0-9]+ s the first time/.test(text), `cold, not cached: asks first (${sec(t0)} s): "${text.replace(/\s+/g, ' ').slice(-90)}"`);
    await shot(page, 'arrival_heatmap_ask');
    t0 = Date.now(); await page.click('#browser_allsamp-rc_draw');
    await page.waitForTimeout(700);
    const busyNote = await page.evaluate(() => { const e = document.querySelector('#browser_allsamp-rc_arrival .rc-when-drawing'); return e ? getComputedStyle(e).display + '|' + e.innerText : 'missing'; });
    check(/^block\|.*Reading [0-9,]+ libraries at ATF4/.test(busyNote.replace(/\n/g, ' ')), `loading note visible while drawing: "${busyNote.replace(/\s+/g, ' ').slice(0, 90)}"`);
    await shot(page, 'arrival_heatmap_loading');
    check(await plotDrawn(page, mb, 120000), `TIMING cold Heatmap ATF4 all libraries after "Draw heatmap": ${sec(t0)} s`);
    await idle(page, 1500);
    const line = await visibleText(page, '#browser_allsamp-rc_arrival');
    check(/ATF4 in [0-9,]+ libraries \(all\)/.test(line), `state line: "${line.replace(/\s+/g, ' ').slice(0, 150)}"`);
    await shot(page, 'arrival_heatmap_drawn'); await page.close();
  }
  let a = await arrive(ctx, '#MegaBrowser', mb, 60000);
  check(a.ok, `TIMING warm arrival #MegaBrowser -> heatmap without a click: ${a.s} s (navigation start to plot)`);
  await a.page.waitForTimeout(500); await shot(a.page, 'arrival_heatmap_warm'); await a.page.close();

  a = await arrive(ctx, '#browser', '#browser-c', 60000);
  check(a.ok, `TIMING ${phase} arrival #browser (Tracks, merged track) -> plot without a click: ${a.s} s`);
  await shot(a.page, 'arrival_tracks'); await a.page.close();

  // translon card -> Meta-loci: aggregated on arrival (same path as the button). With ALL libraries the page's own
  // cost check refuses (371 loci x 5,400 libraries) and says so; with a selection of one study it draws.
  let page = await open(ctx, '?level=translons&organism=Homo%20sapiens&translon=pep1', 2500);
  await page.waitForSelector('#predicted_translons-jump_metaloci', { state: 'visible', timeout: 90000 });
  let t0 = Date.now(); await page.click('#predicted_translons-jump_metaloci');
  await page.waitForFunction(() => /too large|loci x/.test((document.querySelector('.tab-pane.active[data-value="metalocus"]') || {}).innerText || ''), null, { timeout: 60000 }).catch(() => {});
  const cost = await visibleText(page, '#metalocus-cost');
  check(await tab(page) === 'metalocus' && /too large/.test(cost), `card -> Meta-loci, all libraries: the cost check answers instead of a blank page (${sec(t0)} s): "${cost.replace(/\s+/g, ' ').slice(0, 80)}"`);
  await shot(page, 'arrival_metaloci_all'); await page.close();
  page = await open(ctx, '#Studies', 2000);
  await page.waitForSelector('#study_info-metadata tbody tr td', { timeout: 60000 });
  await page.fill('#study_info-metadata .dataTables_filter input[type="search"]', 'PRJNA727298'); await idle(page, 1500);
  await page.locator('#study_info-metadata tbody tr', { hasText: 'PRJNA727298-homo_sapiens' }).first().locator('td').nth(1).click();
  await page.waitForSelector('.modal.show #open_in_select', { timeout: 15000 }); await page.click('.modal.show #open_in_select'); await idle(page, 2500);
  const sq = mode === 'phone' ? '#app_search-query' : '#app_search-query';
  await page.fill(sq, 'pep1'); await page.press(sq, 'Enter');
  await page.waitForSelector('#predicted_translons-jump_metaloci', { state: 'visible', timeout: 90000 }); await idle(page, 1500);
  t0 = Date.now(); await page.click('#predicted_translons-jump_metaloci');
  check(await plotDrawn(page, '#metalocus-heatmap', 120000), `TIMING ${phase} card -> Meta-loci (uORF starts, selection of 16 libraries) drawn without "Update plot": ${sec(t0)} s`);
  check(await input(page, 'metalocus-source') === 'annotation', `meta-loci source ${await input(page, 'metalocus-source')}`);
  await shot(page, 'arrival_metaloci'); await page.close();

  // a gene with few reads in many libraries: the dropped-library line says how many are shown
  page = await ctx.newPage(); t0 = Date.now(); await page.goto(base + '?level=single_locus&locus=ENST00000616016', { timeout: 120000 });
  check(await plotDrawn(page, mb, 120000), `TIMING ${phase} share link Heatmap SAMD11 (all libraries): ${sec(t0)} s`);
  await idle(page, 1500);
  const sline = await visibleText(page, '#browser_allsamp-rc_arrival');
  check(/SAMD11 in [0-9,]+ libraries \(all\)/.test(sline), `state line of the shared view: "${sline.replace(/\s+/g, ' ').slice(0, 120)}"`);
  await shot(page, 'arrival_heatmap_dropped'); await page.close();

  // unknown gene in a link: notice + default gene drawn
  page = await ctx.newPage(); await page.goto(base + '?level=single_locus&locus=NOTAGENE', { timeout: 120000 });
  await page.waitForFunction(() => /which is not in/.test((document.querySelector('#shiny-notification-panel') || {}).innerText || ''), null, { timeout: 60000 }).catch(() => {});
  const note = await visibleText(page, '#shiny-notification-panel');
  check(/This link names the gene 'NOTAGENE', which is not in Homo sapiens\. Showing the default gene\./.test(note), `unknown gene notice: "${note.replace(/\s+/g, ' ').trim().slice(0, 100)}"`);
  check(await plotDrawn(page, mb, 60000), 'default gene drawn after a link with an unknown gene');
  await shot(page, 'arrival_bad_locus');
});
