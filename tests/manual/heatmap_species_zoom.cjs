// Single locus > Heatmap regressions (Håkon 2026-12-09):
// 1) species change while the heatmap draws: "go" pressed while the new species' isoform is unresolved crashed
//    ("Empty transcript isoform given!" / "subscript contains invalid names", session lost). Now the press waits
//    and draws the new species' default (canonical / MANE) isoform once.
// 2) zoom in / out: the heatmap moved up and down (the loading note above it showed on every busy moment). Now one
//    zoom re-renders no output and the heatmap does not move.
//   RC_APP_URL=... node tests/manual/heatmap_species_zoom.cjs [desktop] [shots] [species]
const { check, idle, input, shot, plotDrawn, run, base } = require('./rc_lib.cjs');
const species = process.argv[4] || 'Mus musculus';
const MB = '#browser_allsamp-myPlotlyPlot';
run(async ctx => {
  const page = await ctx.newPage();
  await page.addInitScript(() => {
    window.rcRenders = {};
    (function hook() { if (!window.jQuery) return setTimeout(hook, 50);
      jQuery(document).on('shiny:value', e => { window.rcRenders[e.name] = (window.rcRenders[e.name] || 0) + 1; }); })();
  });
  await page.goto(base + '#MegaBrowser', { timeout: 120000 });
  await page.waitForSelector('#browser_allsamp-go', { timeout: 180000 }); await idle(page, 3000);
  if (!await plotDrawn(page, MB, 1000)) await page.locator('#browser_allsamp-go').click();
  check(await plotDrawn(page, MB, 240000), 'heatmap drawn (default species)');
  await idle(page, 1500);

  // 1) species change + immediate draw presses (like the auto-draw / a quick Plot click)
  await page.evaluate(sp => document.querySelector('#browser_allsamp-genome').selectize.setValue(sp), species);
  await page.waitForTimeout(2000);
  const coll = 'all_samples-' + species.replace(' ', '_');
  await page.evaluate(c => { const s = document.querySelector('#browser_allsamp-dff').selectize; if (!s.options[c]) s.addOption({ value: c, label: c }); s.setValue(c); }, coll);
  for (const ms of [0, 150, 300, 600]) { await page.waitForTimeout(ms); await page.evaluate(() => document.getElementById('browser_allsamp-go').click()); }
  await idle(page, 2000, 240000);
  const st = await page.evaluate(() => ({ connected: Shiny.shinyapp.isConnected(), tx: Shiny.shinyapp.$inputValues['browser_allsamp-tx'],
    gene: Shiny.shinyapp.$inputValues['browser_allsamp-gene'],
    errors: [...document.querySelectorAll('.shiny-output-error:not(.shiny-output-error-validation)')].filter(e => e.offsetParent !== null).map(e => e.innerText.slice(0, 100)) }));
  check(st.connected, 'session still connected after the species change');
  check(st.errors.length === 0, `no output errors after the species change: ${JSON.stringify(st.errors)}`);
  check(!!st.tx && !/^ENST/.test(st.tx), `isoform of the new species selected: ${st.gene} / ${st.tx}`);
  const drawnTx = await page.evaluate(s => { const g = document.querySelector(s); return g && g.data && g.data.length ? 1 : 0; }, MB);
  check(drawnTx === 1, 'heatmap drawn for the new species');
  await shot(page, 'heatmap_species_change');

  // 2) zoom: no output re-render, no movement
  for (const [what, act] of [
    ['zoom in (box)', async b => { await page.mouse.move(b.x + b.width * 0.3, b.y + b.height * 0.3); await page.mouse.down();
      await page.mouse.move(b.x + b.width * 0.6, b.y + b.height * 0.6, { steps: 8 }); await page.mouse.up(); }],
    ['zoom out (double-click)', async b => page.mouse.dblclick(b.x + b.width * 0.5, b.y + b.height * 0.5)],
    ['zoom in (x only)', async b => { await page.mouse.move(b.x + b.width * 0.2, b.y + b.height * 0.5); await page.mouse.down();
      await page.mouse.move(b.x + b.width * 0.5, b.y + b.height * 0.5 + 2, { steps: 8 }); await page.mouse.up(); }],
    ['zoom out again', async b => page.mouse.dblclick(b.x + b.width * 0.5, b.y + b.height * 0.5)]]) {
    const b = await page.locator(MB + ' .nsewdrag').first().boundingBox();
    await page.evaluate(() => { window.rcRenders = {}; window.rcTops = []; const t0 = performance.now();
      (function tick() { const g = document.querySelector('#browser_allsamp-myPlotlyPlot'); const r = g.getBoundingClientRect();
        window.rcTops.push(Math.round(r.top) + ':' + Math.round(r.height)); if (performance.now() - t0 < 3000) requestAnimationFrame(tick); })(); });
    await act(b); await page.waitForTimeout(3200); await idle(page, 1000, 30000);
    const r = await page.evaluate(() => ({ renders: Object.keys(window.rcRenders).filter(k => /browser_allsamp-(myPlotlyPlot|mb_top_summary|mb_bottom_gene|d|c|rc_arrival)$/.test(k)),
      geometry: [...new Set(window.rcTops)] }));
    check(r.renders.length === 0, `${what}: no plot output re-rendered (${r.renders.join(',') || 'none'})`);
    check(r.geometry.length === 1, `${what}: heatmap position/height stable (${r.geometry.join(' -> ')})`);
  }
});
