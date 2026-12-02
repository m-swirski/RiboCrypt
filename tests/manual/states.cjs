// Empty / default states (phase 3, T1): QC example library, Ortholog auto-plot, translon card empty state, bad link.
//   RC_APP_URL=... node tests/manual/states.cjs [desktop|phone] [shots]
const { check, idle, tab, input, open, shot, visibleText, plotDrawn, run } = require('./rc_lib.cjs');
run(async ctx => {
  let page = await open(ctx, '#qc', 500);
  let t0 = Date.now();
  const drawn = await plotDrawn(page, '#qc-lib_frames', 60000);
  check(drawn, `QC opens with a library: frames plot drawn without a click (${((Date.now() - t0) / 1000).toFixed(1)} s after the page was idle)`);
  check(/Example library/.test(await visibleText(page, '#qc-example_note')), `"Example library" line (run ${await input(page, 'qc-run')})`);
  await page.waitForTimeout(1500); await shot(page, 'states_qc_example'); await page.close();

  page = await open(ctx, '#ortholog', 500);
  t0 = Date.now();
  const od = await plotDrawn(page, '#ortholog-plot', 120000);
  check(od, `Ortholog draws without a click (${((Date.now() - t0) / 1000).toFixed(1)} s)`);
  check(/Update plot/.test(await visibleText(page, '#ortholog-go')), 'button is named "Update plot"');
  await page.waitForTimeout(800); await shot(page, 'states_ortholog'); await page.close();

  page = await open(ctx, '#Predicted%20Translons', 2000);
  await page.click('a[data-value="card"]'); await page.waitForTimeout(800);
  const card = await visibleText(page, '#predicted_translons-card');
  check(/No translon chosen/.test(card) && /pep1/.test(card), `card empty state: "${card.replace(/\s+/g, ' ').slice(0, 100)}"`);
  await shot(page, 'states_card_empty'); await page.close();

  page = await ctx.newPage(); await page.goto(require('./rc_lib.cjs').base + '?level=bogus&locus=xx', { timeout: 120000 });
  await page.waitForSelector('.shiny-notification', { timeout: 60000 }).catch(() => {});
  const note = await visibleText(page, '#shiny-notification-panel');
  check(/This link is not valid here \(level 'bogus'\)\. Showing Home\./.test(note), `bad link notice: "${note.replace(/\s+/g, ' ').trim().slice(0, 90)}"`);
  await shot(page, 'states_bad_link'); await idle(page, 1500);
  check(await tab(page) === 'home', `bad link lands on Home (tab ${await tab(page)})`);
});
