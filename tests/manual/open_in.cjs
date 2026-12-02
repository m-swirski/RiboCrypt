// "Open in ..." row actions (phase 3, T4): Data > Samples / Studies and the Global library table.
//   RC_APP_URL=... node tests/manual/open_in.cjs [desktop|phone] [shots]
const { check, idle, tab, input, open, shot, visibleText, plotDrawn, run } = require('./rc_lib.cjs');
run(async ctx => {
  // Samples: first row -> modal -> Open in QC
  let page = await open(ctx, '#Samples', 2000);
  await page.waitForSelector('#sample_info-sample_info tbody tr td', { timeout: 60000 });
  check(/Click a row for actions/.test(await visibleText(page, '.tab-pane.active[data-value="Samples"]')), 'Samples: hint "Click a row for actions"');
  // (the very first row is a yeast library without a stored frame table: use a human library for the plot check)
  await page.fill('#sample_info-sample_info .dataTables_filter input[type="search"]', 'SRR14421803'); await idle(page, 1500);
  await page.waitForFunction(() => document.querySelectorAll('#sample_info-sample_info tbody tr').length === 1, null, { timeout: 30000 });
  const firstRun = 'SRR14421803';
  await page.locator('#sample_info-sample_info tbody tr').first().locator('td').nth(1).click();
  await page.waitForSelector('.modal.show #open_in_qc', { timeout: 15000 });
  const title = await visibleText(page, '.modal.show .modal-title');
  check(title.startsWith(firstRun), `modal title "${title}" (row ${firstRun})`);
  check(/Tip: the search box above accepts any Run or study id/.test(await visibleText(page, '.modal.show')), 'modal tip');
  await page.waitForTimeout(400); await shot(page, 'open_in_samples_modal');
  await page.click('.modal.show #open_in_qc'); await idle(page, 2000);
  await page.waitForFunction(r => Shiny.shinyapp.$inputValues['qc-run'] === r, firstRun, { timeout: 60000 }).catch(() => {});
  check(await tab(page) === 'qc' && await input(page, 'qc-run') === firstRun, `Open in QC -> tab ${await tab(page)}, qc-run ${await input(page, 'qc-run')}`);
  check(await plotDrawn(page, '#qc-lib_frames', 60000), 'QC frames plot drawn');
  check(/Back to Data/.test(await visibleText(page, '#rc-back-holder')), 'back-link "Back to Data"');
  await shot(page, 'open_in_qc_arrived'); await page.close();

  // Studies: filter PRJNA727298 -> row -> Select this study
  page = await open(ctx, '#Studies', 2000);
  await page.waitForSelector('#study_info-metadata tbody tr td', { timeout: 60000 });
  await page.fill('#study_info-metadata .dataTables_filter input[type="search"]', 'PRJNA727298'); await idle(page, 1500);
  const row = page.locator('#study_info-metadata tbody tr', { hasText: 'PRJNA727298-homo_sapiens' }).first();
  const samples = await page.evaluate(() => { const api = $('#study_info-metadata table.dataTable').last().DataTable(); const h = api.columns().header().toArray().map(x => x.textContent.trim());
    const rows = api.rows().data().toArray().filter(d => String(d[h.indexOf('name')]) === 'PRJNA727298-homo_sapiens'); return rows.length ? String(rows[0][h.indexOf('samples')]) : null; });
  await row.locator('td').nth(1).click();
  await page.waitForSelector('.modal.show #open_in_select', { timeout: 15000 });
  check(/Select this study/.test(await visibleText(page, '.modal.show')) && /Open in Heatmap/.test(await visibleText(page, '.modal.show')), `study modal "${await visibleText(page, '.modal.show .modal-title')}"`);
  await page.waitForTimeout(400); await shot(page, 'open_in_study_modal');
  await page.click('.modal.show #open_in_select'); await idle(page, 2500);
  await page.waitForFunction(() => /PRJNA727298/.test((document.querySelector('#rc-context-bar') || {}).innerText || ''), null, { timeout: 60000 }).catch(() => {});
  const chip = (await visibleText(page, '#rc-context-bar')).replace(/\s+/g, ' ');
  const n = (chip.match(/PRJNA727298 ([0-9,]+)/) || [])[1];
  check(await tab(page) === 'Observatory' && n === samples, `Select this study -> Select, chip "${chip.slice(0, 60)}" (${n} libraries, SAMPLES column ${samples})`);
  await shot(page, 'open_in_select_arrived'); await page.close();

  // Global library table row -> modal
  page = await open(ctx, '#global', 2500);
  await page.waitForSelector('#global-table tbody tr td', { timeout: 120000 });
  await page.evaluate(() => document.querySelector('#global-table tbody tr td').scrollIntoView({ block: 'center' }));
  await page.locator('#global-table tbody tr').first().locator('td').first().click();
  await page.waitForSelector('.modal.show #open_in_tracks', { timeout: 15000 });
  check(/Open in QC/.test(await visibleText(page, '.modal.show')), `Global table row modal "${await visibleText(page, '.modal.show .modal-title')}"`);
  await page.waitForTimeout(400); await shot(page, 'open_in_global_modal');
  await page.click('.modal.show #open_in_tracks'); await idle(page, 2500);
  check(await tab(page) === 'Observatory', `Open in Tracks -> tab ${await tab(page)}`);
  check(await plotDrawn(page, '#observatory-browser_obs-browser_plot', 90000), 'track plot of the library drawn');
  await shot(page, 'open_in_tracks_arrived');
});
